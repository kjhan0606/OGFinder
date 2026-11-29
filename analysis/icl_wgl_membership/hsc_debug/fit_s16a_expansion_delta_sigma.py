#!/usr/bin/env python3
"""Stacked NFW mass fit of the S16A expansion Delta Sigma (135 lenses; measure_s16a_expansion_delta_sigma). Local only.

User decision 2026-11-29 ("승인"). Model as fit_s16a_primary_delta_sigma: fit 0.4-3 Mpc (5 bins), one common M200c (flat in
log10 M, 13-15.5), each lens at its own z with ogfkit HaloModel (NFW + linear two-halo, Tinker bias), Duffy et al. 2008
c(M, z); model in a bin = w_ls-weighted mean of DeltaSigma_l(R) over the lens pairs of the bin; unreduced shear.
Covariances:
 (a) diag(jackknife^2 + multiplier bootstrap^2) of the measurement (15 regions), baseline;
 (b) the 5x5 covariance of the tangential profile over the 1000 random-disc null draws
     (audit_s16a_expansion_random_null) + diag(multiplier bootstrap^2): bin correlations, no halo-to-halo term.
Variants: (b), no two-halo, miscentring (f_cen 0.7, sigma_off 0.2 Mpc), free c (flat in log c, 1-20), blue (a), and the
pilot extra-light upper-bound scaling (x0.76 at 0.4-0.7, x0.90 at 0.7-1.5 Mpc; derived for the pilot lenses).
The cross component exceeds its null at about 2 sigma (p 0.03-0.05; HANDOVER 2026-11-29); not corrected.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import chi2 as chi2_dist

import measure_s16a_expansion_delta_sigma as me
from fit_s16a_primary_delta_sigma import EXTRA_LIGHT, FIT_BINS, LOGC, LOGM, RGRID
from ogfkit.wlcluster import Cosmology, HaloModel
from select_s16a_random_centres import sha

MEAS = Path('/home/kjhan/BACKUP/Astrafek/s16a_expansion_delta_sigma_20261129_01')
MEAS_SHA = 'de3086f09983add835825d310c86cf9ad7816c4e579714ea9079a3d5d635cc28'
NULL = Path('/home/kjhan/BACKUP/Astrafek/s16a_expansion_random_null_20261129_01')
NB, RADIAL_EDGES = me.NB, me.RADIAL_EDGES
LOGR = np.log(RGRID)


def interp_matrix(r):
    """Rows of linear-in-log-R interpolation weights onto RGRID (as np.interp, clamped)."""
    x = np.clip(np.log(r), LOGR[0], LOGR[-1])
    j = np.clip(np.searchsorted(LOGR, x)-1, 0, len(LOGR)-2)
    f = (x-LOGR[j])/(LOGR[j+1]-LOGR[j])
    return j, f


def lens_weights(L, lp, cosmo, blue_max=None):
    """Per lens: (NB, len(RGRID)) matrix of summed w_ls interpolation weights, and per-bin w_ls sums."""
    out, counts = [], np.zeros(NB, int)
    for c in L:
        d, zl = lp[c['center_id']], c['z']
        keep = (d['zs']-zl > .2) & (d['e95'] > zl) & (d['imag'] > 23)
        if blue_max is not None:
            keep &= d['gi'] <= blue_max
        chil = float(cosmo.comoving(zl))
        r = d['theta'][keep]*chil/(1+zl)
        b = np.digitize(r, RADIAL_EDGES)-1
        ok = (b >= 0) & (b < NB)
        idx = np.flatnonzero(keep)[ok]; b, r = b[ok], r[ok]
        sinv = 4*np.pi*me.G_MPC/me.C_KMS**2*chil/(1+zl)*(1-chil/cosmo.comoving(d['zs'][idx]))
        w = d['w'][idx]*sinv**2
        j, f = interp_matrix(r)
        W = np.zeros((NB, len(RGRID)))
        np.add.at(W, (b, j), w*(1-f)); np.add.at(W, (b, j+1), w*f)
        out.append(W)
        counts += np.bincount(b, minlength=NB)
    return np.stack(out), counts


def run(output):
    if output.exists():
        raise FileExistsError(output)
    if sha(MEAS/'delta_sigma.tsv') != MEAS_SHA:
        raise ValueError('measurement table changed')
    rows = list(csv.DictReader((MEAS/'delta_sigma.tsv').open(), delimiter='\t'))
    msum = json.loads((MEAS/'summary.json').read_text())
    nsum = json.loads((NULL/'summary.json').read_text())
    if nsum['real_summary_sha256'] != sha(MEAS/'summary.json') or sha(Path(me.__file__)) != msum['runner_sha256']:
        raise ValueError('null test or measurement runner differs')
    draws = json.loads((NULL/'draws.json').read_text())
    cosmo = Cosmology()
    L, _ = me.centres()
    pairs, obj, _, _ = me.load_sources()
    lp = me.arrays(pairs, obj, L)
    W = {}
    for label, bm in (('all colours', None), ('blue', msum['blue_gi_max'])):
        W[label], counts = lens_weights(L, lp, cosmo, bm)
        if counts.tolist() != [int(r['n_lens']) for r in rows if r['sample'] == label]:
            raise ValueError('lens pair counts differ from the measurement: '+label)
    y, se = {}, {}
    for label in W:
        R = [r for r in rows if r['sample'] == label]
        y[label] = np.array([float(R[k]['delta_sigma_t']) for k in FIT_BINS])
        se[label] = (np.array([float(R[k]['jackknife_se']) for k in FIT_BINS]), np.array([float(R[k]['multiplier_se']) for k in FIT_BINS]))
    T = np.array([d['t'] for d in draws])
    Cnull = np.cov(T.T, ddof=1)
    covs = {('all colours', 'a'): np.diag(se['all colours'][0]**2+se['all colours'][1]**2),
            ('blue', 'a'): np.diag(se['blue'][0]**2+se['blue'][1]**2),
            ('all colours', 'b'): Cnull+np.diag(se['all colours'][1]**2)}
    hms = {}

    def model(label, logm, logc=None, two_halo=True, miscenter=False):
        key = (two_halo, miscenter)
        if key not in hms:
            hms[key] = [HaloModel(cosmo, c['z'], RGRID, two_halo=two_halo, miscenter=miscenter, f_cen=0.7, sigma_off=0.2) for c in L]
        M = 10**logm
        P = np.stack([hm.profiles(M, 10**logc if logc is not None else float(cosmo.duffy_c(M, c['z'])))[1] for hm, c in zip(hms[key], L)])
        Wl = W[label]
        num = np.einsum('lkr,lr->k', Wl, P)
        den = Wl.sum((0, 2))
        return (num/np.where(den > 0, den, 1))[FIT_BINS]

    def fit(name, label, cov='a', two_halo=True, miscenter=False, free_c=False, scale=None):
        yy = y[label]*(np.array([scale.get(k, 1.0) for k in FIT_BINS]) if scale else 1)
        icov = np.linalg.inv(covs[(label, cov)])
        grid = [None] if not free_c else list(LOGC)
        chi = np.array([[float((r := yy-model(label, lm, lc, two_halo, miscenter)) @ icov @ r) for lc in grid] for lm in LOGM])
        post = np.exp(-0.5*(chi-chi.min())); pm = post.sum(1); pm /= pm.sum(); cdf = np.cumsum(pm)
        i, j = np.unravel_index(np.argmin(chi), chi.shape)
        q = lambda f: float(np.interp(f, cdf, LOGM))
        dof = len(FIT_BINS)-(2 if free_c else 1)
        null = float(yy @ icov @ yy)
        out = dict(name=name, sample=label, covariance=cov, two_halo=two_halo, miscenter=miscenter, free_c=free_c, extra_light_scaled=bool(scale),
                   best_log10_M200c=float(LOGM[i]), median_log10_M200c=q(0.5), lo68=q(0.16), hi68=q(0.84),
                   best_log10_c=None if not free_c else float(LOGC[j]), chi2_min=float(chi.min()), dof=dof,
                   p_value=float(chi2_dist.sf(chi.min(), dof)), chi2_null=null, detection_sigma=float(np.sqrt(max(0, null-chi.min()))),
                   at_prior_edge=bool(i in (0, len(LOGM)-1)))
        if not free_c:
            out['best_model_msun_pc2'] = (model(label, LOGM[i], None, two_halo, miscenter)*1e-12).tolist()
        if free_c and j in (0, len(LOGC)-1):
            out['c_at_prior_edge'] = True
        return out
    fits = [fit('baseline (a)', 'all colours'),
            fit('null covariance (b)', 'all colours', cov='b'),
            fit('no two-halo', 'all colours', two_halo=False),
            fit('miscentring f=0.7 s=0.2', 'all colours', miscenter=True),
            fit('free c', 'all colours', free_c=True),
            fit('null covariance (b), free c', 'all colours', cov='b', free_c=True),
            fit('blue', 'blue'),
            fit('extra-light upper bound (pilot factors)', 'all colours', scale=EXTRA_LIGHT)]
    d = np.sqrt(np.diag(Cnull))
    summary = dict(schema='astrafek-s16a-expansion-delta-sigma-fit-v1', science_measurement=True, new_query=False,
                   measured_sha256=MEAS_SHA, null_summary_sha256=sha(NULL/'summary.json'),
                   fit_bins=[(RADIAL_EDGES[k], RADIAL_EDGES[k+1]) for k in FIT_BINS], log10_mass_grid=[LOGM[0], LOGM[-1]],
                   mass_definition='M200c, Msun (no h), flat LCDM H0=70 Om=0.3', n_lenses=len(L), fits=fits,
                   measured_msun_pc2={k: (v*1e-12).tolist() for k, v in y.items()},
                   null_correlation=(Cnull/np.outer(d, d)).tolist(), null_se_msun_pc2=(d*1e-12).tolist(),
                   limitations=['Cross component ~2 sigma above its random-disc null, not corrected.',
                                'Covariance (a) diagonal; (b) from random discs, no halo-to-halo scatter or cluster-correlated LSS.',
                                'Single common mass for lenses at z 0.3-0.6; no mass-richness scatter.',
                                'Boost 1; crowding loss and extra-light bias not corrected in the baseline.',
                                'COSMOS seeing transfer untested; COSMOS bootstrap ignores field variance.'],
                   runner_sha256=sha(Path(__file__)))
    output.mkdir(parents=True)
    (output/'summary.json').write_text(json.dumps(summary, indent=2, default=float)+'\n')
    return summary


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('/home/kjhan/BACKUP/Astrafek/s16a_expansion_delta_sigma_fit_20261129_01'))
    s = run(parser.parse_args().output)
    for f in s['fits']:
        print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in f.items() if k != 'best_model_msun_pc2'})
    print('null corr', np.round(np.array(s['null_correlation']), 2).tolist())
