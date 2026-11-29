#!/usr/bin/env python3
"""Diagnose the cross component of the S16A expansion Delta Sigma (135 lenses, 265 pooled randoms). Local only.

User decision 2026-11-29 ("진행"). Same sums as measure_s16a_expansion_delta_sigma (all colours). Checks:
1. lens and random terms of DS_x separately (jackknife errors each);
2. leave-one-region-out and region-only cross profiles; leave-one-lens-out influence on the cross chi^2;
3. azimuthal coverage of each lens annulus (16 sectors, from the selected sources): variants keeping only
   lens-bins with every sector populated, and the pooled additive shear <e - c> of lens and random sources;
4. jackknife correlation of DS_t and DS_x per bin.
chi^2 of variants use the baseline jackknife diagonal unless stated.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

import measure_s16a_expansion_delta_sigma as me
from audit_s16a_afterburner_mask_effects import tangent_arcsec
from ogfkit.wl_photoz import stack_photoz_response
from ogfkit.wlcluster import Cosmology
from select_s16a_random_centres import sha

NB, FIT, RADIAL_EDGES = me.NB, me.FIT, me.RADIAL_EDGES
SECTORS = 16


def phis(pairs, obj, members):
    """Source azimuths per centre in the same order as me.arrays."""
    by = {c['center_id']: [] for c in members}
    for p in pairs:
        if p['center_id'] in by and obj[p['object_id']][0]:
            by[p['center_id']].append(p)
    out = {}
    for c in members:
        P = by[c['center_id']]
        x, y = tangent_arcsec([float(p['source_ra']) for p in P], [float(p['source_dec']) for p in P], c['ra_deg'], c['dec_deg'])
        out[c['center_id']] = np.arctan2(y, x)
    return out


def coverage(d, phi, zl, cosmo):
    keep = (d['zs']-zl > .2) & (d['e95'] > zl) & (d['imag'] > 23)
    chil = float(cosmo.comoving(zl))
    b = np.digitize(d['theta'][keep]*chil/(1+zl), RADIAL_EDGES)-1
    s = ((phi[keep]+np.pi)/(2*np.pi)*SECTORS).astype(int) % SECTORS
    ok = (b >= 0) & (b < NB)
    occ = np.zeros((NB, SECTORS), bool)
    occ[b[ok], s[ok]] = True
    return occ.mean(1)


def run(output):
    if output.exists():
        raise FileExistsError(output)
    cosmo = Cosmology()
    L, R = me.centres()
    pairs, obj, _, _ = me.load_sources()
    lp, rp = me.arrays(pairs, obj, L), me.arrays(pairs, obj, R)
    lphi, rphi = phis(pairs, obj, L), phis(pairs, obj, R)
    regions = sorted({c['region'] for c in L} | {c['region'] for c in R})
    K = len(regions)
    Rd = me.concat(rp, [c['center_id'] for c in R], 'disc')
    rreg = np.array([c['region'] for c in R])[Rd['disc']]
    Ls = np.stack([me.binned(lp[c['center_id']], c['z'], cosmo, np.zeros(len(lp[c['center_id']]['w']), int), 1)[0] for c in L])
    Rs = np.stack([me.binned(Rd, c['z'], cosmo, rreg, K) for c in L])
    lreg = np.array([c['region'] for c in L])
    C, _ = me.pm.cosmos()
    resp = np.array([me.point_redshift_response(c['z'], *(lambda m: (C['photo'][m], C['ref'][m], C['shape'][m], C['som'][m]))(
        (C['photo'] > c['z']+0.2) & (C['err95'] > c['z']) & (C['imag'] > 23)), cosmo)['response'] for c in L])
    fit = [k for k in range(NB) if RADIAL_EDGES[k] >= FIT[0]-1e-9 and RADIAL_EDGES[k+1] <= FIT[1]+1e-9]

    def prof(lb=None, rmask=None):
        """lb: (nL, NB) bool lens-bin mask; rmask: (K,) bool."""
        lb = np.ones((len(L), NB), bool) if lb is None else lb
        rmask = np.ones(K, bool) if rmask is None else rmask
        Lm = Ls*lb[..., None]
        Rm = (Rs[:, rmask].sum(1))*lb[..., None]
        L_, R_ = Lm.sum(0), Rm.sum(0)
        mult = np.array([1/stack_photoz_response(resp, Lm[:, k, 0])['response'] if L_[k, 0] > 0 else np.nan for k in range(NB)])
        (lt, lx, le), (rt, rx, re) = me.ds(L_), me.ds(R_)
        return dict(dst=(lt-rt)*mult, dsx=(lx-rx)*mult, lens_t=lt*mult, lens_x=lx*mult, rand_t=rt*mult, rand_x=rx*mult,
                    lens_se=le*mult, rand_se=re*mult, shape_se=np.hypot(le, re)*mult)

    def jk(fn):
        reps = [fn(lreg != g, np.array(regions) != g) for g in regions]
        out = {}
        for key in reps[0]:
            v = np.array([r[key] for r in reps])
            out[key] = np.sqrt((K-1)/K*np.nansum((v-np.nanmean(v, 0))**2, 0))
        return out, reps

    allmask = lambda lm: np.repeat(lm[:, None], NB, 1)
    base = prof()
    jse, reps = jk(lambda lm, rm: prof(allmask(lm), rm))
    chi2 = lambda p, se, key='dsx': float(sum((p[key][k]/se[k])**2 for k in fit))
    u = 1e-12
    out = dict(schema='astrafek-s16a-expansion-cross-audit-v1', science_measurement=False, new_query=False, fit_range_mpc=FIT)
    out['baseline'] = dict(chi2_cross_jk=chi2(base, jse['dsx']), chi2_cross_shape=chi2(base, base['shape_se']),
                           chi2_tangential_jk_over_zero=chi2(base, jse['dst'], 'dst'))
    out['split_terms'] = [dict(r=[RADIAL_EDGES[k], RADIAL_EDGES[k+1]], lens_x=base['lens_x'][k]*u, lens_x_jk=jse['lens_x'][k]*u,
                               lens_x_shape=base['lens_se'][k]*u, rand_x=base['rand_x'][k]*u, rand_x_jk=jse['rand_x'][k]*u,
                               rand_x_shape=base['rand_se'][k]*u, rand_t=base['rand_t'][k]*u, rand_t_jk=jse['rand_t'][k]*u) for k in range(NB)]
    out['chi2_fit'] = dict(lens_x_jk=chi2(base, jse['lens_x'], 'lens_x'), rand_x_jk=chi2(base, jse['rand_x'], 'rand_x'),
                           rand_t_jk=chi2(base, jse['rand_t'], 'rand_t'))
    # 2. regions and lenses
    reg = []
    for g, r in zip(regions, reps):
        only = prof(allmask(lreg == g), np.array(regions) == g)
        reg.append(dict(region=g, n_lens=int((lreg == g).sum()), n_random=sum(c['region'] == g for c in R),
                        chi2_cross_without=chi2(r, jse['dsx']), chi2_cross_only_shape=chi2(only, only['shape_se']),
                        dsx_only_fit=[only['dsx'][k]*u for k in fit], dsx_only_fit_shape=[only['shape_se'][k]*u for k in fit]))
    out['regions'] = reg
    infl = []
    for i, c in enumerate(L):
        m = np.ones(len(L), bool); m[i] = False
        infl.append((chi2(prof(allmask(m)), jse['dsx']), c['lens_id']))
    infl.sort()
    out['leave_one_lens_cross_chi2'] = dict(min=[dict(lens=n, chi2=v) for v, n in infl[:8]], max=infl[-1][0],
                                            median=float(np.median([v for v, _ in infl])))
    per = []
    for i, c in enumerate(L):
        lt, lx, le = me.ds(Ls[i]); rt, rx, re = me.ds(Rs[i].sum(0))
        se = np.hypot(le, re)
        per.append(float(np.nansum([((lx[k]-rx[k])/se[k])**2 for k in fit if np.isfinite(se[k])])))
    out['per_lens_cross_chi2_shape'] = dict(sum=float(sum(per)), expected=len(L)*len(fit), top=sorted(zip(per, [c['lens_id'] for c in L]))[-8:])
    # 3. coverage
    cov = np.array([coverage(lp[c['center_id']], lphi[c['center_id']], c['z'], cosmo) for c in L])
    out['coverage'] = dict(sectors=SECTORS, fraction_full_by_bin=[float((cov[:, k] == 1).mean()) for k in range(NB)],
                           median_by_bin=[float(np.median(cov[:, k])) for k in range(NB)])
    variants = {}
    for name, lb in (('full_coverage_lens_bins', cov == 1), ('coverage_ge_0.9', cov >= .9)):
        p = prof(lb)
        pj, _ = jk(lambda lm, rm: prof(lb & lm[:, None], rm))
        variants[name] = dict(lens_bins_kept_fit=int(lb[:, fit].sum()), chi2_cross_jk=chi2(p, pj['dsx']), chi2_cross_shape=chi2(p, p['shape_se']),
                              dsx_fit=[p['dsx'][k]*u for k in fit], dsx_fit_jk=[pj['dsx'][k]*u for k in fit],
                              dst_fit=[p['dst'][k]*u for k in fit], dst_fit_jk=[pj['dst'][k]*u for k in fit])
    out['coverage_variants'] = variants
    add = {}
    for label, items in (('lens', [(lp[c['center_id']], lphi[c['center_id']]) for c in L]), ('random', [(rp[c['center_id']], rphi[c['center_id']]) for c in R])):
        e1, e2, w = [], [], []
        for d, phi in items:
            cs, sn = np.cos(2*phi), np.sin(2*phi)
            e1.append(-d['et']*cs+d['ex']*sn); e2.append(-d['et']*sn-d['ex']*cs); w.append(d['w'])
        e1, e2, w = map(np.concatenate, (e1, e2, w))
        se = np.sqrt(np.sum(w**2*(e1**2+e2**2)/2))/w.sum()
        add[label] = dict(e1=float((w*e1).sum()/w.sum()), e2=float((w*e2).sum()/w.sum()), se=float(se), n=int(len(w)))
    out['additive_mean_e_minus_c'] = add
    # 4. correlation
    T = np.array([r['dst'] for r in reps]); X = np.array([r['dsx'] for r in reps])
    out['jackknife_corr_t_x'] = [float(np.corrcoef(T[:, k], X[:, k])[0, 1]) for k in range(NB)]
    out['jackknife_corr_lens_x_rand_x'] = [float(np.corrcoef([r['lens_x'][k] for r in reps], [r['rand_x'][k] for r in reps])[0, 1]) for k in range(NB)]
    out['runner_sha256'] = sha(Path(__file__))
    output.mkdir(parents=True)
    (output/'summary.json').write_text(json.dumps(out, indent=1, default=float)+'\n')
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('/home/kjhan/BACKUP/Astrafek/s16a_expansion_cross_audit_20261129_01'))
    print(json.dumps(run(parser.parse_args().output), indent=1, default=float))
