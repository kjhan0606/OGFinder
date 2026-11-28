#!/usr/bin/env python3
"""ICL as a mass predictor at fixed richness, fitted to the 11 per-lens S16A primary-definition Delta Sigma profiles jointly.

Fixed before the run (user: "권고대로", 2026-11-28), replacing the single-stack slope fit of fit_s16a_primary_icl_mass.py
(b not identifiable there):
- Data: per lens l, lens minus its own random discs, all colours, 0.4-3 Mpc (5 bins), same estimator, calibration and
  per-lens photo-z multiplier as the measurement (fit_s16a_primary_delta_sigma.pairs/coefficients/vector); 55-vector.
- Covariance: exact joint shape noise (every source once, shared across lenses and discs), COSMOS photo-z bootstrap
  (200, seed 2026112701, joint across lenses), and intrinsic halo scatter per lens = covariance of the binned profile
  over P(M | N, z) of Murata et al. 2019 (block diagonal). LSS omitted (not detected in the random discs).
- Model: lens l predicts a (1 + b x_l) m_l, m_l the binned Murata mean profile (N on the S16A scale, /1.158), x_l the
  standardised ICL relative contrast (fit_s16a_primary_icl_mass.standardise). Profile chi^2 over b with a analytic,
  68% by delta chi^2 = 1, b = 0 test by delta chi^2; also GLS in (a, c = a b).
- Lens-bin entries without lens-side sources (mask holes) are dropped.
- Variants: a exp(b x_l); no intrinsic term; x = 0 for inner support < 0.1; without the four support < 0.1 lenses;
  without S23B_6290; without S23B_9307; satellite density ratio as predictor. Per-lens amplitudes for display.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.stats import chi2 as chi2_dist

from compare_s16a_primary_mass_richness import CAMIRA, CAMIRA_SHA, FIT_BINS, MURATA, RGRID, RICH_S16A, lens_profile, set_relation_cosmology
from fit_s16a_primary_delta_sigma import BOOT, SEED, coefficients, pairs, vector
from fit_s16a_primary_icl_mass import ICL, SUPPORT_MIN, standardise
from measure_s16a_primary_delta_sigma import OUTLIER, load_primary
from select_s16a_random_centres import sha

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from ogfkit.wlcluster import Cosmology  # noqa: E402

BGRID = np.arange(-3.0, 3.0001, 0.002)
LOW_SUPPORT_DROP = 'S23B_6290'


def run(output):
    if output.exists():
        raise FileExistsError(output)
    if sha(CAMIRA) != CAMIRA_SHA:
        raise ValueError('CAMIRA catalogue changed')
    with ICL.open() as stream:
        icl_rows = list(csv.DictReader(stream, delimiter='\t'))
    cols = {'x_icl': 'icl_relative_contrast_njy_arcsec2', 'x_sat': 'log10_inner_outer_candidate_density_ratio'}
    scale = {c: standardise(icl_rows, c) for c in cols.values()}
    cat = {}
    for line in CAMIRA.read_text().splitlines():
        if not line.startswith('#'):
            f = line.split()
            cat[f'S23B_{f[0]}'] = dict(z_cl=float(f[4]), n_mem=float(f[5]))
    set_relation_cosmology()
    cosmo = Cosmology()
    S = load_primary(cosmo)
    groups, lens_resp, nb = S['groups'], S['lens_resp'], S['nb']
    icl = {r['target_id']: r for r in icl_rows if r['target_id'] in groups}
    lens = {g: dict(filter=icl[g]['filter'], inner_support=float(icl[g]['inner_common_support_fraction']),
                    **{k: (float(icl[g][c])-scale[c][icl[g]['filter']]['median'])/scale[c][icl[g]['filter']]['half_width_68'] for k, c in cols.items()})
            for g in groups}
    base_resp = {g: lens_resp[g]['primary_response'] for g in groups}
    nf = len(FIT_BINS)
    fb = {k: i for i, k in enumerate(FIT_BINS)}
    # per-lens measurement
    P, A, mult, Y = {}, {}, {}, []
    for g in groups:
        P[g] = pairs(S, [g], 'all')
        A[g], mult[g] = coefficients(S, P[g], [g], base_resp)
        Y.append(vector(S, P[g], A[g])[0][FIT_BINS])
    Y = np.concatenate(Y)
    valid = np.isfinite(Y)  # lens-bin entries with no lens-side source (mask holes) are dropped everywhere
    empty = {g: [FIT_BINS[k] for k in range(nf) if not valid[li*nf+k]] for li, g in enumerate(groups)}
    # joint shape noise
    rows, cols_, vals, ids = [], [], [], []
    for li, g in enumerate(groups):
        for p, a in zip(P[g], A[g]):
            s = np.isin(p['bin'], FIT_BINS)
            rows.append(li*nf+np.array([fb[k] for k in p['bin'][s]], dtype=int)); ids.append(p['ids'][s])
            sig = np.sqrt(p['rms'][s]**2+p['sig'][s]**2)
            vals.append((a[s]*sig, np.cos(2*p['phi'][s]), np.sin(2*p['phi'][s])))
    allid = np.concatenate(ids)
    _, inv = np.unique(allid, return_inverse=True)
    r = np.concatenate(rows)
    av = np.concatenate([v[0] for v in vals]); c2 = np.concatenate([v[1] for v in vals]); s2 = np.concatenate([v[2] for v in vals])
    op = coo_matrix((np.r_[-av*c2, -av*s2], (np.r_[r, r], np.r_[2*inv, 2*inv+1])), shape=(len(groups)*nf, 2*(inv.max()+1))).tocsr()
    Csh = (op @ op.T).toarray()
    # photo-z bootstrap, joint
    rng = np.random.default_rng(SEED)
    reps = []
    for _ in range(BOOT):
        idx = rng.integers(0, S['nC'], S['nC'])
        bb = {g: S['responses'](lens_resp[g]['lens_z'], idx)[0] for g in groups}
        reps.append(np.concatenate([(Y[li*nf:(li+1)*nf]/mult[g][FIT_BINS])*coefficients(S, P[g], [g], bb)[1][FIT_BINS] for li, g in enumerate(groups)]))
    Cpz = np.cov(np.array(reps).T, ddof=1)
    # Murata templates and intrinsic scatter
    M0, Cint = [], np.zeros_like(Csh)
    for li, g in enumerate(groups):
        _, info, wk, profs = lens_profile(cosmo, cat[g]['z_cl'], cat[g]['n_mem']/RICH_S16A, MURATA, samples=True)
        lp = [p for p in P[g] if p['side'] == 'lens'][0]
        s = np.isin(lp['bin'], FIT_BINS)
        den = np.zeros(nb); np.add.at(den, lp['bin'][s], lp['wls'][s])
        V = []
        for prof in profs:
            v = np.zeros(nb)
            np.add.at(v, lp['bin'][s], lp['wls'][s]*np.interp(np.log(lp['rprop'][s]), np.log(RGRID), prof))
            V.append((v/np.where(den > 0, den, 1))[FIT_BINS])
        V = np.array(V)
        m = wk @ V
        M0.append(m)
        Cint[li*nf:(li+1)*nf, li*nf:(li+1)*nf] = (V-m).T @ ((V-m)*wk[:, None])
        lens[g].update(log10_mean_M200c_murata=float(np.log10(info['mean_M200c'])), n_mem_s16a_scale=cat[g]['n_mem']/RICH_S16A)
    M0 = np.concatenate(M0)
    C_all = Csh+Cpz+Cint

    def fit(name, gs, xkey='x_icl', zero_low=False, intrinsic=True, form='linear'):
        ix = np.concatenate([np.arange(groups.index(g)*nf, (groups.index(g)+1)*nf) for g in gs])
        ix = ix[valid[ix]]
        C = (Csh+Cpz+(Cint if intrinsic else 0))[np.ix_(ix, ix)]
        icov = np.linalg.inv(C)
        y, m0 = Y[ix], M0[ix]
        xs = {g: 0.0 if zero_low and lens[g]['inner_support'] < SUPPORT_MIN else lens[g][xkey] for g in gs}
        xv = np.repeat([xs[g] for g in gs], nf)[valid[np.concatenate([np.arange(groups.index(g)*nf, (groups.index(g)+1)*nf) for g in gs])]]
        chi, amp = [], []
        for b in BGRID:
            t = m0*((1+b*xv) if form == 'linear' else np.exp(b*xv))
            F = t @ icov @ t
            a = (y @ icov @ t)/F
            amp.append(a); chi.append(float((y-a*t) @ icov @ (y-a*t)))
        chi = np.array(chi)
        i = int(np.argmin(chi))
        inside = BGRID[chi <= chi[i]+1]
        F0 = m0 @ icov @ m0
        a0 = (y @ icov @ m0)/F0
        chi0 = float((y-a0*m0) @ icov @ (y-a0*m0))
        out = dict(name=name, lenses=gs, predictor=xkey, form=form, intrinsic=intrinsic, zero_low_support=zero_low,
                   x_values=xs, best_b=float(BGRID[i]), b_lo68=float(inside.min()), b_hi68=float(inside.max()),
                   interval_at_grid_edge=bool(inside.min() <= BGRID[0] or inside.max() >= BGRID[-1]),
                   a_at_best=float(amp[i]), chi2_min=float(chi[i]), dof=len(y)-2, p_value=float(chi2_dist.sf(chi[i], len(y)-2)),
                   chi2_b0=chi0, delta_chi2_b0=chi0-float(chi[i]), a_b0=float(a0), a_b0_se=float(1/np.sqrt(F0)),
                   min_modulation_at_best=float((1+BGRID[i]*xv).min()) if form == 'linear' else None,
                   physical_b_range_linear=[float(-1/max(xv)) if max(xv) > 0 else None, float(-1/min(xv)) if min(xv) < 0 else None])
        if form == 'linear':
            T = np.c_[m0, xv*m0]
            cov = np.linalg.inv(T.T @ icov @ T)
            ac = cov @ T.T @ icov @ y
            out.update(gls_a=float(ac[0]), gls_c=float(ac[1]), gls_cov=cov.tolist(), gls_corr_ac=float(cov[0, 1]/np.sqrt(cov[0, 0]*cov[1, 1])))
        return out
    low = [g for g in groups if lens[g]['inner_support'] < SUPPORT_MIN]
    fits = [fit('baseline', groups), fit('exponential a exp(b x)', groups, form='exp'), fit('no intrinsic term', groups, intrinsic=False),
            fit('x = 0 for support < 0.1', groups, zero_low=True), fit('without support < 0.1 lenses', [g for g in groups if g not in low]),
            fit(f'without {LOW_SUPPORT_DROP}', [g for g in groups if g != LOW_SUPPORT_DROP]), fit(f'without {OUTLIER}', [g for g in groups if g != OUTLIER]),
            fit('satellite predictor', groups, xkey='x_sat')]
    per_lens = []
    for li, g in enumerate(groups):
        sl = np.arange(li*nf, (li+1)*nf)[valid[li*nf:(li+1)*nf]]
        ic = np.linalg.inv(C_all[np.ix_(sl, sl)]); icn = np.linalg.inv((Csh+Cpz)[np.ix_(sl, sl)])
        m = M0[sl]
        per_lens.append(dict(lens=g, **lens[g], a=float(Y[sl] @ ic @ m/(m @ ic @ m)), a_se=float(1/np.sqrt(m @ ic @ m)),
                             a_se_noise_only=float(1/np.sqrt(m @ icn @ m)), delta_sigma=Y[sl].tolist(),
                             se_total=np.sqrt(np.diag(C_all[np.ix_(sl, sl)])).tolist(), murata_mean=m.tolist(),
                             fit_bins_used=[FIT_BINS[k-li*nf] for k in sl], empty_fit_bins=empty[g]))
    output.mkdir(parents=True)
    np.savez(output/'joint_covariance.npz', Y=Y, valid=valid, M0=M0, shape=Csh, photoz=Cpz, intrinsic=Cint, groups=np.array(groups))
    summary = dict(schema='astrafek-s16a-primary-icl-mass-joint-v1', science_measurement=True, new_query=False,
                   icl_table_sha256=sha(ICL), standardisation=scale, fit_bins=FIT_BINS, richness_scale=RICH_S16A,
                   n_unique_sources=int(inv.max()+1), n_entries_used=int(valid.sum()), empty_fit_bins=empty, fits=fits, per_lens=per_lens,
                   noise_traces=dict(shape=float(np.trace(Csh[np.ix_(valid, valid)])), photoz=float(np.trace(Cpz[np.ix_(valid, valid)])),
                                     intrinsic=float(np.trace(Cint[np.ix_(valid, valid)]))),
                   limitations=['ICL measurement noise not propagated into x (attenuates b).',
                                'Intrinsic term from the Murata posterior at the median parameters, fixed (not scaled with a).',
                                'LSS omitted (random discs found none, but with 5-8 discs per lens).',
                                'i and i2 standardised separately; no cross-filter calibration.',
                                'Inherits the primary-definition limitations (0-0.4 Mpc not used, boost 1, extra-light bound).'],
                   runner_sha256=sha(Path(__file__)), covariance_sha256=sha(output/'joint_covariance.npz'))
    (output/'summary.json').write_text(json.dumps(summary, indent=2, default=float)+'\n')
    return summary


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('/home/kjhan/BACKUP/Astrafek/s16a_primary_icl_mass_joint_20261128_01'))
    s = run(parser.parse_args().output)
    u = 1e-12
    print('trace shape/photoz/intrinsic', {k: round(v*u*u, 1) for k, v in s['noise_traces'].items()}, 'sources', s['n_unique_sources'], 'entries', s['n_entries_used'], 'empty', {g: v for g, v in s['empty_fit_bins'].items() if v})
    for f in s['fits']:
        print(f"{f['name']:32s} n={len(f['lenses'])} b={f['best_b']:+.3f} [{f['b_lo68']:+.3f},{f['b_hi68']:+.3f}] edge={f['interval_at_grid_edge']} "
              f"a={f['a_at_best']:.2f} chi2={f['chi2_min']:.1f}/{f['dof']} dchi2(b=0)={f['delta_chi2_b0']:.2f} a0={f['a_b0']:.2f}±{f['a_b0_se']:.2f} "
              + (f"gls a={f['gls_a']:.2f} c={f['gls_c']:+.2f}±{np.sqrt(f['gls_cov'][1][1]):.2f} corr={f['gls_corr_ac']:+.2f} minmod={f['min_modulation_at_best']:+.2f} phys={np.round(f['physical_b_range_linear'], 2).tolist()}" if f['form'] == 'linear' else ''))
    for p in s['per_lens']:
        print(f"{p['lens']:11s} {p['filter']:3s} x={p['x_icl']:+.2f} sup={p['inner_support']:.3f} logM_R={p['log10_mean_M200c_murata']:.2f} a={p['a']:+.2f}±{p['a_se']:.2f} (noise {p['a_se_noise_only']:.2f})")
