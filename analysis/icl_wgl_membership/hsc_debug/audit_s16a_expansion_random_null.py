#!/usr/bin/env python3
"""Null test of the S16A expansion Delta Sigma with random discs as fake lenses. Local only.

User decision 2026-11-29 ("진행"). Per draw (seeded): 135 of the 258 non-empty random discs become fake lenses and
receive a permutation of the 135 real lens redshifts (and their COSMOS responses); the other 130 discs are the
pooled randoms. Estimator, cuts, multiplier, region jackknife (each disc keeps its fixed region) and fit range are
those of measure_s16a_expansion_delta_sigma, all colours. Reported: distribution of the fit-range cross chi^2
(jackknife and shape-noise diagonals), tangential chi^2 about zero, jackknife/shape ratios, and where the real
values fall. Draws share discs, so they are not independent.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

import measure_s16a_expansion_delta_sigma as me
from ogfkit.wl_photoz import stack_photoz_response
from ogfkit.wlcluster import Cosmology
from select_s16a_random_centres import sha

NB, FIT, RADIAL_EDGES = me.NB, me.FIT, me.RADIAL_EDGES
SEED, DRAWS = 2026112901, 1000
REAL = Path('/home/kjhan/BACKUP/Astrafek/s16a_expansion_delta_sigma_20261129_01')
CROSS = Path('/home/kjhan/BACKUP/Astrafek/s16a_expansion_cross_audit_20261129_01/summary.json')


def run(output):
    if output.exists():
        raise FileExistsError(output)
    cosmo = Cosmology()
    L, R = me.centres()
    pairs, obj, _, _ = me.load_sources()
    rp = me.arrays(pairs, obj, R)
    Rd = me.concat(rp, [c['center_id'] for c in R], 'disc')
    lens_z = np.array([c['z'] for c in L])
    # B[l, d, bin, Q]: sums of disc d evaluated at lens l's redshift
    B = np.stack([me.binned(Rd, z, cosmo, Rd['disc'], len(R)) for z in lens_z])
    C, _ = me.pm.cosmos()
    resp = np.array([me.point_redshift_response(z, *(lambda m: (C['photo'][m], C['ref'][m], C['shape'][m], C['som'][m]))(
        (C['photo'] > z+0.2) & (C['err95'] > z) & (C['imag'] > 23)), cosmo)['response'] for z in lens_z])
    dreg = np.array([c['region'] for c in R])
    regions = sorted(set(dreg) | {c['region'] for c in L})
    K = len(regions)
    nonempty = np.flatnonzero(np.array([len(rp[c['center_id']]['w']) > 0 for c in R]))
    fit = [k for k in range(NB) if RADIAL_EDGES[k] >= FIT[0]-1e-9 and RADIAL_EDGES[k+1] <= FIT[1]+1e-9]

    def profile(Ls, Rs, r):
        L_, R_ = Ls.sum(0), Rs.sum(0)
        mult = np.array([1/stack_photoz_response(r, Ls[:, k, 0])['response'] if L_[k, 0] > 0 else np.nan for k in range(NB)])
        (lt, lx, le), (rt, rx, re) = me.ds(L_), me.ds(R_)
        return (lt-rt)*mult, (lx-rx)*mult, np.hypot(le, re)*mult

    rng = np.random.default_rng(SEED)
    rows = []
    for _ in range(DRAWS):
        fake = rng.choice(nonempty, len(L), replace=False)
        zi = rng.permutation(len(L))
        pool = np.setdiff1d(np.arange(len(R)), fake)
        Ls = B[zi, fake]                                    # (135, NB, Q)
        Rsub = B[zi][:, pool]                               # (135, 130, NB, Q)
        lreg, preg = dreg[fake], dreg[pool]
        Rreg = np.stack([Rsub[:, preg == g].sum(1) for g in regions], 1)   # (135, K, NB, Q)
        r = resp[zi]
        t, x, sse = profile(Ls, Rreg.sum(1), r)
        reps = [profile(Ls[lreg != g], Rreg[lreg != g][:, np.array(regions) != g].sum(1), r[lreg != g]) for g in regions]
        T, X = np.array([v[0] for v in reps]), np.array([v[1] for v in reps])
        jt = np.sqrt((K-1)/K*np.nansum((T-np.nanmean(T, 0))**2, 0))
        jx = np.sqrt((K-1)/K*np.nansum((X-np.nanmean(X, 0))**2, 0))
        rows.append(dict(chi2_x_jk=float(sum((x[k]/jx[k])**2 for k in fit)), chi2_x_shape=float(sum((x[k]/sse[k])**2 for k in fit)),
                         chi2_t_jk=float(sum((t[k]/jt[k])**2 for k in fit)), chi2_t_shape=float(sum((t[k]/sse[k])**2 for k in fit)),
                         t=[float(t[k]) for k in fit], x=[float(x[k]) for k in fit], jt=[float(jt[k]) for k in fit],
                         jx=[float(jx[k]) for k in fit], shape=[float(sse[k]) for k in fit]))
    real = json.loads((REAL/'summary.json').read_text())
    real_x = real['fit_range_statistics']['all colours']['chi2_cross_fit_range']
    real_xs = json.loads(CROSS.read_text())['baseline']['chi2_cross_shape']
    arr = lambda key: np.array([r[key] for r in rows])
    q = lambda v: [float(np.percentile(v, p)) for p in (5, 16, 50, 84, 95)]
    t, x, jt, jx, sh = (arr(k) for k in ('t', 'x', 'jt', 'jx', 'shape'))
    out = dict(
        schema='astrafek-s16a-expansion-random-null-v1', science_measurement=False, new_query=False, draws=DRAWS, seed=SEED,
        fake_lenses=len(L), candidate_discs=len(nonempty), pool_discs=len(R)-len(L), fit_range_mpc=FIT, dof=len(fit),
        real_chi2_cross_jk=real_x, real_chi2_cross_shape=real_xs,
        frac_null_chi2_x_jk_ge_real=float((arr('chi2_x_jk') >= real_x).mean()),
        frac_null_chi2_x_shape_ge_real=float((arr('chi2_x_shape') >= real_xs).mean()),
        quantiles_5_16_50_84_95=dict(chi2_x_jk=q(arr('chi2_x_jk')), chi2_x_shape=q(arr('chi2_x_shape')),
                                     chi2_t_jk=q(arr('chi2_t_jk')), chi2_t_shape=q(arr('chi2_t_shape'))),
        per_bin=dict(r=[[RADIAL_EDGES[k], RADIAL_EDGES[k+1]] for k in fit],
                     null_mean_t=(t.mean(0)*1e-12).tolist(), null_sd_t=(t.std(0, ddof=1)*1e-12).tolist(),
                     null_mean_x=(x.mean(0)*1e-12).tolist(), null_sd_x=(x.std(0, ddof=1)*1e-12).tolist(),
                     median_jk_t=(np.median(jt, 0)*1e-12).tolist(), median_jk_x=(np.median(jx, 0)*1e-12).tolist(),
                     median_shape=(np.median(sh, 0)*1e-12).tolist(),
                     mean_chi2_x_per_bin_jk=((x/jx)**2).mean(0).tolist(), mean_chi2_x_per_bin_shape=((x/sh)**2).mean(0).tolist()),
        runner_sha256=sha(Path(__file__)), real_summary_sha256=sha(REAL/'summary.json'))
    output.mkdir(parents=True)
    (output/'summary.json').write_text(json.dumps(out, indent=1)+'\n')
    with (output/'draws.json').open('w') as f:
        json.dump(rows, f)
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('/home/kjhan/BACKUP/Astrafek/s16a_expansion_random_null_20261129_01'))
    print(json.dumps(run(parser.parse_args().output), indent=1))
