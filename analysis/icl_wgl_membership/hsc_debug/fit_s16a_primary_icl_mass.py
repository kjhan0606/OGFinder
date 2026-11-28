#!/usr/bin/env python3
"""Does ICL predict lensing mass at fixed richness? S16A primary-definition Delta Sigma of the 11 lenses. Local only.

Fixed before the run (user: "위 설계대로 반영", 2026-11-28):
- Predictor x_l: S23B ICL relative contrast (50-300 minus 300-800 kpc, nJy/arcsec^2; paired_icl_satellite_profiles.tsv of
  s23b_icl_satellite_relation_2026-11-07_01) standardised within its filter by the median and the 16-84% half width of
  all pairs of that filter in the same table (not of the 11 lenses).
- Model: stack prediction sum_l a (1 + b x_l) N_l(R) / D(R), N_l = sum over lens-l pairs of w_ls P_l(r), D = sum of w_ls
  over the stack; P_l = Murata et al. 2019 DeltaSigma of lens l with N_mem on the S16A scale (/1.158,
  compare_s16a_primary_mass_richness.lens_profile). 0.4-3 Mpc, adopted covariance, all colours. Profile chi^2 over b
  (a analytic), 68% from delta chi^2 = 1; test b = 0 by delta chi^2. Also linear GLS in (a, c = a b).
- Secondary: split at the median x (x > median high, else low); per half its own covariance (fit_s16a_primary_delta_sigma
  .sample_covariances) and a common-M200c fit as the baseline fit; difference posterior assuming independent halves.
- Variants: inner common support < 0.1 set x = 0; satellite log10 inner/outer candidate-density ratio as predictor
  (same standardisation); without S23B_9307.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from compare_s16a_primary_mass_richness import FIT_BINS, MURATA, RGRID, RICH_S16A, CAMIRA, CAMIRA_SHA, lens_profile, set_relation_cosmology
from fit_s16a_primary_delta_sigma import BOOT, LOGM, SEED, sample_covariances
from measure_s16a_primary_delta_sigma import OUTLIER, load_primary
from select_s16a_random_centres import sha

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from ogfkit.wlcluster import Cosmology, HaloModel  # noqa: E402

ICL = Path('/gpfs/kjhan/Astrafek/data/sample_800_2026-10-13/s23b_icl_satellite_relation_2026-11-07_01/paired_icl_satellite_profiles.tsv')
FIT_REF = Path('/home/kjhan/BACKUP/Astrafek/s16a_primary_delta_sigma_fit_20261127_02/profile_errors.tsv')
SUPPORT_MIN = 0.1
BGRID = np.arange(-3.0, 3.0001, 0.002)


def standardise(rows, col):
    out = {}
    for f in {r['filter'] for r in rows}:
        v = np.array([float(r[col]) for r in rows if r['filter'] == f])
        q16, q50, q84 = np.percentile(v, [16, 50, 84])
        out[f] = dict(n=len(v), median=float(q50), half_width_68=float((q84-q16)/2))
    return out


def run(output):
    if output.exists():
        raise FileExistsError(output)
    if sha(CAMIRA) != CAMIRA_SHA:
        raise ValueError('CAMIRA catalogue changed')
    with ICL.open() as stream:
        icl_rows = list(csv.DictReader(stream, delimiter='\t'))
    scale = {c: standardise(icl_rows, c) for c in ('icl_relative_contrast_njy_arcsec2', 'log10_inner_outer_candidate_density_ratio')}
    cat = {}
    for line in CAMIRA.read_text().splitlines():
        if not line.startswith('#'):
            f = line.split()
            cat[f'S23B_{f[0]}'] = dict(z_cl=float(f[4]), n_mem=float(f[5]))
    set_relation_cosmology()
    cosmo = Cosmology()
    S = load_primary(cosmo)
    data, groups, lens_ids, lens_resp, nb = (S[k] for k in ('data', 'groups', 'lens_ids', 'lens_resp', 'nb'))
    icl = {r['target_id']: r for r in icl_rows if r['target_id'] in groups}
    if set(icl) != set(groups):
        raise ValueError('ICL rows missing for '+str(set(groups)-set(icl)))
    lens = {}
    for g in groups:
        r = icl[g]
        x = {c: (float(r[c])-scale[c][r['filter']]['median'])/scale[c][r['filter']]['half_width_68'] for c in scale}
        lens[g] = dict(filter=r['filter'], icl_relative_contrast=float(r['icl_relative_contrast_njy_arcsec2']),
                       satellite_log10_ratio=float(r['log10_inner_outer_candidate_density_ratio']),
                       inner_support=float(r['inner_common_support_fraction']), x_icl=x['icl_relative_contrast_njy_arcsec2'],
                       x_sat=x['log10_inner_outer_candidate_density_ratio'], z_cl=cat[g]['z_cl'], n_mem=cat[g]['n_mem'])
    med = float(np.median([lens[g]['x_icl'] for g in groups]))
    high = [g for g in groups if lens[g]['x_icl'] > med]
    low = [g for g in groups if lens[g]['x_icl'] <= med]
    rng = np.random.default_rng(SEED)
    boot = [{g: S['responses'](lens_resp[g]['lens_z'], idx)[0] for g in groups} for idx in (rng.integers(0, S['nC'], S['nC']) for _ in range(BOOT))]
    samples = {'all colours': (groups, 'all'), f'all colours, no {OUTLIER}': ([g for g in groups if g != OUTLIER], 'all'),
               'ICL high': (high, 'all'), 'ICL low': (low, 'all')}
    _, covs = sample_covariances(S, samples, boot)
    with FIT_REF.open() as stream:
        ref = [float(r['delta_sigma_t']) for r in csv.DictReader(stream, delimiter='\t') if r['sample'] == 'all colours']
    if not np.allclose(covs['all colours']['t'], ref, rtol=1e-9, atol=1e-3):
        raise ValueError('all-colour stack differs from the fit run')
    # per-lens Murata templates, binned with the measurement weights
    num, wsum = {}, {}
    for g in groups:
        prof, info = lens_profile(cosmo, cat[g]['z_cl'], cat[g]['n_mem']/RICH_S16A, MURATA)
        lens[g]['murata_S16A_scale_mean_M200c'] = info['mean_M200c']
        d = data[lens_ids[g]]
        sel = (d['bin'] >= 0) & (d['bin'] < nb)
        v = np.interp(np.log(d['rprop'][sel]), np.log(RGRID), prof)
        num[g], wsum[g] = np.zeros(nb), np.zeros(nb)
        np.add.at(num[g], d['bin'][sel], d['wls'][sel]*v); np.add.at(wsum[g], d['bin'][sel], d['wls'][sel])

    def slope_fit(label, xkey, zero_low_support=False):
        gs = samples[label][0]
        y = covs[label]['t'][FIT_BINS]
        icov = np.linalg.inv(covs[label]['adopted'][np.ix_(FIT_BINS, FIT_BINS)])
        D = sum(wsum[g] for g in gs)
        xs = {g: 0.0 if zero_low_support and lens[g]['inner_support'] < SUPPORT_MIN else lens[g][xkey] for g in gs}
        p0 = (sum(num[g] for g in gs)/D)[FIT_BINS]
        p1 = (sum(xs[g]*num[g] for g in gs)/D)[FIT_BINS]
        chi = []
        for b in BGRID:
            t = p0+b*p1
            F = t @ icov @ t
            a = (y @ icov @ t)/F
            r = y-a*t
            chi.append(r @ icov @ r)
        chi = np.array(chi)
        i = int(np.argmin(chi))
        inside = BGRID[chi <= chi[i]+1]
        T = np.c_[p0, p1]
        Fm = T.T @ icov @ T
        cov_ac = np.linalg.inv(Fm)
        ac = cov_ac @ T.T @ icov @ y
        t0 = p0
        a0 = (y @ icov @ t0)/(t0 @ icov @ t0)
        chi_b0 = float(chi[np.argmin(np.abs(BGRID))])
        xv = np.array(list(xs.values()))
        return dict(sample=label, predictor=xkey, zero_low_support=zero_low_support, n_lenses=len(gs),
                    n_zeroed=int(sum(1 for g in gs if zero_low_support and lens[g]['inner_support'] < SUPPORT_MIN)),
                    x_values=xs, best_b=float(BGRID[i]), b_lo68=float(inside.min()), b_hi68=float(inside.max()),
                    interval_at_grid_edge=bool(inside.min() <= BGRID[0] or inside.max() >= BGRID[-1]),
                    chi2_min=float(chi[i]), dof=len(FIT_BINS)-2, chi2_b0=chi_b0, delta_chi2_b0=chi_b0-float(chi[i]),
                    amplitude_b0=float(a0), amplitude_b0_se=float(1/np.sqrt(t0 @ icov @ t0)),
                    linear_a=float(ac[0]), linear_c=float(ac[1]), linear_cov=cov_ac.tolist(),
                    min_modulation_at_best=float((1+BGRID[i]*xv).min()))

    hm = {g: HaloModel(cosmo, lens_resp[g]['lens_z'], RGRID, two_halo=True, miscenter=False) for g in groups}

    def mass_fit(label):
        gs = samples[label][0]
        y = covs[label]['t'][FIT_BINS]
        icov = np.linalg.inv(covs[label]['adopted'][np.ix_(FIT_BINS, FIT_BINS)])
        D = sum(wsum[g] for g in gs)
        chi = []
        for lm in LOGM:
            M = 10**lm
            m = np.zeros(nb)
            for g in gs:
                prof = hm[g].profiles(M, float(cosmo.duffy_c(M, lens_resp[g]['lens_z'])))[1]
                d = data[lens_ids[g]]
                sel = (d['bin'] >= 0) & (d['bin'] < nb)
                np.add.at(m, d['bin'][sel], d['wls'][sel]*np.interp(np.log(d['rprop'][sel]), np.log(RGRID), prof))
            r = y-(m/D)[FIT_BINS]
            chi.append(r @ icov @ r)
        chi = np.array(chi)
        post = np.exp(-0.5*(chi-chi.min())); post /= post.sum()
        cdf = np.cumsum(post)
        q = lambda f: float(np.interp(f, cdf, LOGM))
        return dict(sample=label, lenses=gs, median_log10_M200c=q(0.5), lo68=q(0.16), hi68=q(0.84), chi2_min=float(chi.min()),
                    dof=len(FIT_BINS)-1, detection_sigma=float(np.sqrt(max(0, y @ icov @ y-chi.min()))), posterior=post,
                    delta_sigma=y.tolist(), se_adopted=np.sqrt(np.diag(covs[label]['adopted'])[FIT_BINS]).tolist())
    fits = [slope_fit('all colours', 'x_icl'), slope_fit('all colours', 'x_icl', zero_low_support=True),
            slope_fit('all colours', 'x_sat'), slope_fit(f'all colours, no {OUTLIER}', 'x_icl')]
    halves = {k: mass_fit(k) for k in ('ICL high', 'ICL low')}
    ph, pl = halves['ICL high'].pop('posterior'), halves['ICL low'].pop('posterior')
    step = LOGM[1]-LOGM[0]
    diff = np.convolve(ph, pl[::-1])
    dgrid = (np.arange(len(diff))-(len(LOGM)-1))*step
    cdf = np.cumsum(diff)/diff.sum()
    qd = lambda f: float(np.interp(f, cdf, dgrid))
    for k, gs in (('ICL high', high), ('ICL low', low)):
        halves[k]['murata_amplitude'] = slope_fit(k, 'x_icl')['amplitude_b0']
        halves[k]['murata_amplitude_se'] = slope_fit(k, 'x_icl')['amplitude_b0_se']
    output.mkdir(parents=True)
    summary = dict(schema='astrafek-s16a-primary-icl-mass-v1', science_measurement=True, new_query=False,
                   icl_table=str(ICL), icl_table_sha256=sha(ICL), standardisation=scale, split_median_x=med,
                   lenses=lens, slope_fits=fits, halves=halves,
                   half_difference_log10_M200c=dict(median=qd(0.5), lo68=qd(0.16), hi68=qd(0.84), p_high_le_low=float(cdf[np.searchsorted(dgrid, 0)]),
                                                    assumption='halves independent (shared sources and LSS ignored)'),
                   richness_scale=RICH_S16A, fit_bins=FIT_BINS,
                   limitations=['ICL inner common support 0.00-0.36; low-support lenses kept in the baseline (x = 0 variant).',
                                'i and i2 mixed; standardised per filter, no cross-filter calibration.',
                                'ICL measurement noise not propagated into x (errors-in-variables ignored, biases b toward 0).',
                                'Halves treated as independent for the mass difference.',
                                'Inherits the primary-definition limitations (0-0.4 Mpc not used, boost 1, extra-light bound).'],
                   runner_sha256=sha(Path(__file__)))
    (output/'summary.json').write_text(json.dumps(summary, indent=2, default=float)+'\n')
    return summary


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('/home/kjhan/BACKUP/Astrafek/s16a_primary_icl_mass_20261128_01'))
    s = run(parser.parse_args().output)
    u = 1e-12
    for g, v in s['lenses'].items():
        print(g, v['filter'], f"icl {v['icl_relative_contrast']:.2f} x {v['x_icl']:+.2f} sat x {v['x_sat']:+.2f} support {v['inner_support']:.3f} N {v['n_mem']:.1f} logM_Murata {np.log10(v['murata_S16A_scale_mean_M200c']):.2f}")
    print('standardisation', json.dumps(s['standardisation']))
    for f in s['slope_fits']:
        print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in f.items() if k not in ('x_values', 'linear_cov')}, 'se_c', round(np.sqrt(f['linear_cov'][1][1]), 3))
    for k, h in s['halves'].items():
        print(k, h['lenses'], f"logM {h['median_log10_M200c']:.2f} +{h['hi68']-h['median_log10_M200c']:.2f} -{h['median_log10_M200c']-h['lo68']:.2f} chi2 {h['chi2_min']:.2f}/{h['dof']} det {h['detection_sigma']:.1f} a_Murata {h['murata_amplitude']:.2f}±{h['murata_amplitude_se']:.2f}",
              'DS', np.round(np.array(h['delta_sigma'])*u, 1), '±', np.round(np.array(h['se_adopted'])*u, 1))
    print('high - low', s['half_difference_log10_M200c'])
