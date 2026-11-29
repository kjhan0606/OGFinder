#!/usr/bin/env python3
"""Compare the S16A expansion stacked Delta Sigma (135 lenses) with the Murata et al. 2019 CAMIRA mass-richness relation.

User decision 2026-11-29 ("1->2으로 진행하시오"). Local only. As compare_s16a_primary_mass_richness (relation, Planck medians,
P(ln M | N, z) with Tinker 2008, Duffy 200m->200c, ogfkit NFW + two-halo profile, lens-pair weighted binning), with:
- richness: S23B N_mem and z_cl of the 135 lenses; baseline on the S16A scale (N / 1.158, HANDOVER 2026-11-28); S23B as is,
  A +- 1 sigma and miscentring (f 0.68, 0.4 Mpc) as variants;
- binning with the expansion lens weights (fit_s16a_expansion_delta_sigma.lens_weights), 0.4-3 Mpc;
- covariances (a) jackknife + multiplier diagonal and (b) random-disc null covariance, as the expansion fit;
- the pilot 11 lenses' richness distribution is reported for the pilot-expansion mass difference.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np

import compare_s16a_primary_mass_richness as cm
import fit_s16a_expansion_delta_sigma as fe
import measure_s16a_expansion_delta_sigma as me
from ogfkit.wlcluster import Cosmology
from select_s16a_random_centres import sha

FIT_BINS = cm.FIT_BINS
FIT_OUT = Path('/home/kjhan/BACKUP/Astrafek/s16a_expansion_delta_sigma_fit_20261129_01')
PILOT_LENSES = ['S23B_3012', 'S23B_3620', 'S23B_6290', 'S23B_8206', 'S23B_8310', 'S23B_8627', 'S23B_9013', 'S23B_9131', 'S23B_9307',
                'S23B_9828', 'S23B_10600']


def camira():
    if sha(cm.CAMIRA) != cm.CAMIRA_SHA:
        raise ValueError('CAMIRA catalogue changed')
    cat = {}
    for line in cm.CAMIRA.read_text().splitlines():
        if not line.startswith('#'):
            f = line.split()
            cat[f'S23B_{f[0]}'] = dict(z_cl=float(f[4]), n_mem=float(f[5]))
    return cat


def inputs(cosmo):
    """Lenses, lens weights, measured vector and the two covariances of the expansion fit."""
    if sha(fe.MEAS/'delta_sigma.tsv') != fe.MEAS_SHA:
        raise ValueError('measurement table changed')
    rows = [r for r in csv.DictReader((fe.MEAS/'delta_sigma.tsv').open(), delimiter='\t') if r['sample'] == 'all colours']
    L, _ = me.centres()
    pairs, obj, _, _ = me.load_sources()
    lp = me.arrays(pairs, obj, L)
    W, counts = fe.lens_weights(L, lp, cosmo)
    if counts.tolist() != [int(r['n_lens']) for r in rows]:
        raise ValueError('lens pair counts differ')
    y = np.array([float(rows[k]['delta_sigma_t']) for k in FIT_BINS])
    jk = np.array([float(rows[k]['jackknife_se']) for k in FIT_BINS]); pz = np.array([float(rows[k]['multiplier_se']) for k in FIT_BINS])
    T = np.array([d['t'] for d in json.loads((fe.NULL/'draws.json').read_text())])
    covs = dict(a=np.diag(jk**2+pz**2), b=np.cov(T.T, ddof=1)+np.diag(pz**2))
    return L, lp, W, y, covs


def run(output):
    if output.exists():
        raise FileExistsError(output)
    cat = camira()
    cm.set_relation_cosmology()
    cosmo = Cosmology()
    L, _, W, y, covs = inputs(cosmo)
    for c in L:
        if abs(cat[c['lens_id']]['z_cl']-c['z']) > 1e-6:
            raise ValueError('lens z differs from CAMIRA z_cl '+c['lens_id'])
    den = W.sum((0, 2))
    wfit = W[:, FIT_BINS].sum((1, 2))  # per-lens w_ls in the fit range

    def predict(par, miscenter, nscale):
        info, num = {}, np.zeros(fe.NB)
        for i, c in enumerate(L):
            prof, info[c['lens_id']] = cm.lens_profile(cosmo, c['z'], cat[c['lens_id']]['n_mem']/nscale, par, miscenter)
            num += W[i] @ prof
        return (num/np.where(den > 0, den, 1))[FIT_BINS], info

    def compare(p, C):
        icov = np.linalg.inv(C)
        F = float(p @ icov @ p)
        r = y-p
        return dict(chi2_prediction=float(r @ icov @ r), dof=len(FIT_BINS), amplitude=float(y @ icov @ p)/F, amplitude_se=float(1/np.sqrt(F)))
    cases = {}
    for name, par, mis, ns in (('S16A scale (/1.158), Murata medians', cm.MURATA, False, cm.RICH_S16A),
                               ('S23B scale as is', cm.MURATA, False, 1.0),
                               ('S16A scale, A + 1 sigma', dict(cm.MURATA, A=cm.MURATA['A']+cm.A_ERR[0]), False, cm.RICH_S16A),
                               ('S16A scale, A - 1 sigma', dict(cm.MURATA, A=cm.MURATA['A']-cm.A_ERR[1]), False, cm.RICH_S16A),
                               ('S16A scale, miscentring f 0.68, 0.4 Mpc', cm.MURATA, True, cm.RICH_S16A)):
        p, info = predict(par, mis, ns)
        cases[name] = dict(prediction_msun_pc2=(p*1e-12).tolist(), cov_a=compare(p, covs['a']), cov_b=compare(p, covs['b']),
                           weighted_log10_mean_M200c=float(np.log10(sum(wfit[i]*info[c['lens_id']]['mean_M200c'] for i, c in enumerate(L))/wfit.sum())),
                           lens_median_log10_M200c_range=[float(min(v['median_log10_M200c'] for v in info.values())),
                                                          float(max(v['median_log10_M200c'] for v in info.values()))])
        if name.startswith('S16A scale (/1.158)'):
            per_lens = {k: dict(z_cl=v['z_cl'], n_mem_s16a_scale=v['n_mem'], log10_mean_M200c=float(np.log10(v['mean_M200c']))) for k, v in info.items()}
    fit = json.loads((FIT_OUT/'summary.json').read_text())
    base = next(f for f in fit['fits'] if f['name'] == 'baseline (a)')
    nexp = np.array([cat[c['lens_id']]['n_mem'] for c in L]); npil = np.array([cat[g]['n_mem'] for g in PILOT_LENSES])
    q = lambda v: [float(x) for x in np.percentile(v, [0, 16, 50, 84, 100])]
    summary = dict(schema='astrafek-s16a-expansion-mass-richness-v1', science_measurement=True, new_query=False,
                   relation='Murata et al. 2019 Table 2 Planck medians', parameters=cm.MURATA, richness_scale_s16a=cm.RICH_S16A,
                   measured_msun_pc2=(y*1e-12).tolist(), measured_fit=dict(median=base['median_log10_M200c'], lo68=base['lo68'], hi68=base['hi68']),
                   cases=cases, per_lens=per_lens,
                   richness_s23b_quantiles_0_16_50_84_100=dict(expansion=q(nexp), pilot=q(npil)),
                   z_quantiles=dict(expansion=q([c['z'] for c in L]), pilot=q([cat[g]['z_cl'] for g in PILOT_LENSES])),
                   fit_summary_sha256=sha(FIT_OUT/'summary.json'), camira_sha256=cm.CAMIRA_SHA,
                   limitations=['S16A richness scale from one median ratio of matched systems (HANDOVER 2026-11-28).',
                                'Only the A uncertainty propagated.', 'Relation cosmology (Planck) vs profile model (H0 70, Om 0.3) ignored.',
                                'Cross component ~2 sigma above its null; covariance (a) diagonal, (b) without halo-to-halo scatter.'],
                   runner_sha256=sha(Path(__file__)))
    output.mkdir(parents=True)
    (output/'summary.json').write_text(json.dumps(summary, indent=2, default=float)+'\n')
    return summary


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('/home/kjhan/BACKUP/Astrafek/s16a_expansion_mass_richness_20261129_01'))
    s = run(parser.parse_args().output)
    print('data', np.round(s['measured_msun_pc2'], 1), 'fit', s['measured_fit'])
    for n, c in s['cases'].items():
        print(f"{n:42s} logM={c['weighted_log10_mean_M200c']:.3f} (a) chi2={c['cov_a']['chi2_prediction']:.1f} amp={c['cov_a']['amplitude']:.2f}±{c['cov_a']['amplitude_se']:.2f}"
              f" (b) chi2={c['cov_b']['chi2_prediction']:.1f} amp={c['cov_b']['amplitude']:.2f}±{c['cov_b']['amplitude_se']:.2f} pred={np.round(c['prediction_msun_pc2'], 1)}")
    print(json.dumps({k: s[k] for k in ('richness_s23b_quantiles_0_16_50_84_100', 'z_quantiles')}))
