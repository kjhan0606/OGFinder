#!/usr/bin/env python3
"""Compare the S16A primary-definition stacked Delta Sigma with the CAMIRA mass-richness relation of Murata et al. 2019.

Local only; no new HSC query. Fixed before the run (user: "진행하시오", 2026-11-27):
- Relation: Murata et al. 2019 (PASJ 71, 107; arXiv:1904.07524) Eqs. 14-17, Planck column of Table 2 (posterior medians,
  read from the paper PDF): A 3.15, B 0.86, B_z -0.21, C_z 3.61, sigma_0 0.32, q -0.08, q_z 0.03, p_z 0.70;
  M_pivot 3e14 h^-1 Msun, z_pivot 0.6, M = M200m. Their Planck parameters: Ob h^2 0.02225, Oc h^2 0.1198, OL 0.6844
  (flat, h = sqrt((Ob h^2 + Oc h^2)/(1 - OL)) = 0.671, neutrinos ignored), sigma8 0.831, ns 0.9645.
- Richness and z: S23B CAMIRA N_mem and z_cl of the 11 lenses (catalogue sha 5af05702...). The relation was calibrated
  on S16A CAMIRA; the S23B richness scale is assumed equal (not verified).
- Per lens P(ln M | N, z) proportional to P(ln N | M, z) dn/dlnM (Tinker et al. 2008 200m, colossus), on 1e12-2e15 h^-1 Msun.
  Each mass converted to M200c (Duffy et al. 2008 c(M) via colossus) and to Msun; DeltaSigma from the same ogfkit model as
  the fit (NFW + linear two-halo, Duffy c200c, H0 70, Om 0.3), averaged over P(M|N) and over the lens pairs of each bin
  with the measurement weights. The cosmology difference between the relation and the profile model is ignored.
- Comparison on 0.4-3 Mpc with the adopted covariance (fit run _02): chi^2 of the prediction, best amplitude
  a = d C^-1 p / p C^-1 p with error, and <M200c> per lens. Sensitivity: A +- its error (other parameters fixed);
  no miscentring in the baseline, Murata-like f_cen 0.68 with sigma_off 0.4 Mpc as a variant.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from colossus.cosmology import cosmology as ccosmo
from colossus.halo import mass_adv
from colossus.lss import mass_function

from audit_s23b_s16a_shape_qa_pilot import RADIAL_EDGES
from measure_s16a_primary_delta_sigma import load_primary
from select_s16a_random_centres import sha

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from ogfkit.wlcluster import Cosmology, HaloModel  # noqa: E402

CAMIRA = Path('/gpfs/kjhan/Astrafek/data/catalogue_s23b_camira_2026-10-20_01/camira_s23b_wide_sm.tbl')
CAMIRA_SHA = '5af057028feab7976cd3ed389a7246cbe73add8bbb96891101f0f692b1de4d71'
FIT = Path('/home/kjhan/BACKUP/Astrafek/s16a_primary_delta_sigma_fit_20261127_02')
FIT_BINS = [3, 4, 5, 6, 7]
MURATA = dict(A=3.15, B=0.86, Bz=-0.21, Cz=3.61, s0=0.32, q=-0.08, qz=0.03, pz=0.70)
A_ERR = (0.07, 0.08)
MPIV, ZPIV = 3e14, 0.6
RICH_S20A = 1.107  # median N_S23B/N_S20A, z 0.3-0.6 (audit_camira_richness_scale, 2026-11-27)
RICH_S16A = 1.158  # median N_S23B/N_S16A wide (no star mask, Murata's catalogue), z 0.3-0.6 (audit_camira_s16a_richness_scale, 2026-11-28)
OBH2, OCH2, OL = 0.02225, 0.1198, 0.6844
H_M = float(np.sqrt((OBH2+OCH2)/(1-OL)))
LNM = np.linspace(np.log(1e12), np.log(2e15), 241)
RGRID = np.logspace(-2, np.log10(4.0), 160)


def p_lnN(lnN, M, z, par):
    lz, lm = np.log((1+z)/(1+ZPIV)), np.log(M/MPIV)
    mean = par['A']+par['B']*lm+par['Bz']*lz+par['Cz']*lz**2
    sig = par['s0']+par['q']*lm+par['qz']*lz+par['pz']*lz**2
    return np.exp(-0.5*((lnN-mean)/sig)**2)/sig


def set_relation_cosmology():
    ccosmo.setCosmology('murata19_planck', dict(flat=True, H0=100*H_M, Om0=1-OL, Ob0=OBH2/H_M**2, sigma8=0.831, ns=0.9645))


def lens_profile(cosmo, zl, N, par=MURATA, miscenter=False, samples=False):
    """DeltaSigma(RGRID) averaged over P(M200c | N, z) of one lens, and mass summaries (samples: also weights and per-mass profiles)."""
    Mh = np.exp(LNM)
    post = p_lnN(np.log(N), Mh, zl, par)*mass_function.massFunction(Mh, zl, mdef='200m', model='tinker08', q_out='dndlnM')
    post /= post.sum()
    keep = post > 1e-6*post.max()
    m200c_h = np.array([mass_adv.changeMassDefinitionCModel(m, zl, '200m', '200c', c_model='duffy08')[0] for m in Mh[keep]])
    m200c = m200c_h/H_M
    hm = HaloModel(cosmo, zl, RGRID, two_halo=True, miscenter=miscenter, f_cen=0.68, sigma_off=0.4)
    wk = post[keep]/post[keep].sum()
    profs = [hm.profiles(m, float(cosmo.duffy_c(m, zl)))[1] for m in m200c]
    prof = sum(w*p for w, p in zip(wk, profs))
    info = dict(z_cl=zl, n_mem=N, mean_M200m_h=float((post*Mh).sum()), mean_M200c=float((post[keep]/post[keep].sum()*m200c).sum()),
                median_log10_M200c=float(np.log10(np.interp(0.5, np.cumsum(post[keep])/post[keep].sum(), m200c))))
    if samples:
        return prof, info, wk, profs
    return prof, info


def run(output):
    if output.exists():
        raise FileExistsError(output)
    if sha(CAMIRA) != CAMIRA_SHA:
        raise ValueError('CAMIRA catalogue changed')
    cat = {}
    for line in CAMIRA.read_text().splitlines():
        if not line.startswith('#'):
            f = line.split()
            cat[f'S23B_{f[0]}'] = dict(z_cl=float(f[4]), n_mem=float(f[5]))
    set_relation_cosmology()
    cosmo = Cosmology()
    S = load_primary(cosmo)
    data, groups, lens_ids, lens_resp, nb = (S[k] for k in ('data', 'groups', 'lens_ids', 'lens_resp', 'nb'))
    C = np.load(FIT/'covariances.npz')['all colours|adopted'][np.ix_(FIT_BINS, FIT_BINS)]
    icov = np.linalg.inv(C)
    measured = json.loads((FIT/'summary.json').read_text())
    ref_t = None
    import csv
    with (FIT/'profile_errors.tsv').open() as stream:
        ref_t = np.array([float(r['delta_sigma_t']) for r in csv.DictReader(stream, delimiter='\t') if r['sample'] == 'all colours'])
    y = ref_t[FIT_BINS]
    per_lens = {}

    def predict(par, miscenter=False, nscale=1.0):
        num_, den = np.zeros(nb), np.zeros(nb)
        info = {}
        for g in groups:
            zl, N = cat[g]['z_cl'], cat[g]['n_mem']/nscale
            if abs(zl-lens_resp[g]['lens_z']) > 1e-6:
                raise ValueError('lens z differs from CAMIRA z_cl '+g)
            prof, info[g] = lens_profile(cosmo, zl, N, par, miscenter)
            d = data[lens_ids[g]]
            sel = (d['bin'] >= 0) & (d['bin'] < nb)
            v = np.interp(np.log(d['rprop'][sel]), np.log(RGRID), prof)
            np.add.at(num_, d['bin'][sel], d['wls'][sel]*v); np.add.at(den, d['bin'][sel], d['wls'][sel])
        return num_/np.where(den > 0, den, 1), info

    def compare(p):
        pf = p[FIT_BINS]
        F = float(pf @ icov @ pf)
        a = float(y @ icov @ pf)/F
        r = y-pf
        return dict(chi2_prediction=float(r @ icov @ r), dof=len(FIT_BINS), amplitude=a, amplitude_se=float(1/np.sqrt(F)),
                    prediction=p.tolist())
    cases = {}
    for name, par, mis, ns in (('Murata Planck medians', MURATA, False, 1.0), ('A + 1 sigma', dict(MURATA, A=MURATA['A']+A_ERR[0]), False, 1.0),
                               ('A - 1 sigma', dict(MURATA, A=MURATA['A']-A_ERR[1]), False, 1.0), ('miscentring f 0.68, 0.4 Mpc', MURATA, True, 1.0),
                               ('N on the S20A scale (/1.107)', MURATA, False, RICH_S20A),
                               ('N on the S16A scale (/1.158)', MURATA, False, RICH_S16A)):
        p, info = predict(par, mis, ns)
        cases[name] = dict(compare(p), lenses=info)
        cases[name]['weighted_log10_mean_M200c'] = None
        cases[name]['_info'] = info
        if name == 'Murata Planck medians':
            per_lens = info
    wts = {g: data[lens_ids[g]]['wls'][(data[lens_ids[g]]['bin'] >= 3)].sum() for g in groups}
    W = sum(wts.values())
    stack_pred = float(np.log10(sum(wts[g]/W*per_lens[g]['mean_M200c'] for g in groups)))
    for c in cases.values():
        info = c.pop('_info')
        c['weighted_log10_mean_M200c'] = float(np.log10(sum(wts[g]/W*info[g]['mean_M200c'] for g in groups)))
    base = next(f for f in measured['fits'] if f['name'] == 'baseline')
    output.mkdir(parents=True)
    summary = dict(schema='astrafek-s16a-primary-mass-richness-v1', science_measurement=True, new_query=False,
                   relation='Murata et al. 2019 Table 2 Planck medians', parameters=MURATA, h_relation=H_M, cases=cases,
                   weighted_log10_mean_M200c_prediction=stack_pred,
                   measured_fit=dict(median=base['median_log10_M200c'], lo68=base['lo68'], hi68=base['hi68']),
                   fit_bins=[(RADIAL_EDGES[k], RADIAL_EDGES[k+1]) for k in FIT_BINS], camira_sha256=CAMIRA_SHA,
                   fit_summary_sha256=sha(FIT/'summary.json'), covariance_sha256=sha(FIT/'covariances.npz'),
                   limitations=['S23B richness assumed on the S16A CAMIRA scale of Murata et al. 2019.',
                                'Only the A uncertainty propagated (no parameter covariance in the paper table).',
                                'Relation cosmology (Planck, h 0.671) differs from the profile model (H0 70, Om 0.3); ignored.',
                                'Murata used their own miscentring model; ours is a fixed Rayleigh variant only.'],
                   runner_sha256=sha(Path(__file__)))
    (output/'summary.json').write_text(json.dumps(summary, indent=2, default=float)+'\n')
    return summary, y


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('/home/kjhan/BACKUP/Astrafek/s16a_primary_mass_richness_20261128_03'))
    s, y = run(parser.parse_args().output)
    u = 1e-12
    print('data', np.round(y*u, 1))
    for n, c in s['cases'].items():
        print(f"{n:30s} logM={c['weighted_log10_mean_M200c']:.3f} chi2={c['chi2_prediction']:.2f}/{c['dof']} amp={c['amplitude']:.2f}±{c['amplitude_se']:.2f} pred={np.round(np.array(c['prediction'])[FIT_BINS]*u, 1)}")
    for g, v in s['cases']['Murata Planck medians']['lenses'].items():
        print(g, v)
    print('stack prediction log10 <M200c>', round(s['weighted_log10_mean_M200c_prediction'], 3), 'measured', s['measured_fit'])
