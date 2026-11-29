#!/usr/bin/env python3
"""S16A primary-definition stacked Delta Sigma of the 135 expansion lenses minus the 265 pooled randoms. Local only.

User decision 2026-11-29 ("진행"). The estimator, source cuts, photo-z multiplier and colour split are those of
measure_s16a_primary_delta_sigma (HANDOVER 2026-11-27), with the pooled-random design of HANDOVER 2026-11-28:
- Sources: Y1 table-4 selection + numeric calibration, photoz_best and photoz_risk_best present,
  photoz_best - z_l > 0.2, Ephor_AB err95_min > z_l (a missing or negative interval fails), dereddened i > 23.
- Every random disc is reused for every lens at that lens's z (Sigma_crit, proper radius D_A(z_l) theta, cuts);
  the random sums are pooled over all (lens, random) pairs, so each lens carries all 265 randoms
  (the pilot carried its own ~7). Empty random discs contribute nothing.
- DS = sum w_ls (e_t - c_t) Sigma_crit / [2 R (1 + K) sum w_ls], R, K w_ls-weighted per sample; DS_lens - DS_random.
  Boost = 1 (pre-registered primary definition); a raw source-count boost is reported as a diagnostic only.
- Photo-z multiplier: per-lens COSMOS response, stacked per bin with the observed lens w_ls; 200-draw COSMOS bootstrap.
- Errors: delete-one jackknife over the 15 fixed k-means regions (lenses and randoms of a region), analytic shape
  noise, multiplier bootstrap. Fit range 0.4-3 Mpc; 0-0.4 Mpc reported but flagged.
- Samples: all colours; blue (g-i <= the pooled random primary tertile).
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

import measure_s16a_primary_delta_sigma as pm
import prepare_s16a_expansion_id_supplement as q3
import prepare_s16a_expansion_source_pairs as q2
import submit_s16a_expansion_id_supplement as s3
import submit_s16a_expansion_source_pairs as s2
from audit_s16a_afterburner_mask_effects import tangent_arcsec
from audit_s16a_outer_excess_split import colour, new_quality, pilot_quality
from audit_s16a_pz_dilution import load_pz, num
from audit_s16a_random_extension_boosts import receipt, rows
from audit_s23b_s16a_quality_supplement import numeric_calibration
from audit_s23b_s16a_shape_qa_pilot import RADIAL_EDGES
from s16a_y1_source_contract import finite, select_row
from select_s16a_random_centres import sha

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from ogfkit.wl_photoz import point_redshift_response, stack_photoz_response  # noqa: E402
from ogfkit.wlcluster import C_KMS, G_MPC, Cosmology, tangential  # noqa: E402

SEED, BOOT, FIT = pm.SEED, pm.BOOT, pm.FIT
NB = len(RADIAL_EDGES)-1
ARCSEC = np.pi/180/3600
Q = ('w', 'wt', 'wx', 'wm', 'wr', 'n', 'var')


def load_sources():
    """Pair rows of the seven Q2 receipts and per-object primary inputs from all quality/interval receipts."""
    prov, pairs = {}, []
    for part in q2.PARTS:
        res, s = receipt(q2.OUTPUT[part], s2.APPROVED_SHA[part])
        prov['pairs_'+part] = sha(res/'download_summary.json')
        pairs += list(rows(res, sorted(s['output_sha256'])))
    quality, pz = {}, {}
    for part in range(1, q3.PARTS+1):
        res, s = receipt(q3.output(part), s3.APPROVED_SHA[part])
        prov[f'id_part_{part:02d}'] = sha(res/'download_summary.json')
        for r in rows(res, sorted(s['output_sha256'])):
            (quality if r.keys() >= {'is_primary'} else pz)[r['object_id']] = r
    clash = Counter()
    for name, extra in (('quality', {**pilot_quality(), **new_quality()}), ('pz', load_pz()[0])):
        target = quality if name == 'quality' else pz
        key = 'photoz_best' if name == 'quality' else 'ephor_ab_photoz_err95_min'
        for o, r in extra.items():
            if o in target:
                clash[name+'_overlap'] += 1
                clash[name+'_differs'] += target[o][key] != r[key]
            else:
                target[o] = r
    prov['photoz_interval_receipt'] = load_pz()[1]
    obj = {}
    for p in pairs:
        o = p['object_id']
        if o in obj:
            continue
        q = quality[o]
        merged = {**{k: v for k, v in q.items() if k != 'object_id'}, **p}
        ok = (select_row(merged)['table4_diagnostic'] == 'pass' and numeric_calibration(merged)
              and finite(q['photoz_best']) is not None and finite(q['photoz_risk_best']) is not None)
        obj[o] = (ok, num(q['photoz_best']), num(pz[o]['ephor_ab_photoz_err95_min']) if o in pz else np.nan,
                  num(q['i_mag'])-num(q['a_i']), colour(q))
    return pairs, obj, prov, dict(clash)


def centres():
    L, R = q2.selection()
    zl = {l['lens_id']: float(l['z_cl']) for l in csv.DictReader((q2.SELECTION/'lens_regions.tsv').open(), delimiter='\t')}
    for c in L:
        c['z'] = zl[c['lens_id']]
    return L, R


def arrays(pairs, obj, members):
    """Per-centre source arrays: theta (rad), e_t, e_x, calibration, cut inputs."""
    by = {c['center_id']: [] for c in members}
    for p in pairs:
        if p['center_id'] in by and obj[p['object_id']][0]:
            by[p['center_id']].append(p)
    out = {}
    for c in members:
        P = by[c['center_id']]
        x, y = tangent_arcsec([float(p['source_ra']) for p in P], [float(p['source_dec']) for p in P], c['ra_deg'], c['dec_deg'])
        f = {k: np.array([float(p[k]) for p in P]) for k in ('e1', 'e2', 'c1', 'c2', 'm', 'rms_e', 'sigma_e', 'weight')}
        et, ex = tangential(x, y, f['e1']-f['c1'], f['e2']-f['c2'])
        o = np.array([obj[p['object_id']][1:] for p in P], float).reshape(-1, 4)
        out[c['center_id']] = dict(theta=np.hypot(x, y)*ARCSEC, et=et, ex=ex, m=f['m'], rms2=f['rms_e']**2, err2=f['rms_e']**2+f['sigma_e']**2,
                                   w=f['weight'], zs=o[:, 0], e95=o[:, 1], imag=o[:, 2], gi=o[:, 3])
    return out


def concat(parts, cids, label):
    d = {k: np.concatenate([parts[c][k] for c in cids]) for k in parts[cids[0]]}
    d[label] = np.concatenate([np.full(len(parts[c]['w']), i) for i, c in enumerate(cids)])
    return d


def binned(d, zl, cosmo, groups, ng, blue_max=None):
    """Sums Q per (group, bin) for one lens redshift; groups indexes d's rows."""
    keep = (d['zs']-zl > .2) & (d['e95'] > zl) & (d['imag'] > 23)
    if blue_max is not None:
        keep &= d['gi'] <= blue_max
    chil = float(cosmo.comoving(zl))
    r = d['theta'][keep]*chil/(1+zl)
    b = np.digitize(r, RADIAL_EDGES)-1
    ok = (b >= 0) & (b < NB)
    idx = np.flatnonzero(keep)[ok]
    b = b[ok]
    sinv = 4*np.pi*G_MPC/C_KMS**2*chil/(1+zl)*(1-chil/cosmo.comoving(d['zs'][idx]))
    w = d['w'][idx]*sinv**2
    vals = (w, w*d['et'][idx]/sinv, w*d['ex'][idx]/sinv, w*d['m'][idx], w*d['rms2'][idx], np.ones_like(w), d['w'][idx]**2*sinv**2*d['err2'][idx])
    k = groups[idx]*NB+b
    return np.stack([np.bincount(k, v, ng*NB).reshape(ng, NB) for v in vals], -1)


def blue_threshold(R, lens_z):
    """Pilot rule: tertile of g-i over all selected random (lens, source) combinations."""
    gi, cnt = R['gi'], np.zeros(len(R['gi']))
    for zl in lens_z:
        cnt += (R['zs']-zl > .2) & (R['e95'] > zl) & (R['imag'] > 23)
    v = np.repeat(gi, cnt.astype(int))
    return float(np.nanpercentile(v, 100/3))


def ds(s):
    w = s[..., 0]
    with np.errstate(invalid='ignore', divide='ignore'):
        norm = 2*(1-s[..., 4]/w)*(1+s[..., 3]/w)*w
        return s[..., 1]/norm, s[..., 2]/norm, np.sqrt(s[..., 6])/norm


def run(output):
    if output.exists():
        raise FileExistsError(output)
    cosmo = Cosmology()
    L, R = centres()
    for c in L:
        if abs(c['radius_arcsec']*ARCSEC*float(cosmo.comoving(c['z']))/(1+c['z'])-3.0) > 1e-3:
            raise ValueError('lens radius is not 3 Mpc at z_cl '+c['center_id'])
    pairs, obj, prov, clash = load_sources()
    lp, rp = arrays(pairs, obj, L), arrays(pairs, obj, R)
    regions = sorted({c['region'] for c in L} | {c['region'] for c in R})
    K = len(regions)
    Rd = concat(rp, [c['center_id'] for c in R], 'disc')
    rreg = np.array([c['region'] for c in R])[Rd['disc']]
    lens_z = [c['z'] for c in L]
    t1 = blue_threshold(Rd, lens_z)
    # S[sample]: lens sums (nL, NB, Q) and random sums (nL, K, NB, Q)
    S = {}
    for name, bm in (('all colours', None), ('blue', t1)):
        Ls = np.stack([binned(lp[c['center_id']], c['z'], cosmo, np.zeros(len(lp[c['center_id']]['w']), int), 1, bm)[0] for c in L])
        Rs = np.stack([binned(Rd, c['z'], cosmo, rreg, K, bm) for c in L])
        S[name] = (Ls, Rs)
    lreg = np.array([c['region'] for c in L])

    C, cinfo = pm.cosmos()

    def responses(zl, idx=None):
        p, r, sh, so, e95, im = (C[k] if idx is None else C[k][idx] for k in ('photo', 'ref', 'shape', 'som', 'err95', 'imag'))
        prim = (p > zl+0.2) & (e95 > zl) & (im > 23)
        return point_redshift_response(zl, p[prim], r[prim], sh[prim], so[prim], cosmo)['response'], int(prim.sum())
    resp0 = np.array([responses(z)[0] for z in lens_z])
    rng = np.random.default_rng(SEED)
    nC = len(C['photo'])
    boot = np.array([[responses(z, idx)[0] for z in lens_z] for idx in (rng.integers(0, nC, nC) for _ in range(BOOT))])

    def profile(Ls, Rs, lmask, rmask, resp):
        L_ = Ls[lmask].sum(0)
        R_ = Rs[lmask][:, rmask].sum((0, 1))
        mult = np.array([1/stack_photoz_response(resp[lmask], Ls[lmask][:, k, 0])['response'] if L_[k, 0] > 0 else np.nan
                         for k in range(NB)])
        (lt, lx, le), (rt, rx, re) = ds(L_), ds(R_)
        return dict(mult=mult, lens_t=lt*mult, rand_t=rt*mult, lens_x=lx*mult, rand_x=rx*mult, dst=(lt-rt)*mult, dsx=(lx-rx)*mult,
                    shape_se=np.hypot(le, re)*mult, n_lens=L_[:, 5], n_rand=R_[:, 5], wL=L_[:, 0], wR=R_[:, 0])

    allL, allR = np.ones(len(L), bool), np.ones(K, bool)
    fit = [k for k in range(NB) if RADIAL_EDGES[k] >= FIT[0]-1e-9 and RADIAL_EDGES[k+1] <= FIT[1]+1e-9]
    results, stats = [], {}
    nonempty = sum(len(rp[c['center_id']]['w']) > 0 for c in R)
    for name, (Ls, Rs) in S.items():
        base = profile(Ls, Rs, allL, allR, resp0)
        jk = {key: np.array([profile(Ls, Rs, lreg != g, np.array(regions) != g, resp0)[key] for g in regions]) for key in ('dst', 'dsx')}
        jse = {key: np.sqrt((K-1)/K*np.nansum((v-np.nanmean(v, 0))**2, 0)) for key, v in jk.items()}
        bse = np.nanstd([profile(Ls, Rs, allL, allR, b)['dst'] for b in boot], 0, ddof=1)
        tot = np.sqrt(jse['dst']**2+bse**2)
        boost = base['wL']/(base['wR']/len(R))
        boost_ne = base['wL']/(base['wR']/nonempty)
        for k in range(NB):
            results.append(dict(sample=name, r_lo=RADIAL_EDGES[k], r_hi=RADIAL_EDGES[k+1], in_fit_range=k in fit,
                                delta_sigma_t=base['dst'][k], jackknife_se=jse['dst'][k], shape_noise_se=base['shape_se'][k],
                                multiplier_se=bse[k], total_se=tot[k], delta_sigma_x=base['dsx'][k], jackknife_se_x=jse['dsx'][k],
                                lens_t=base['lens_t'][k], random_t=base['rand_t'][k], multiplier=base['mult'][k],
                                n_lens=int(base['n_lens'][k]), n_random_pairs=int(base['n_rand'][k]),
                                boost_diag_all_discs=boost[k], boost_diag_nonempty_discs=boost_ne[k]))
        stats[name] = dict(snr_fit_range_diag=float(np.sqrt(sum((base['dst'][k]/tot[k])**2 for k in fit))),
                           chi2_cross_fit_range=float(sum((base['dsx'][k]/jse['dsx'][k])**2 for k in fit)), dof=len(fit),
                           jackknife_over_shape_fit_range=[float(jse['dst'][k]/base['shape_se'][k]) for k in fit])
    output.mkdir(parents=True)
    with (output/'delta_sigma.tsv').open('w', newline='') as stream:
        w = csv.DictWriter(stream, fieldnames=list(results[0]), delimiter='\t', lineterminator='\n')
        w.writeheader(); w.writerows(results)
    ok = [o for o, v in obj.items() if v[0]]
    summary = dict(
        schema='astrafek-s16a-expansion-delta-sigma-v1', science_measurement=True, calibration_applied=True, new_query=False,
        units='table in Msun/Mpc^2', radial_edges_mpc=list(RADIAL_EDGES), fit_range_mpc=FIT,
        inner_flag='0-0.4 Mpc: systematics not settled (HANDOVER 2026-11-27 limitations 1-4)', cosmology=dict(H0=70.0, Om=0.3),
        n_lenses=len(L), n_randoms=len(R), n_random_discs_with_selected_sources=nonempty, jackknife_regions=K,
        lens_z_range=[min(lens_z), max(lens_z)], blue_gi_max=t1,
        sources=dict(pair_rows=len(pairs), unique=len(obj), selected_with_photoz=len(ok),
                     missing_interval_among_selected=int(sum(np.isnan(obj[o][2]) for o in ok)),
                     negative_err95_among_selected=int(sum(obj[o][2] < 0 for o in ok)), receipt_overlaps=clash),
        lens_photoz=dict(response_min=float(resp0.min()), response_max=float(resp0.max()),
                         per_lens={c['lens_id']: float(r) for c, r in zip(L, resp0)}),
        cosmos=cinfo, bootstrap=dict(n=BOOT, seed=SEED), fit_range_statistics=stats, receipt_summary_sha256=prov,
        selection_summary_sha256=q2.SELECTION_SHA,
        limitations=['Boost = 1 (primary definition); the boost columns are raw source-weight ratios (lens discs not FDFC-matched).',
                     'Extra-light tangential bias and crowding loss not corrected (as the pilot).',
                     'COSMOS calibration seeing transfer untested; COSMOS object bootstrap ignores field variance.',
                     'Diagonal S/N only; randoms pooled and reused for every lens (random sums correlated across lenses).',
                     'Lens z = S23B CAMIRA z_cl.'],
        runner_sha256=sha(Path(__file__)), output_sha256={'delta_sigma.tsv': sha(output/'delta_sigma.tsv')})
    (output/'summary.json').write_text(json.dumps(summary, indent=2, default=float)+'\n')
    return results, summary


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('/home/kjhan/BACKUP/Astrafek/s16a_expansion_delta_sigma_20261129_01'))
    results, summary = run(parser.parse_args().output)
    u = 1e-12
    for r in results:
        print(f"{r['sample']:12s} {r['r_lo']:>4}-{r['r_hi']:<4} {'fit' if r['in_fit_range'] else '   '} DS={r['delta_sigma_t']*u:7.2f}"
              f"±{r['total_se']*u:5.2f} (jk {r['jackknife_se']*u:5.2f} sn {r['shape_noise_se']*u:5.2f} pz {r['multiplier_se']*u:5.2f})"
              f" DSx={r['delta_sigma_x']*u:6.2f}±{r['jackknife_se_x']*u:5.2f} L={r['lens_t']*u:6.2f} R={r['random_t']*u:6.2f}"
              f" mult={r['multiplier']:.4f} B={r['boost_diag_all_discs']:.3f}/{r['boost_diag_nonempty_discs']:.3f} n={r['n_lens']}/{r['n_random_pairs']}")
    print(json.dumps({k: summary[k] for k in ('fit_range_statistics', 'sources', 'blue_gi_max', 'n_random_discs_with_selected_sources')}, indent=1, default=float))
