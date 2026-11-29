#!/usr/bin/env python3
"""ICL as a mass predictor at fixed richness: joint fit of the 135 per-lens S16A expansion Delta Sigma profiles.

User decision 2026-11-29 ("1->2으로 진행하시오"). As fit_s16a_primary_icl_mass_joint (pilot, 11 lenses), adapted to pooled randoms:
- Data: per lens l, lens term minus the pooled random term evaluated at z_l (all 265 discs), each side normalised per lens,
  times 1/response_l; all colours, 0.4-3 Mpc; lens-bins without lens-side sources dropped.
- Covariance: exact joint shape noise (every source once; the random term is shared by all lenses), COSMOS bootstrap
  (200, seed 2026112701, joint), Murata intrinsic scatter per lens (N on the S16A scale), and the random-term excess
  (stacked random-term jackknife variance minus its shape noise, audit_s16a_expansion_cross) as a term fully
  correlated across lenses, diagonal in bins. Variant without the excess term.
- Model a (1 + b x_l) m_l, m_l the binned Murata mean profile, x_l the standardised ICL relative contrast (same table and
  per-filter standardisation as the pilot). Profile chi^2 over b (a analytic), 68% by delta chi^2 = 1; GLS in (a, c = a b).
- Variants: a exp(b x); no intrinsic; no random excess; x = 0 for inner support < 0.1; without support < 0.1 lenses;
  satellite density ratio as predictor; 146 lenses = this plus the pilot 11 (pilot vectors, templates and covariance
  from s16a_primary_icl_mass_joint_20261128_01, block diagonal: shared sources between the two sets ignored).
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import chi2 as chi2_dist

import compare_s16a_expansion_mass_richness as cx
import compare_s16a_primary_mass_richness as cm
import fit_s16a_expansion_delta_sigma as fe
import measure_s16a_expansion_delta_sigma as me
from audit_s16a_afterburner_mask_effects import tangent_arcsec
from fit_s16a_primary_icl_mass import ICL, SUPPORT_MIN, standardise
from ogfkit.wlcluster import Cosmology
from select_s16a_random_centres import sha

FIT_BINS = cm.FIT_BINS
NF = len(FIT_BINS)
BGRID = np.arange(-3.0, 3.0001, 0.002)
CROSS = Path('/home/kjhan/BACKUP/Astrafek/s16a_expansion_cross_audit_20261129_01/summary.json')
PILOT = Path('/home/kjhan/BACKUP/Astrafek/s16a_primary_icl_mass_joint_20261128_01')
CHUNK = 20000


def extra(pairs, obj, members):
    """object ids and source azimuths per centre, in me.arrays order."""
    by = {c['center_id']: [] for c in members}
    for p in pairs:
        if p['center_id'] in by and obj[p['object_id']][0]:
            by[p['center_id']].append(p)
    out = {}
    for c in members:
        P = by[c['center_id']]
        x, y = tangent_arcsec([float(p['source_ra']) for p in P], [float(p['source_dec']) for p in P], c['ra_deg'], c['dec_deg'])
        out[c['center_id']] = (np.array([int(p['object_id']) for p in P], np.int64), np.arctan2(y, x))
    return out


def side(d, zl, cosmo):
    """Selected fit-range sources of one side at lens z: index, fit-bin index, w*sinv (=w_ls/sinv), sums for the norm."""
    keep = (d['zs']-zl > .2) & (d['e95'] > zl) & (d['imag'] > 23)
    chil = float(cosmo.comoving(zl))
    b = np.digitize(d['theta'][keep]*chil/(1+zl), me.RADIAL_EDGES)-1
    ok = np.isin(b, FIT_BINS)
    idx = np.flatnonzero(keep)[ok]; b = b[ok]
    sinv = 4*np.pi*me.G_MPC/me.C_KMS**2*chil/(1+zl)*(1-chil/cosmo.comoving(d['zs'][idx]))
    w = d['w'][idx]*sinv**2
    fb = np.searchsorted(FIT_BINS, b)
    S = np.zeros((NF, 4))
    for j, v in enumerate((w, w*d['et'][idx]/sinv, w*d['m'][idx], w*d['rms2'][idx])):
        S[:, j] = np.bincount(fb, v, NF)
    with np.errstate(invalid='ignore', divide='ignore'):
        norm = 2*(1-S[:, 3]/S[:, 0])*(1+S[:, 2]/S[:, 0])*S[:, 0]
        ds = S[:, 1]/norm
    return dict(idx=idx, fb=fb, a=d['w'][idx]*sinv/norm[fb], ds=ds)


def run(output):
    if output.exists():
        raise FileExistsError(output)
    cat = cx.camira()
    cm.set_relation_cosmology()
    cosmo = Cosmology()
    L, R = me.centres()
    names = [c['lens_id'] for c in L]
    pairs, obj, _, _ = me.load_sources()
    lp, rp = me.arrays(pairs, obj, L), me.arrays(pairs, obj, R)
    lx, rx = extra(pairs, obj, L), extra(pairs, obj, R)
    Rd = me.concat(rp, [c['center_id'] for c in R], 'disc')
    r_ids = np.concatenate([rx[c['center_id']][0] for c in R]); r_phi = np.concatenate([rx[c['center_id']][1] for c in R])
    for c in L:
        if len(lx[c['center_id']][0]) != len(lp[c['center_id']]['w']):
            raise ValueError('id order differs')
    if len(r_ids) != len(Rd['w']):
        raise ValueError('random id order differs')
    W, counts = fe.lens_weights(L, lp, cosmo)
    meas = [r for r in csv.DictReader((fe.MEAS/'delta_sigma.tsv').open(), delimiter='\t') if r['sample'] == 'all colours']
    if counts.tolist() != [int(r['n_lens']) for r in meas]:
        raise ValueError('lens pair counts differ from the measurement')
    # photo-z responses (point estimate and joint bootstrap, as the measurement)
    C, _ = me.pm.cosmos()

    def resp(z, idx=None):
        p, r, sh, so, e95, im = (C[k] if idx is None else C[k][idx] for k in ('photo', 'ref', 'shape', 'som', 'err95', 'imag'))
        m = (p > z+0.2) & (e95 > z) & (im > 23)
        return me.point_redshift_response(z, p[m], r[m], sh[m], so[m], cosmo)['response']
    r0 = np.array([resp(c['z']) for c in L])
    rng = np.random.default_rng(me.SEED)
    nC = len(C['photo'])
    rb = np.array([[resp(c['z'], ix) for c in L] for ix in (rng.integers(0, nC, nC) for _ in range(me.BOOT))])
    # per-lens vectors and linear coefficients
    uid_all = np.unique(np.concatenate([r_ids]+[lx[c['center_id']][0] for c in L]))
    r_uid = np.searchsorted(uid_all, r_ids)
    Y = np.zeros(len(L)*NF)
    ent_u, ent_row, ent_v1, ent_v2 = [], [], [], []
    for li, c in enumerate(L):
        d, ids_, phi = lp[c['center_id']], *lx[c['center_id']]
        Ls_, Rs_ = side(d, c['z'], cosmo), side(Rd, c['z'], cosmo)
        Y[li*NF:(li+1)*NF] = (Ls_['ds']-Rs_['ds'])/r0[li]
        for s_, sign, uid, ph, dd in ((Ls_, 1, np.searchsorted(uid_all, ids_), phi, d), (Rs_, -1, r_uid, r_phi, Rd)):
            a = sign*s_['a']/r0[li]*np.sqrt(dd['err2'][s_['idx']])
            p2 = 2*ph[s_['idx']]
            ent_u.append(uid[s_['idx']].astype(np.int32)); ent_row.append((li*NF+s_['fb']).astype(np.int32))
            ent_v1.append(-a*np.cos(p2)); ent_v2.append(-a*np.sin(p2))
    ent_u, ent_row, ent_v1, ent_v2 = (np.concatenate(v) for v in (ent_u, ent_row, ent_v1, ent_v2))
    order = np.argsort(ent_u, kind='stable')
    ent_u, ent_row, ent_v1, ent_v2 = ent_u[order], ent_row[order], ent_v1[order], ent_v2[order]
    n = len(L)*NF
    Csh = np.zeros((n, n))
    cuts = np.searchsorted(ent_u, np.arange(0, len(uid_all)+CHUNK, CHUNK))
    for s0, s1, u0 in zip(cuts[:-1], cuts[1:], range(0, len(uid_all)+CHUNK, CHUNK)):
        if s1 == s0:
            continue
        col = (ent_u[s0:s1]-u0).astype(np.int64)
        D = np.bincount(ent_row[s0:s1]*(2*CHUNK)+2*col, ent_v1[s0:s1], n*2*CHUNK)+np.bincount(ent_row[s0:s1]*(2*CHUNK)+2*col+1, ent_v2[s0:s1], n*2*CHUNK)
        D = D.reshape(n, 2*CHUNK)
        Csh += D @ D.T
    valid = np.isfinite(Y)
    # check: stacking the per-lens linear coefficients is not the stacked estimator, so verify only the per-lens vectors' finiteness
    Ypz = np.array([Y*np.repeat(r0/b, NF) for b in rb])
    Cpz = np.cov(Ypz[:, valid].T, ddof=1)
    Cpz_full = np.zeros((n, n)); Cpz_full[np.ix_(valid, valid)] = Cpz
    # random-term excess, fully correlated across lenses
    cross = json.loads(CROSS.read_text())
    ex = np.array([max(0.0, cross['split_terms'][k]['rand_t_jk']**2-cross['split_terms'][k]['rand_x_shape']**2) for k in FIT_BINS])*1e24
    Crx = np.kron(np.ones((len(L), len(L))), np.diag(ex))
    # Murata templates and intrinsic scatter (binned with the lens weights)
    M0, Cint = np.zeros(n), np.zeros((n, n))
    lens = {}
    for li, c in enumerate(L):
        _, info, wk, profs = cm.lens_profile(cosmo, c['z'], cat[c['lens_id']]['n_mem']/cm.RICH_S16A, cm.MURATA, samples=True)
        den = W[li].sum(1)
        V = np.array([(W[li] @ p/np.where(den > 0, den, 1))[FIT_BINS] for p in profs])
        m = wk @ V
        sl = slice(li*NF, (li+1)*NF)
        M0[sl] = m
        Cint[sl, sl] = (V-m).T @ ((V-m)*wk[:, None])
        lens[c['lens_id']] = dict(z=c['z'], n_mem_s16a_scale=cat[c['lens_id']]['n_mem']/cm.RICH_S16A, log10_mean_M200c_murata=float(np.log10(info['mean_M200c'])))
    # ICL predictors
    icl_rows = list(csv.DictReader(ICL.open(), delimiter='\t'))
    cols = {'x_icl': 'icl_relative_contrast_njy_arcsec2', 'x_sat': 'log10_inner_outer_candidate_density_ratio'}
    scale = {cc: standardise(icl_rows, cc) for cc in cols.values()}
    icl = {r['target_id']: r for r in icl_rows}
    missing = [g for g in names if g not in icl]
    if missing:
        raise ValueError(f'{len(missing)} lenses missing from the ICL table')
    for g in names:
        r = icl[g]
        lens[g].update(filter=r['filter'], inner_support=float(r['inner_common_support_fraction']),
                       **{k: (float(r[cc])-scale[cc][r['filter']]['median'])/scale[cc][r['filter']]['half_width_68'] for k, cc in cols.items()})
    # pilot block for the combined variant
    pj = np.load(PILOT/'joint_covariance.npz')
    psum = json.loads((PILOT/'summary.json').read_text())
    if sha(PILOT/'joint_covariance.npz') != psum['covariance_sha256']:
        raise ValueError('pilot joint covariance changed')
    pg = pj['groups'].tolist()
    plens = {p['lens']: p for p in psum['per_lens']}
    if psum['standardisation'] != scale:
        raise ValueError('pilot standardisation differs')

    def blocks(terms):
        Cx = sum({'shape': Csh, 'photoz': Cpz_full, 'intrinsic': Cint, 'random_excess': Crx}[t] for t in terms)
        return Cx

    def fit(name, gs, xkey='x_icl', zero_low=False, terms=('shape', 'photoz', 'intrinsic', 'random_excess'), form='linear', with_pilot=False):
        ix = np.concatenate([np.arange(names.index(g)*NF, (names.index(g)+1)*NF) for g in gs])
        ix = ix[valid[ix]]
        Cm = blocks(terms)[np.ix_(ix, ix)]
        y, m0 = Y[ix], M0[ix]
        xs = {g: 0.0 if zero_low and lens[g]['inner_support'] < SUPPORT_MIN else lens[g][xkey] for g in gs}
        xv = np.array([xs[names[i//NF]] for i in ix])
        if with_pilot:
            pv = pj['valid']
            Cp = (pj['shape']+pj['photoz']+pj['intrinsic'])[np.ix_(pv, pv)]
            Cm = np.block([[Cm, np.zeros((len(ix), Cp.shape[0]))], [np.zeros((Cp.shape[0], len(ix))), Cp]])
            y = np.r_[y, pj['Y'][pv]]; m0 = np.r_[m0, pj['M0'][pv]]
            px = np.repeat([0.0 if zero_low and plens[g]['inner_support'] < SUPPORT_MIN else plens[g][xkey] for g in pg], NF)[pv]
            xv = np.r_[xv, px]
        icov = np.linalg.inv(Cm)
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
        out = dict(name=name, n_lenses=len(gs)+(len(pg) if with_pilot else 0), n_entries=len(y), predictor=xkey, form=form, terms=list(terms),
                   zero_low_support=zero_low, best_b=float(BGRID[i]), b_lo68=float(inside.min()), b_hi68=float(inside.max()),
                   interval_at_grid_edge=bool(inside.min() <= BGRID[0] or inside.max() >= BGRID[-1]), a_at_best=float(amp[i]),
                   chi2_min=float(chi[i]), dof=len(y)-2, p_value=float(chi2_dist.sf(chi[i], len(y)-2)), chi2_b0=chi0,
                   delta_chi2_b0=chi0-float(chi[i]), a_b0=float(a0), a_b0_se=float(1/np.sqrt(F0)),
                   physical_b_range_linear=[float(-1/xv.max()) if xv.max() > 0 else None, float(-1/xv.min()) if xv.min() < 0 else None])
        if form == 'linear':
            T = np.c_[m0, xv*m0]
            cov = np.linalg.inv(T.T @ icov @ T)
            ac = cov @ T.T @ icov @ y
            out.update(gls_a=float(ac[0]), gls_c=float(ac[1]), gls_c_se=float(np.sqrt(cov[1, 1])), gls_corr_ac=float(cov[0, 1]/np.sqrt(cov[0, 0]*cov[1, 1])))
        return out
    low = [g for g in names if lens[g]['inner_support'] < SUPPORT_MIN]
    fits = [fit('baseline', names), fit('exponential a exp(b x)', names, form='exp'),
            fit('no intrinsic term', names, terms=('shape', 'photoz', 'random_excess')),
            fit('no random-term excess', names, terms=('shape', 'photoz', 'intrinsic')),
            fit('x = 0 for support < 0.1', names, zero_low=True), fit('without support < 0.1 lenses', [g for g in names if g not in low]),
            fit('satellite predictor', names, xkey='x_sat'),
            fit('146 lenses (with pilot 11)', names, with_pilot=True),
            fit('146 lenses, x = 0 for support < 0.1', names, zero_low=True, with_pilot=True)]
    Call = blocks(('shape', 'photoz', 'intrinsic', 'random_excess'))
    per = []
    for li, g in enumerate(names):
        sl = np.arange(li*NF, (li+1)*NF)[valid[li*NF:(li+1)*NF]]
        if not len(sl):
            continue
        ic = np.linalg.inv(Call[np.ix_(sl, sl)]); m = M0[sl]
        per.append(dict(lens=g, **lens[g], a=float(Y[sl] @ ic @ m/(m @ ic @ m)), a_se=float(1/np.sqrt(m @ ic @ m)), bins_used=len(sl)))
    output.mkdir(parents=True)
    np.savez(output/'joint_covariance.npz', Y=Y, valid=valid, M0=M0, shape=Csh, photoz=Cpz_full, intrinsic=Cint, random_excess=Crx, groups=np.array(names))
    tr = lambda M: float(np.trace(M[np.ix_(valid, valid)]))
    summary = dict(schema='astrafek-s16a-expansion-icl-mass-joint-v1', science_measurement=True, new_query=False,
                   icl_table_sha256=sha(ICL), standardisation=scale, fit_bins=FIT_BINS, richness_scale=cm.RICH_S16A,
                   n_lenses=len(L), n_low_support=len(low), n_unique_sources=int(len(uid_all)), n_entries_used=int(valid.sum()),
                   empty_lens_bins={g: [FIT_BINS[k] for k in range(NF) if not valid[i*NF+k]] for i, g in enumerate(names) if not valid[i*NF:(i+1)*NF].all()},
                   random_excess_se_msun_pc2=(np.sqrt(ex)*1e-12).tolist(),
                   noise_traces=dict(shape=tr(Csh), photoz=tr(Cpz_full), intrinsic=tr(Cint), random_excess=tr(Crx)),
                   x_icl_quantiles=[float(v) for v in np.percentile([lens[g]['x_icl'] for g in names], [0, 16, 50, 84, 100])],
                   fits=fits, per_lens=per,
                   limitations=['ICL measurement noise not propagated into x (attenuates b).',
                                'Intrinsic term from the Murata posterior at the median parameters, fixed.',
                                'Random-term excess modelled as fully correlated across lenses and diagonal in bins (from the stacked jackknife).',
                                'Cross component ~2 sigma above its null; not corrected.',
                                'i and i2 standardised separately; 146-lens variant ignores sources shared between pilot and expansion.',
                                'Inherits the primary-definition limitations (0-0.4 Mpc not used, boost 1, extra-light bound).'],
                   runner_sha256=sha(Path(__file__)), covariance_sha256=sha(output/'joint_covariance.npz'))
    (output/'summary.json').write_text(json.dumps(summary, indent=2, default=float)+'\n')
    return summary


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('/home/kjhan/BACKUP/Astrafek/s16a_expansion_icl_mass_joint_20261129_01'))
    s = run(parser.parse_args().output)
    u = 1e-12
    print('traces', {k: round(v*u*u, 1) for k, v in s['noise_traces'].items()}, 'sources', s['n_unique_sources'], 'entries', s['n_entries_used'],
          'random excess se', np.round(s['random_excess_se_msun_pc2'], 2), 'x quantiles', np.round(s['x_icl_quantiles'], 2))
    for f in s['fits']:
        print(f"{f['name']:38s} n={f['n_lenses']} b={f['best_b']:+.3f} [{f['b_lo68']:+.3f},{f['b_hi68']:+.3f}] edge={f['interval_at_grid_edge']} "
              f"a={f['a_at_best']:.2f} chi2={f['chi2_min']:.1f}/{f['dof']} dchi2(b=0)={f['delta_chi2_b0']:.2f} a0={f['a_b0']:.2f}±{f['a_b0_se']:.2f}"
              + (f" c={f['gls_c']:+.3f}±{f['gls_c_se']:.3f} corr={f['gls_corr_ac']:+.2f}" if f['form'] == 'linear' else ''))
