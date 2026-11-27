#!/usr/bin/env python3
"""Richness scale of S23B CAMIRA versus S20A CAMIRA (local catalogues only; no download).

Fixed before the run (user: "2번으로 가정을 먼저 닫자", 2026-11-27): one-to-one matches, nearest S20A cluster within 1 arcmin
of an S23B cluster with |dz_cl|/(1+z) < 0.05, mutual nearest. Statistics of ln(N_S23B/N_S20A) (median, mean, robust scatter)
overall, in z_cl bins 0.3-0.45-0.6 (the lens range), and in S20A richness bins 15-20-30-200; lens matches separately.
Purpose: the Murata et al. 2019 relation was calibrated on S16A CAMIRA (Oguri et al. 2018); S20A is the updated version
of that catalogue, so S20A/S23B consistency is a necessary (not sufficient) condition for using S23B N_mem with it.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from select_s16a_random_centres import sha

S23B = Path('/gpfs/kjhan/Astrafek/data/catalogue_s23b_camira_2026-10-20_01/camira_s23b_wide_sm.tbl')
S20A = Path('/gpfs/kjhan/Astrafek/data/catalog/camira_s20a_wide_sm.tbl')
SHAS = {S23B: '5af057028feab7976cd3ed389a7246cbe73add8bbb96891101f0f692b1de4d71'}
LENSES = (3012, 9131, 9013, 8627, 6290, 10600, 9828, 3620, 8310, 8206, 9307)
RADIUS = 1/60
DZ = 0.05


def load(path):
    rows = [l.split() for l in path.read_text().splitlines() if not l.startswith('#') and l.strip()]
    return dict(id=np.array([int(r[0]) for r in rows]), ra=np.array([float(r[2]) for r in rows]), dec=np.array([float(r[3]) for r in rows]),
                z=np.array([float(r[4]) for r in rows]), n=np.array([float(r[5]) for r in rows]))


def unit(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.c_[np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)]


def stats(x):
    if len(x) == 0:
        return dict(n=0)
    q16, q50, q84 = np.percentile(x, [16, 50, 84])
    return dict(n=int(len(x)), median=float(q50), mean=float(x.mean()), se_mean=float(x.std(ddof=1)/np.sqrt(len(x))) if len(x) > 1 else None,
                half_width_68=float((q84-q16)/2), ratio_median=float(np.exp(q50)))


def run(output):
    if output.exists():
        raise FileExistsError(output)
    if sha(S23B) != SHAS[S23B]:
        raise ValueError('S23B catalogue changed')
    a, b = load(S23B), load(S20A)
    chord = 2*np.sin(np.radians(RADIUS)/2)
    ta, tb = cKDTree(unit(a['ra'], a['dec'])), cKDTree(unit(b['ra'], b['dec']))
    da, ia = tb.query(unit(a['ra'], a['dec']), distance_upper_bound=chord)
    db, ib = ta.query(unit(b['ra'], b['dec']), distance_upper_bound=chord)
    ok = np.isfinite(da)
    ok[ok] &= ib[ia[ok]] == np.flatnonzero(ok)
    ok[ok] &= np.abs(a['z'][ok]-b['z'][ia[ok]])/(1+a['z'][ok]) < DZ
    A, B = np.flatnonzero(ok), ia[ok]
    lr = np.log(a['n'][A]/b['n'][B])
    za, nb = a['z'][A], b['n'][B]
    out = dict(all=stats(lr), z_lens_range=stats(lr[(za >= 0.3) & (za < 0.6)]))
    for lo, hi in ((0.3, 0.45), (0.45, 0.6)):
        out[f'z {lo}-{hi}'] = stats(lr[(za >= lo) & (za < hi)])
    for lo, hi in ((15, 20), (20, 30), (30, 200)):
        s = (za >= 0.3) & (za < 0.6) & (nb >= lo) & (nb < hi)
        out[f'z 0.3-0.6, N_S20A {lo}-{hi}'] = stats(lr[s])
    # Eddington-free check: bin by the mean of the two richnesses
    nm = np.sqrt(a['n'][A]*nb)
    for lo, hi in ((15, 20), (20, 30), (30, 200)):
        s = (za >= 0.3) & (za < 0.6) & (nm >= lo) & (nm < hi)
        out[f'z 0.3-0.6, geometric-mean N {lo}-{hi}'] = stats(lr[s])
    lens = []
    for lid in LENSES:
        i = int(np.flatnonzero(a['id'] == lid)[0])
        j = ia[i] if np.isfinite(da[i]) else None
        row = dict(s23b_id=lid, z_s23b=float(a['z'][i]), n_s23b=float(a['n'][i]), matched=bool(ok[i]))
        if j is not None and j < len(b['id']):
            row.update(s20a_id=int(b['id'][j]), z_s20a=float(b['z'][j]), n_s20a=float(b['n'][j]),
                       sep_arcsec=float(np.degrees(2*np.arcsin(da[i]/2))*3600), ln_ratio=float(np.log(a['n'][i]/b['n'][j])))
        lens.append(row)
    # footprint-limited completeness: S23B clusters near any S20A cluster (within 0.5 deg) that are unmatched
    near = np.isfinite(tb.query(unit(a['ra'], a['dec']), distance_upper_bound=2*np.sin(np.radians(0.5)/2))[0])
    zr = (a['z'] >= 0.3) & (a['z'] < 0.6) & near
    summary = dict(schema='astrafek-camira-richness-scale-v1', science_measurement=False, new_query=False,
                   s23b_rows=len(a['id']), s20a_rows=len(b['id']), s20a_sha256=sha(S20A), s23b_sha256=SHAS[S23B],
                   match=dict(radius_arcmin=RADIUS*60, dz_over_1pz=DZ, mutual_nearest=True, n_matched=int(ok.sum())),
                   s23b_in_s20a_area_z03_06=dict(n=int(zr.sum()), matched=int((ok & zr).sum())),
                   ln_ratio_s23b_over_s20a=out, lenses=lens,
                   limitations=['S20A is the update of the S16A catalogue used by Murata et al. 2019, not S16A itself.',
                                'Matched pairs only; richness-threshold selection (N >= 15) biases ratios near the threshold.'],
                   runner_sha256=sha(Path(__file__)))
    output.mkdir(parents=True)
    (output/'summary.json').write_text(json.dumps(summary, indent=2)+'\n')
    return summary


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('/home/kjhan/BACKUP/Astrafek/camira_richness_scale_20261127_01'))
    print(json.dumps(run(parser.parse_args().output), indent=1))
