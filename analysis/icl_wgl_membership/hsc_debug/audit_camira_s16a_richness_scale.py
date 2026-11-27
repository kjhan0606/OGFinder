#!/usr/bin/env python3
"""Richness scale of S16A CAMIRA (Oguri et al. 2018; Murata et al. 2019 calibration) versus S20A and S23B.

Fixed before the run (user approval "승인", 2026-11-28): the three S16A Wide files from oguri/cluster_catalogs
commit d80734b1 (wide = 1921 clusters, the Oguri 2018 count; wide_sm; wide_smnew), each matched to S20A and S23B with
the same rules as audit_camira_richness_scale.py (mutual nearest within 1 arcmin, |dz|/(1+z) < 0.05). Statistics of
ln(N_other/N_S16A) overall and in z_cl 0.3-0.6 (by the S16A z), plus the 11 lenses.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from audit_camira_richness_scale import LENSES, RADIUS, DZ, S20A, S23B, load, stats, unit
from select_s16a_random_centres import sha

S16A = Path('/gpfs/kjhan/Astrafek/data/catalogue_s16a_camira_2026-11-28_01')
FILES = {'wide': 'cc570373a383fb26c838b500b19a62cb71e03d12a0e90f4243bc3396915cb478',
         'wide_sm': 'ebdea54fd091cb2bf9cddb8e3872ca776c78807a2c65aa64b8b8679850a64703',
         'wide_smnew': '6dce55595a01f4b8b7428bd8d3c6b20cb95c0fecac8e9510c5dbeb4da36ce3b6'}
SHAS = {S23B: '5af057028feab7976cd3ed389a7246cbe73add8bbb96891101f0f692b1de4d71'}


def match(a, b):
    chord = 2*np.sin(np.radians(RADIUS)/2)
    ta, tb = cKDTree(unit(a['ra'], a['dec'])), cKDTree(unit(b['ra'], b['dec']))
    da, ia = tb.query(unit(a['ra'], a['dec']), distance_upper_bound=chord)
    _, ib = ta.query(unit(b['ra'], b['dec']), distance_upper_bound=chord)
    ok = np.isfinite(da)
    ok[ok] &= ib[ia[ok]] == np.flatnonzero(ok)
    ok[ok] &= np.abs(a['z'][ok]-b['z'][ia[ok]])/(1+a['z'][ok]) < DZ
    return ok, ia


def run(output):
    if output.exists():
        raise FileExistsError(output)
    if sha(S23B) != SHAS[S23B]:
        raise ValueError('S23B catalogue changed')
    others = {'S20A': load(S20A), 'S23B': load(S23B)}
    res = {}
    for name, h in FILES.items():
        p = S16A/f'camira_hsc_s16a_{name}.tbl'
        if sha(p) != h:
            raise ValueError(p)
        a = load(p)
        res[name] = dict(rows=len(a['id']))
        for on, b in others.items():
            ok, ia = match(a, b)
            A, B = np.flatnonzero(ok), ia[ok]
            lr = np.log(b['n'][B]/a['n'][A])
            za = a['z'][A]
            zr = (za >= 0.3) & (za < 0.6)
            nm = np.sqrt(a['n'][A]*b['n'][B])
            r = dict(n_matched=int(ok.sum()), all=stats(lr), z_lens_range=stats(lr[zr]))
            for lo, hi in ((15, 20), (20, 30), (30, 200)):
                r[f'z 0.3-0.6, geometric-mean N {lo}-{hi}'] = stats(lr[zr & (nm >= lo) & (nm < hi)])
            res[name][f'ln N_{on}/N_S16A'] = r
            if on == 'S23B':
                lens = []
                for lid in LENSES:
                    j = np.flatnonzero(b['id'][B] == lid)
                    row = dict(s23b_id=lid, matched=bool(len(j)))
                    if len(j):
                        k = A[j[0]]
                        row.update(s16a_id=int(a['id'][k]), z_s16a=float(a['z'][k]), n_s16a=float(a['n'][k]), n_s23b=float(b['n'][B][j[0]]))
                    lens.append(row)
                res[name]['lenses'] = lens
    summary = dict(schema='astrafek-camira-s16a-richness-scale-v1', science_measurement=False, new_query=False,
                   s16a_dir=str(S16A), s16a_sha256=FILES, s20a_sha256=sha(S20A), s23b_sha256=SHAS[S23B],
                   match=dict(radius_arcmin=RADIUS*60, dz_over_1pz=DZ, mutual_nearest=True), results=res,
                   runner_sha256=sha(Path(__file__)))
    output.mkdir(parents=True)
    (output/'summary.json').write_text(json.dumps(summary, indent=2)+'\n')
    return summary


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('/home/kjhan/BACKUP/Astrafek/camira_s16a_richness_scale_20261128_01'))
    s = run(parser.parse_args().output)
    for n, r in s['results'].items():
        print(n, r['rows'])
        for k in ('ln N_S20A/N_S16A', 'ln N_S23B/N_S16A'):
            x = r[k]
            print(' ', k, 'matched', x['n_matched'], 'all', {q: round(v, 4) if isinstance(v, float) else v for q, v in x['all'].items()})
            for q, v in x.items():
                if q.startswith('z'):
                    print('    ', q, {t: round(u, 4) if isinstance(u, float) else u for t, u in v.items()})
        print('  lenses', [ (l['s23b_id'], l.get('n_s16a'), l.get('n_s23b')) for l in r['lenses'] if l['matched']])
