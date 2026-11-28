"""Acceptance check of the global S16A expansion FDFC grid against the accepted lens-relative grid of the 11 pilot lenses.

Both grids give a per-cell FDFC decision (n_primary >= 20 and n_fdfc/n_primary >= 0.5) on different 1-arcmin lattices,
so they are compared on a common 0.25-arcmin point lattice: (1) every point within 89 arcmin of a pilot lens that lies in a
downloaded tile, and (2) the disc FDFC fraction of the 11 lens discs and the 76 selected random discs. Local files only.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np

import prepare_s16a_expansion_footprint as p
import select_s16a_random_centres as sel

SELECTED = Path('/home/kjhan/BACKUP/Astrafek/s16a_random_centre_selection_20261126_01/selected_centres.tsv')
STEP = 0.25/60


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_new():
    res = p.OUTPUT['fdfc']/'results'
    s = json.loads((res/'download_summary.json').read_text())
    tiles = {t['tile_id']: t for t in p.tiles()}
    grids = {}
    for name, digest in s['output_sha256'].items():
        if sha(res/name) != digest:
            raise ValueError('expansion FDFC CSV changed '+name)
        with (res/name).open() as stream:
            reader = csv.reader(stream)
            head = [h.lstrip('# ').strip() for h in next(reader)]
            for r in reader:
                r = dict(zip(head, r))
                grids.setdefault(r['tile_id'], {})[(int(r['cell_x']), int(r['cell_y']))] = sel.fdfc_cell(int(r['n_primary']), int(r['n_fdfc']))
    batches = json.loads((p.OUTPUT['fdfc']/'plan.json').read_text())['batches']
    done = {b['tile']['tile_id'] for b in batches}
    return dict(summary_sha256=sha(res/'download_summary.json'), grids=grids, tiles={k: v for k, v in tiles.items() if k in done})


def new_decision(new, ra, dec):
    """Per point: True/False from the global grid, None where no tile was downloaded."""
    out = np.full(len(ra), None, object)
    for i, (a, d) in enumerate(zip(ra, dec)):
        tid = f"T{'p' if math.floor(d) >= 0 else 'm'}{abs(math.floor(d)):02d}_{int(a//p.TILE_RA):03d}"
        t = new['tiles'].get(tid)
        if t is None:
            continue
        out[i] = new['grids'].get(tid, {}).get((math.floor(a*p.ra_scale(t)), math.floor(d*60)), False)
    return out


def old_decision(grid, lens, ra, dec):
    ra0, dec0 = float(lens['ra_deg']), float(lens['dec_deg'])
    cx = np.floor((ra-ra0)*math.cos(math.radians(dec0))*60).astype(int); cy = np.floor((dec-dec0)*60).astype(int)
    return np.array([grid.get((i, j), False) for i, j in zip(cx, cy)])


def lattice(ra, dec, radius_deg):
    n = int(math.ceil(radius_deg/STEP))
    ax = np.arange(-n, n+1)*STEP
    x, y = np.meshgrid(ax, ax)
    keep = x**2+y**2 <= radius_deg**2
    return ra+x[keep]/math.cos(math.radians(dec)), dec+y[keep]


def compare(old, new):
    cov = np.array([v is not None for v in new])
    o, n = old[cov], new[cov].astype(bool)
    return dict(points=int(len(old)), covered=int(cov.sum()), agree=int((o == n).sum()), old_only=int((o & ~n).sum()),
                new_only=int((~o & n).sum()), old_fraction=float(old.mean()) if len(old) else None,
                new_fraction_covered=float(n.mean()) if len(n) else None, old_fraction_covered=float(o.mean()) if len(o) else None)


def run(output):
    if output.exists():
        raise FileExistsError(output)
    new = load_new()
    old = sel.load_fdfc()
    wide = sel.load_wide()
    sel.merge_wide_fdfc(old['grids'], wide)
    lenses = {r['matched_lens_id']: r for r in sel.centres() if r['role'] == 'lens'}
    cone = {g: sel.WIDE_ARCMIN if g in wide['lenses'] else sel.RADIUS_ARCMIN for g in lenses}
    areas, discs = {}, []
    for g, L in sorted(lenses.items()):
        a, d = lattice(float(L['ra_deg']), float(L['dec_deg']), (cone[g]-1)/60)
        areas[g] = compare(old_decision(old['grids'][g], L, a, d), new_decision(new, a, d))
        a, d = lattice(float(L['ra_deg']), float(L['dec_deg']), float(L['radius_arcsec'])/3600)
        discs.append(dict(kind='lens', id=g, lens_id=g, **compare(old_decision(old['grids'][g], L, a, d), new_decision(new, a, d))))
    with SELECTED.open() as stream:
        for r in csv.DictReader(stream, delimiter='\t'):
            g = r['lens_id']
            a, d = lattice(float(r['ra_deg']), float(r['dec_deg']), float(r['radius_arcsec'])/3600)
            c = compare(old_decision(old['grids'][g], lenses[g], a, d), new_decision(new, a, d))
            if abs(c['old_fraction']-float(r['fdfc_fraction'])) > 1e-9:
                raise ValueError('old-grid fraction does not reproduce the selector for '+r['center_id'])
            discs.append(dict(kind='random', id=r['center_id'], lens_id=g, **c))
    tot = {k: sum(v[k] for v in areas.values()) for k in ('covered', 'agree', 'old_only', 'new_only')}
    full = [x for x in discs if x['covered'] == x['points']]
    summary = dict(
        schema='astrafek-s16a-expansion-fdfc-acceptance-v1', status='pending_user_acceptance',
        new_grid_summary_sha256=new['summary_sha256'], old_grid_summary_sha256=old['summary_sha256'],
        wide_extension_summary_sha256=wide['summary_sha256'], selected_sha256=sha(SELECTED),
        code_sha256=dict(audit=sha(__file__)), lattice_arcmin=STEP*60,
        cone_points=dict(per_lens=areas, total=tot, agreement=tot['agree']/tot['covered'] if tot['covered'] else None),
        discs=dict(n=len(discs), fully_covered=len(full), partly_covered=sum(0 < x['covered'] < x['points'] for x in discs),
                   uncovered=sum(x['covered'] == 0 for x in discs),
                   max_abs_fraction_diff_full=max((abs(x['new_fraction_covered']-x['old_fraction']) for x in full), default=None),
                   threshold_flips_full=[x['id'] for x in full if (x['new_fraction_covered'] >= sel.FDFC_MIN) != (x['old_fraction'] >= sel.FDFC_MIN)]),
        per_disc=discs)
    output.mkdir(parents=True)
    (output/'summary.json').write_text(json.dumps(summary, indent=1)+'\n')
    return summary


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', type=Path, default=Path('/home/kjhan/BACKUP/Astrafek/s16a_expansion_fdfc_acceptance_20261128_01'))
    s = run(ap.parse_args().output)
    print(json.dumps({k: v for k, v in s.items() if k != 'per_disc'} | dict(cone_points=s['cone_points']['total'] | dict(agreement=s['cone_points']['agreement'])), indent=1))
