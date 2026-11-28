#!/usr/bin/env python3
"""Plan the footprint queries (Q1) for the S16A ICL-lensing sample expansion; local only, never submits SQL.

User decisions (2026-11-28, "승인"): new lenses = S23B ICL target/control pairs (s23b_icl_satellite_relation_2026-11-07_01)
with >= 1,000 S16A shape sources within 3 proper Mpc (count query 2026-11-11), not already among the 11 primary lenses
(135); one pooled set of about 300 random discs reused for every lens (Sigma_crit at each lens z), so footprint
products are needed over the fields, not per lens. Two plans, each under the 128 MiB per-plan cap:
- fdfc: aggregated primary-object counts with s16a_wide.forced.wl_fulldepth_fullcolor true/NULL per cell (same
  aggregate as plan 019c8228), on a fixed global grid: 1-arcmin rows in Dec, RA cells of 1/cos(band centre) arcmin
  within each 1-degree Dec band (cell widths vary < 1.5% inside a band at Dec <= 54);
- random: the thinned s16a_wide.random columns of plan cdd04062 (ADJUST_MAX lowered to 0.0008, about 25 points per
  3-Mpc disc, for disc FDFC/PSF/depth/mask statistics and candidate centres).
Both tile the sky in disjoint half-open boxes of 1 degree Dec x 2 degrees RA (global origin RA 0, integer Dec), kept
when any point of the box lies within 90 arcmin of a new lens. Tile boxes are disjoint, so no row is returned twice.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np

import prepare_s16a_fdfc_grid as pf
import prepare_s16a_random_candidate_rows as pr
from prepare_s23b_s16a_quality_supplement import CAP, canonical_sha, require, sha, write_json

DATA = pr.DATA
OUTPUT = dict(fdfc=DATA/'s16a_expansion_fdfc_tiles_plan_2026-11-28_01', random=DATA/'s16a_expansion_random_tiles_plan_2026-11-28_01')
SCHEMA = 'astrafek-s16a-expansion-footprint-plan-v1'
ICL = DATA/'s23b_icl_satellite_relation_2026-11-07_01'/'paired_icl_satellite_profiles.tsv'
COUNTS = DATA/'wl_s23b_s16a_shape_count_plan_2026-11-11_01'/'results'/'count_results.tsv'
CURRENT = tuple(f'S23B_{i}' for i in (10600, 3012, 3620, 6290, 8206, 8310, 8627, 9013, 9131, 9307, 9828))
MIN_SOURCES = 1000
N_NEW = 135
CONE_ARCMIN = 90.0
TILE_DEC, TILE_RA = 1.0, 2.0
SAMPLE_DEG = 0.05
ADJUST_MAX = 0.0008
FDFC_LIMIT = 8000     # at most 60 x 120 = 7,200 cells per tile at Dec 0
RANDOM_LIMIT = 3000   # 7,200 arcmin^2 x 100 x 0.0008 x 1.41 = 812 at full coverage
BYTES = dict(fdfc=41, random=432)  # per row, measured on plans 019c8228 and cdd04062


def lenses():
    with COUNTS.open() as stream:
        n = {r['lens_id']: int(r['n_shape_sources']) for r in csv.DictReader(stream, delimiter='\t')}
    with ICL.open() as stream:
        icl = {r['target_id']: r for r in csv.DictReader(stream, delimiter='\t')}
    out = [dict(lens_id=g, ra_deg=r['ra_deg'], dec_deg=r['dec_deg'], z_cl=r['z_cl'], richness=r['richness'], filter=r['filter'],
                n_s16a_sources=n[g]) for g, r in sorted(icl.items()) if n.get(g, 0) >= MIN_SOURCES and g not in CURRENT]
    require(len(out) == N_NEW, f'expected {N_NEW} new lenses, got {len(out)}')
    return out


def unit(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)], -1)


def tiles():
    L = lenses()
    lu = unit(np.array([float(l['ra_deg']) for l in L]), np.array([float(l['dec_deg']) for l in L]))
    cmin = math.cos(math.radians(CONE_ARCMIN/60))
    decs = np.array([float(l['dec_deg']) for l in L])
    out = []
    for d0 in range(math.floor(decs.min()-2), math.ceil(decs.max()+2)):
        require(abs(d0) < 80, 'tile too close to a pole')
        near = lu[np.abs(decs-(d0+0.5)) < 0.5+CONE_ARCMIN/60+0.01]
        if not len(near):
            continue
        for k in range(int(360/TILE_RA)):
            r0 = k*TILE_RA
            rr, dd = np.meshgrid(np.arange(r0, r0+TILE_RA+1e-9, SAMPLE_DEG), np.arange(d0, d0+TILE_DEC+1e-9, SAMPLE_DEG))
            if (unit(rr.ravel(), dd.ravel()) @ near.T).max() >= cmin:
                out.append(dict(tile_id=f"T{'p' if d0 >= 0 else 'm'}{abs(d0):02d}_{k:03d}", ra_lo=r0, ra_hi=r0+TILE_RA, dec_lo=float(d0), dec_hi=float(d0)+TILE_DEC))
    return out


def ra_scale(tile):
    return math.cos(math.radians((tile['dec_lo']+tile['dec_hi'])/2))*60


def box(tile, prefix):
    return (f"  {prefix}.ra >= {tile['ra_lo']:.1f} AND {prefix}.ra < {tile['ra_hi']:.1f}\n"
            f"  AND {prefix}.dec >= {tile['dec_lo']:.1f} AND {prefix}.dec < {tile['dec_hi']:.1f}\n")


def circumscribed(tile):
    ra, dec = (tile['ra_lo']+tile['ra_hi'])/2, (tile['dec_lo']+tile['dec_hi'])/2
    corners = unit(np.array([tile['ra_lo'], tile['ra_lo'], tile['ra_hi'], tile['ra_hi']]), np.array([tile['dec_lo'], tile['dec_hi']]*2))
    r = math.degrees(math.acos(min(1.0, float((corners @ unit(ra, dec)).min()))))
    return ra, dec, (r+0.01)*3600


def fdfc_query(tile):
    ra, dec, rad = circumscribed(tile)
    return (f"SELECT\n  {pr.label(tile['tile_id'])} AS tile_id,\n"
            f"  floor(f.ra*{ra_scale(tile):.17g})::integer AS cell_x,\n"
            f"  floor(f.dec*60)::integer AS cell_y,\n"
            f"  count(*) AS n_primary,\n"
            f"  sum(CASE WHEN f.wl_fulldepth_fullcolor THEN 1 ELSE 0 END) AS n_fdfc,\n"
            f"  sum(CASE WHEN f.wl_fulldepth_fullcolor IS NULL THEN 1 ELSE 0 END) AS n_fdfc_null,\n"
            f"  count(*) OVER () AS n_cells,\n"
            f"  sum(count(*)) OVER () AS n_objects\n"
            f"FROM s16a_wide.forced AS f\n"
            f"WHERE coneSearch(f.coord, {ra:.10f}, {dec:.10f}, {rad:.1f})\n  AND"+box(tile, 'f')[1:]+
            f"  AND f.detect_is_primary\n"
            f"GROUP BY 1, 2, 3\nORDER BY 2, 3\nLIMIT {FDFC_LIMIT};\n")


def random_query(tile):
    columns = ',\n  '.join([f"{pr.label(tile['tile_id'])} AS tile_id", *(f'{e} AS {a}' for a, e in pr.COLUMNS.items()), pr.MATCH_COUNT])
    return (f"SELECT\n  {columns}\nFROM s16a_wide.random AS r\nWHERE r.dec >= {tile['dec_lo']:.1f} AND r.dec < {tile['dec_hi']:.1f}\n"
            f"  AND r.ra >= {tile['ra_lo']:.1f} AND r.ra < {tile['ra_hi']:.1f}\n"
            f"  AND r.iadjust_density < {ADJUST_MAX}\nORDER BY r.object_id\nLIMIT {RANDOM_LIMIT};\n")


OUTPUT_COLUMNS = dict(fdfc=['tile_id', *pf.OUTPUT_COLUMNS[1:]], random=['tile_id', *pr.OUTPUT_COLUMNS[1:]])
QUERY = dict(fdfc=fdfc_query, random=random_query)
LIMIT = dict(fdfc=FDFC_LIMIT, random=RANDOM_LIMIT)


def ledger(kind):
    return [(f's16a_expansion_{kind}_{i:03d}.sql', t, QUERY[kind](t)) for i, t in enumerate(tiles())]


def constants(kind):
    return dict(min_sources=MIN_SOURCES, n_new_lenses=N_NEW, excluded_current=list(CURRENT), cone_arcmin=CONE_ARCMIN,
                tile_dec_deg=TILE_DEC, tile_ra_deg=TILE_RA, sample_deg=SAMPLE_DEG, row_limit=LIMIT[kind], bytes_per_row=BYTES[kind],
                **(dict(iadjust_density_max=ADJUST_MAX) if kind == 'random' else dict(cell_arcmin=1.0)))


def evidence(kind):
    return pf.check_schema(pf.schema_file()) if kind == 'fdfc' else pr.check_schema(pr.schema_file())


def inputs(kind):
    files = [ICL, COUNTS, pf.schema_file() if kind == 'fdfc' else pr.schema_file()]
    return {str(p): sha(p) for p in files}


def code_files():
    here = Path(__file__).resolve()
    return [here, *(here.with_name(n) for n in ('prepare_s16a_random_candidate_rows.py', 'prepare_s16a_fdfc_grid.py',
                                                 'prepare_s16a_bright_object_flag_rows.py', 'prepare_s23b_s16a_quality_supplement.py'))]


def batches(kind, output):
    return [dict(name=n, kind=kind, tile=t, row_limit=LIMIT[kind], sql_bytes=(output/n).stat().st_size, sha256=sha(output/n))
            for n, t, _ in ledger(kind)]


def estimate(kind):
    area = sum((t['ra_hi']-t['ra_lo'])*ra_scale(t)*60 for t in tiles())  # arcmin^2
    rows = area if kind == 'fdfc' else area*pr.DENSITY_PER_ARCMIN2*ADJUST_MAX*pr.DUPLICATION
    return dict(tile_area_deg2=round(area/3600, 1), full_coverage_rows=round(rows), full_coverage_bytes=int(rows*BYTES[kind]),
                note='upper bound: every tile fully inside the S16A footprint; cells/points outside it return nothing')


def validate(kind, output=None):
    output = Path(output or OUTPUT[kind]).resolve()
    plan = json.loads((output/'plan.json').read_text())
    pr.check_gate(plan)
    require((output/'PLAN_SHA256').read_text().split()[0] == plan['query_plan_sha256'], 'sidecar differs')
    require(plan['schema'] == SCHEMA and plan['kind'] == kind and plan['constants'] == constants(kind)
            and plan['maximum_total_received_bytes'] == CAP and plan['output_columns'] == OUTPUT_COLUMNS[kind]
            and plan['input_sha256'] == inputs(kind) and plan['schema_column_check'] == evidence(kind)
            and plan['lenses'] == lenses(), 'plan scope differs')
    for n, _, sql in ledger(kind):
        require((output/n).read_text() == sql, 'SQL scope differs '+n)
    require(plan['batches'] == batches(kind, output), 'batch ledger differs')
    require(plan['estimate']['full_coverage_bytes'] < CAP, 'upper estimate exceeds the per-plan cap')
    return dict(status='local_plan_verified_not_submitted', kind=kind, plan_sha256=plan['query_plan_sha256'], tiles=len(plan['batches']),
                lenses=len(plan['lenses']), estimate=plan['estimate'], total_sql_bytes=sum(b['sql_bytes'] for b in plan['batches']),
                maximum_csv_bytes=CAP, remote_query_submitted=False, science_measurement=False)


def build(kind, output=None):
    output = Path(output or OUTPUT[kind]).resolve()
    require(not output.exists(), 'refusing to overwrite plan')
    items = ledger(kind)
    output.mkdir(parents=True)
    for n, _, sql in items:
        (output/n).write_text(sql)
    with (output/'lenses.tsv').open('w', newline='') as stream:
        w = csv.DictWriter(stream, fieldnames=list(lenses()[0]), delimiter='\t', lineterminator='\n')
        w.writeheader(); w.writerows(lenses())
    plan = dict(
        schema=SCHEMA, kind=kind, status='prepared_not_submitted', execution_requires_explicit_user_approval=True,
        query_submitted=False, new_catalog_rows_received=False, science_measurement=False, calibration_applied=False,
        cas_release_version='pdr1', source_table='s16a_wide.forced' if kind == 'fdfc' else 's16a_wide.random',
        purpose=('FDFC cell grid' if kind == 'fdfc' else 'thinned S16A random points')+' over the fields of the 135 new expansion lenses '
                '(90-arcmin cones), for the pooled random-disc design and per-lens/disc FDFC fractions.',
        lenses=lenses(), constants=constants(kind), batches=batches(kind, output), output_columns=OUTPUT_COLUMNS[kind],
        schema_column_check=evidence(kind), maximum_total_received_bytes=CAP, estimate=estimate(kind),
        query_form=('coneSearch circumscribing the tile plus the half-open ra/dec box, primary objects, GROUP BY global cells; '
                    'window totals before LIMIT' if kind == 'fdfc' else
                    'half-open dec/ra box on the (dec, ra) index, iadjust_density thinning, ORDER BY object_id, count(*) OVER () before LIMIT'),
        analysis_plan=['FDFC grid accepted with the 2026-11-25 rule (empty discs < 0.1; source density per FDFC area consistent) on the '
                       '11 primary lenses and their 76 randoms where the new grid overlaps the old one (cell-level comparison).',
                       'Pooled random discs (about 300): FDFC >= 0.95, CAMIRA S20A u S23B clearance R_c = 2 Mpc, no overlap with any '
                       'lens disc or other random disc, disc radius 3 Mpc at the median lens z; selection and jackknife regions '
                       'fixed in a separate local step before the source-row plan (Q2).'],
        before_submission=['User approval of this exact plan hash.', 'First batch is the SQL compatibility check; stop on any error.'],
        input_sha256=inputs(kind), code_sha256={str(f): sha(f) for f in code_files()},
        output_sha256={**{b['name']: b['sha256'] for b in batches(kind, output)}, 'lenses.tsv': sha(output/'lenses.tsv')},
    )
    plan['query_plan_sha256'] = canonical_sha(plan)
    write_json(output/'plan.json', plan)
    (output/'PLAN_SHA256').write_text(plan['query_plan_sha256']+'  plan.json\n')
    return validate(kind, output)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--kind', choices=('fdfc', 'random'), required=True)
    parser.add_argument('--verify', action='store_true', help='Verify an existing local plan; no network')
    args = parser.parse_args()
    print(json.dumps(validate(args.kind) if args.verify else build(args.kind), indent=2))
