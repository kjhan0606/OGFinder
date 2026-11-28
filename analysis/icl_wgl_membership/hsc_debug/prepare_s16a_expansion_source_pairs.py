#!/usr/bin/env python3
"""Plan the S16A source-pair queries (Q2) for the 135 expansion lenses and the 265 pooled random discs; local only.

User decision 2026-11-28 ("승인", option A): the selection 2026-11-28_02 stays as is; each lens is queried to 3 proper
Mpc at its own z and every random disc to the largest lens radius (3 Mpc at the lowest lens z), so that every lens
has random coverage out to 3 Mpc. The pair query is the executed pilot query (plan _02, corrected shape-weight
identifier) wrapped as in plan s16a_random_source_rows 2026-11-26_01. No inner random points (the fit starts at
0.4 Mpc). Seven plans under the 128 MiB per-plan budget: lenses in two halves, randoms in five parts of 53.
Object-ID supplements (Y1 quality, photo-z, flags) are a later plan. Never submits SQL.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

import prepare_s16a_expansion_footprint as fp
import prepare_s16a_random_source_rows as rs
from prepare_s16a_random_candidate_rows import check_gate, label
from prepare_s23b_s16a_quality_supplement import CAP, canonical_sha, require, sha, write_json

DATA = Path('/gpfs/kjhan/Astrafek/data/sample_800_2026-10-13')
SCHEMA = 'astrafek-s16a-expansion-source-pairs-plan-v1'
SELECTION = Path('/home/kjhan/BACKUP/Astrafek/s16a_expansion_random_selection_20261128_02')
SELECTION_SHA = '803ad7c8dc50ba9d3826d2e4c23696f628b345cd5760ca2ba061940f58eee1fe'
N_LENSES, N_RANDOMS = 135, 265
PARTS = ('lens_1', 'lens_2', 'random_1', 'random_2', 'random_3', 'random_4', 'random_5')
RANDOMS_PER_PART = 53
CENTRES_PER_BATCH = dict(lens=8, random=5)
PAIR_LIMIT_PER_CENTRE = rs.PAIR_LIMIT_PER_CENTRE
PAIR_COLUMNS = rs.PAIR_COLUMNS
BYTES_PER_PAIR = rs.BYTES_PER_PAIR
RANDOM_DENSITY_MAX = 27.6  # pilot 76 random discs: maximum pair rows per FDFC arcmin^2 was 27.59 (median 20.45)
OUTPUT = {k: DATA/f's16a_expansion_pairs_{k}_plan_2026-11-28_01' for k in PARTS}


def selection():
    require(sha(SELECTION/'summary.json') == SELECTION_SHA, 'selection summary differs')
    s = json.loads((SELECTION/'summary.json').read_text())
    for n in ('selected_centres.tsv', 'lens_regions.tsv'):
        require(sha(SELECTION/n) == s['output_sha256'][n], 'selection file differs '+n)
    read = lambda n: list(csv.DictReader((SELECTION/n).open(newline=''), delimiter='\t'))
    lenses, randoms = read('lens_regions.tsv'), read('selected_centres.tsv')
    require(len(lenses) == N_LENSES == len({r['lens_id'] for r in lenses}) and len(randoms) == N_RANDOMS == s['n_selected'], 'selection scope differs')
    counts = {l['lens_id']: int(l['n_s16a_sources']) for l in fp.lenses()}
    radius = max(float(l['radius_arcsec']) for l in lenses)
    L = [dict(center_id='LC-'+l['lens_id'], role='lens', lens_id=l['lens_id'], ra_deg=float(l['ra_deg']), dec_deg=float(l['dec_deg']),
              radius_arcsec=float(l['radius_arcsec']), region=int(l['region']), expected_rows=counts[l['lens_id']])
         for l in sorted(lenses, key=lambda r: r['lens_id'])]
    R = [dict(center_id=r['center_id'], role='random', ra_deg=float(r['ra_deg']), dec_deg=float(r['dec_deg']), radius_arcsec=radius,
              region=int(r['region']), expected_rows=round(math.pi*(radius/60)**2*RANDOM_DENSITY_MAX))
         for r in sorted(randoms, key=lambda r: int(r['order']))]
    return L, R


def part_centres(part):
    L, R = selection()
    if part.startswith('lens'):
        h = (len(L)+1)//2
        return L[:h] if part == 'lens_1' else L[h:]
    k = int(part.split('_')[1])-1
    return R[k*RANDOMS_PER_PART:(k+1)*RANDOMS_PER_PART]


def groups(part):
    cs = part_centres(part)
    n = CENTRES_PER_BATCH[cs[0]['role']]
    out = []
    for i in range(0, len(cs), n):
        members = cs[i:i+n]
        for c in members:
            label(c['center_id'])
            require(c['expected_rows'] < PAIR_LIMIT_PER_CENTRE, 'expected rows reach the per-centre limit '+c['center_id'])
        out.append((f's16a_expansion_pairs_{part}_{i//n:03d}.sql', members, rs.pair_query(members)))
    return out


def constants(part):
    return dict(part=part, pair_limit_per_centre=PAIR_LIMIT_PER_CENTRE, centres_per_batch=CENTRES_PER_BATCH, randoms_per_part=RANDOMS_PER_PART,
                bytes_per_pair=BYTES_PER_PAIR, random_density_max=RANDOM_DENSITY_MAX, pilot_weight_identifier=rs.NEW_WEIGHT)


def inputs():
    return {str(p): sha(p) for p in (SELECTION/'summary.json', SELECTION/'selected_centres.tsv', SELECTION/'lens_regions.tsv', fp.COUNTS,
                                     rs.PILOT_PLAN/'PLAN_SHA256', *rs.pilot_schema_files())}


def code_files():
    here = Path(__file__).resolve()
    return [here, *(here.with_name(n) for n in ('prepare_s16a_random_source_rows.py', 'prepare_s16a_expansion_footprint.py',
                                                 'prepare_s16a_random_candidate_rows.py', 'prepare_s23b_s16a_shape_qa_pilot.py',
                                                 'prepare_s23b_s16a_shape_qa_schema_fix.py', 'prepare_s23b_s16a_quality_supplement.py'))]


def batches(part, output):
    return [dict(name=n, kind='pairs', part=part, centres=members, row_limit_per_centre=PAIR_LIMIT_PER_CENTRE,
                 expected_rows=sum(c['expected_rows'] for c in members), sql_bytes=(output/n).stat().st_size, sha256=sha(output/n))
            for n, members, _ in groups(part)]


def estimate(bs):
    rows = sum(b['expected_rows'] for b in bs)
    return dict(pairs=rows, csv_bytes=rows*BYTES_PER_PAIR)


def validate(part, output=None):
    """Local exact-plan audit; regenerates every SQL. No network."""
    output = Path(output or OUTPUT[part])
    plan = json.loads((output/'plan.json').read_text())
    check_gate(plan)
    require((output/'PLAN_SHA256').read_text().split()[0] == plan['query_plan_sha256'], 'sidecar differs')
    require(plan['schema'] == SCHEMA and plan['constants'] == constants(part) and plan['maximum_total_received_bytes'] == CAP
            and plan['pair_output_columns'] == PAIR_COLUMNS and plan['input_sha256'] == inputs(), 'plan scope differs')
    for n, _, sql in groups(part):
        require((output/n).read_text() == sql, 'SQL scope differs '+n)
    bs = batches(part, output)
    require(plan['batches'] == bs and sum(len(b['centres']) for b in bs) == len(part_centres(part)), 'batch ledger differs')
    require(estimate(bs)['csv_bytes'] < CAP, 'estimated bytes exceed the per-plan cap')
    return dict(status='local_plan_verified_not_submitted', part=part, plan_sha256=plan['query_plan_sha256'], centres=len(part_centres(part)),
                batches=len(bs), total_sql_bytes=sum(b['sql_bytes'] for b in bs), estimate=estimate(bs),
                maximum_csv_bytes=CAP, remote_query_submitted=False, science_measurement=False)


def build(part, output=None):
    output = Path(output or OUTPUT[part]).resolve()
    require(not output.exists(), 'refusing to overwrite plan')
    items = groups(part)
    output.mkdir(parents=True)
    for n, _, sql in items:
        (output/n).write_text(sql)
    bs = batches(part, output)
    role = 'lens' if part.startswith('lens') else 'random'
    plan = dict(
        schema=SCHEMA, status='prepared_not_submitted', execution_requires_explicit_user_approval=True,
        query_submitted=False, new_catalog_rows_received=False, science_measurement=False, calibration_applied=False,
        cas_release_version='pdr1', source_tables=['s16a_wide.meas2', 's16a_wide.weaklensing_hsm_regauss', 's16a_wide.meas'],
        purpose=f'Source pairs for part {part} of the S16A expansion: '
                + ('lenses to 3 proper Mpc at their own z.' if role == 'lens' else
                   'pooled random discs to 3 proper Mpc at the lowest lens z (the largest lens radius).'),
        selection_approval='user, 2026-11-28 ("승인": 265 pooled randoms, K 15; then option A, random query to the largest lens radius)',
        constants=constants(part), batches=bs, pair_output_columns=PAIR_COLUMNS,
        pair_column_expressions={**rs.pp.COLUMN_EXPRESSIONS, 'weight': rs.NEW_WEIGHT},
        pair_schema_evidence='pilot plan _02 schema_column_check.json and schema JSONs (hashes in input_sha256)',
        maximum_total_received_bytes=CAP,
        estimated=dict(**estimate(bs), method='lenses: the 2026-11-11 S16A shape counts (equal to the pilot pair rows for all 11 '
                       'pilot lenses); randoms: full FDFC at the pilot maximum density 27.6 per arcmin^2 (upper bound); 190 B per row',
                       hard_stop='the 128 MiB per-plan byte budget'),
        query_form='pilot SELECT DISTINCT cone query, unchanged, inside a per-centre count(*) OVER () before ORDER BY object_id LIMIT, '
                   'UNION ALL per batch with a batch count(*) OVER () (as plan s16a_random_source_rows 2026-11-26_01).',
        intake_checks=['Every centre returns rows; per-centre rows equal n_matched and stay below the limit; batch rows equal n_batch.',
                       'Unique (center_id, object_id), source inside the centre cone, finite shape and weight columns.'],
        analysis_plan=['Object IDs feed one later ID-limited plan (Y1 quality, Ephor_AB photo-z, flags) under its own approval.',
                       'Random discs overlap each other (81 pairs) and lens discs (26) beyond 8.79 arcmin; sources are kept per centre.'],
        before_submission=['User approval of this exact plan hash.',
                           'The first batch is the SQL compatibility check; stop on any error, no automatic scope change.'],
        input_sha256=inputs(), code_sha256={str(f): sha(f) for f in code_files()},
        output_sha256={b['name']: b['sha256'] for b in bs},
    )
    plan['query_plan_sha256'] = canonical_sha(plan)
    write_json(output/'plan.json', plan)
    (output/'PLAN_SHA256').write_text(plan['query_plan_sha256']+'  plan.json\n')
    return validate(part, output)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--part', choices=PARTS+('all',), default='all')
    parser.add_argument('--verify', action='store_true', help='Verify existing local plans; no network')
    args = parser.parse_args()
    for part in PARTS if args.part == 'all' else (args.part,):
        print(json.dumps(validate(part) if args.verify else build(part)))
