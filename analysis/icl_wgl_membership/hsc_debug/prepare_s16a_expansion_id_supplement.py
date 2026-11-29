#!/usr/bin/env python3
"""Plan the ID-limited S16A supplements (Q3) for the expansion source pairs; local only.

User decision 2026-11-29 ("진행 승인"). IDs: the unique source object_id of the seven verified Q2 pair receipts
that do not yet have both a quality row and an Ephor_AB interval row among the receipts already used by the
primary measurement (pilot and 2026-11-26 quality supplements, photo-z interval plan be6bd1a9). The ID ledger is
written once (--ledger) and pinned by hash. Two kinds, each an executed query form unchanged (FROM VALUES ... LEFT
JOIN), 5,000 IDs per batch:
- quality: the Y1 input contract (plan 44b9d4df; photoz_best, i_mag, a_i, band fluxes, Y1 cut inputs);
- pz: Ephor_AB interval columns (plan be6bd1a9; err95_min of the primary definition).
cmodel photo-z and forced/meas flags (used only in pilot diagnostics) are not requested. The sorted IDs are cut into
contiguous parts so every plan stays under the 128 MiB budget. Never submits SQL.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import prepare_s16a_expansion_source_pairs as q2
import prepare_s16a_photoz_interval_rows as ppz
import prepare_s23b_s16a_quality_supplement as pq
from prepare_s16a_random_candidate_rows import check_gate
from prepare_s23b_s16a_quality_supplement import CAP, CHUNK, canonical_sha, require, sha, write_json
from s16a_y1_source_contract import EXPRESSIONS

DATA = Path('/gpfs/kjhan/Astrafek/data/sample_800_2026-10-13')
SCHEMA = 'astrafek-s16a-expansion-id-supplement-plan-v1'
LEDGER = DATA/'s16a_expansion_id_ledger_2026-11-29_01'
PARTS = 11
KINDS = {'quality': (pq.query, list(EXPRESSIONS), 391), 'pz': (ppz.query, list(ppz.COLUMNS), 141)}  # bytes per row, receipts


def output(part):
    require(part in range(1, PARTS+1), 'invalid part')
    return DATA/f's16a_expansion_id_supplement_plan_2026-11-29_{part:02d}'


def pair_receipts():
    out = {}
    for part in q2.PARTS:
        res = q2.OUTPUT[part]/'results'
        st, s = json.loads((res/'status.json').read_text()), json.loads((res/'download_summary.json').read_text())
        require(st['status'] == 'complete' and sha(res/'download_summary.json') == st['summary_sha256'], 'pair receipt incomplete '+part)
        out[part] = (res, s)
    return out


def write_ledger():
    """Derive the ID ledger once from the pair receipts and the existing supplement receipts."""
    from audit_s16a_outer_excess_split import new_quality, pilot_quality
    from audit_s16a_pz_dilution import load_pz
    require(not LEDGER.exists(), 'refusing to overwrite the ID ledger')
    ids, lens, pairs = set(), set(), 0
    receipts = pair_receipts()
    for part, (res, s) in receipts.items():
        for name, digest in sorted(s['output_sha256'].items()):
            require(sha(res/name) == digest, 'pair CSV changed '+name)
            with (res/name).open() as stream:
                stream.readline()
                for line in stream:
                    o = int(line.split(',', 2)[1]); ids.add(o); pairs += 1
                    if part.startswith('lens'):
                        lens.add(o)
    have_q = {int(k) for k in pilot_quality()} | {int(k) for k in new_quality()}
    pz, pz_sha = load_pz()
    have = have_q & {int(k) for k in pz}
    need = sorted(ids-have)
    LEDGER.mkdir(parents=True)
    with (LEDGER/'ids.tsv').open('w', newline='') as stream:
        w = csv.writer(stream, delimiter='\t', lineterminator='\n')
        w.writerow(['object_id', 'in_lens_disc'])
        w.writerows([i, i in lens] for i in need)
    summary = dict(schema='astrafek-s16a-expansion-id-ledger-v1', n_pairs=pairs, n_unique=len(ids), n_lens_unique=len(lens),
                   n_have_quality_and_pz=len(ids & have), n_ids=len(need), n_lens_disc_ids=len(lens-have),
                   pair_receipts={p: sha(r/'download_summary.json') for p, (r, _) in receipts.items()}, photoz_interval_receipt=pz_sha,
                   ids_sha256=sha(LEDGER/'ids.tsv'), code_sha256=sha(Path(__file__)))
    write_json(LEDGER/'summary.json', summary)
    return summary


def all_ids():
    s = json.loads((LEDGER/'summary.json').read_text())
    require(sha(LEDGER/'ids.tsv') == s['ids_sha256'], 'ID ledger changed')
    ids = ppz.ledger_ids(LEDGER/'ids.tsv')
    require(len(ids) == s['n_ids'], 'ID ledger count differs')
    return ids


def part_ids(part, ids=None):
    ids = all_ids() if ids is None else ids
    size = -(-len(ids)//PARTS)
    return ids[(part-1)*size:part*size]


def ledger(part):
    chosen = part_ids(part)
    out = []
    for kind, (query, _, _) in KINDS.items():
        for i, start in enumerate(range(0, len(chosen), CHUNK)):
            group = chosen[start:start+CHUNK]
            out.append((f'{kind}_{i:03d}.sql', kind, group, query(group)))
    return chosen, out


def evidence():
    return dict(quality=pq.check_schemas(pq.SOURCES), pz=ppz.check_schema(ppz.schema_file()))


def inputs():
    return {str(p): sha(p) for p in (LEDGER/'summary.json', LEDGER/'ids.tsv', pq.SOURCES/'sources.json', ppz.schema_file())}


def code_files():
    here = Path(__file__).resolve()
    return [here, *(here.with_name(n) for n in ('prepare_s23b_s16a_quality_supplement.py', 'prepare_s16a_photoz_interval_rows.py',
                                                 's16a_y1_source_contract.py', 'prepare_s16a_expansion_source_pairs.py'))]


def batches(directory, items):
    return [dict(name=n, kind=k, n_ids=len(g), first_id=g[0], last_id=g[-1], sql_bytes=(directory/n).stat().st_size,
                 sha256=sha(directory/n)) for n, k, g, _ in items]


def estimate(n):
    return dict(rows_per_kind=n, csv_bytes=sum(n*b for _, _, b in KINDS.values()))


def validate(directory, part):
    plan = json.loads((directory/'plan.json').read_text())
    check_gate(plan)
    require((directory/'PLAN_SHA256').read_text().split()[0] == plan['query_plan_sha256'], 'sidecar differs')
    require(plan['schema'] == SCHEMA and plan['part'] == part and plan['parts'] == PARTS and plan['chunk'] == CHUNK
            and plan['maximum_total_received_bytes'] == CAP and plan['output_columns'] == {k: c for k, (_, c, _) in KINDS.items()}
            and plan['input_sha256'] == inputs() and plan['schema_column_check'] == evidence(), 'plan scope differs')
    chosen, items = ledger(part)
    for n, _, _, sql in items:
        require((directory/n).read_text() == sql, 'SQL scope differs '+n)
    require(plan['batches'] == batches(directory, items) and plan['n_ids'] == len(chosen)
            and plan['id_range'] == [chosen[0], chosen[-1]], 'batch ledger differs')
    require(estimate(len(chosen))['csv_bytes'] < CAP, 'estimated bytes exceed the per-plan cap')
    return dict(status='local_plan_verified_not_submitted', part=part, plan_sha256=plan['query_plan_sha256'], ids=len(chosen),
                batches=len(items), total_sql_bytes=sum(b['sql_bytes'] for b in plan['batches']), estimate=estimate(len(chosen)),
                maximum_csv_bytes=CAP, remote_query_submitted=False, science_measurement=False)


def build(part):
    directory = output(part)
    require(not directory.exists(), 'refusing to overwrite plan')
    chosen, items = ledger(part)
    directory.mkdir(parents=True)
    for n, _, _, sql in items:
        (directory/n).write_text(sql)
    plan = dict(
        schema=SCHEMA, status='prepared_not_submitted', execution_requires_explicit_user_approval=True,
        query_submitted=False, new_catalog_rows_received=False, science_measurement=False, calibration_applied=False,
        cas_release_version='pdr1', part=part, parts=PARTS, chunk=CHUNK,
        purpose=f'Part {part}/{PARTS} of the ID-limited quality and Ephor_AB interval supplements for the S16A expansion source '
                'pairs, in the executed query forms; the user approved making these plans on 2026-11-29.',
        n_ids=len(chosen), id_range=[chosen[0], chosen[-1]],
        id_rule=f'sorted IDs of ledger {LEDGER.name}, contiguous part {part} of {PARTS} (ceil division), {CHUNK} IDs per batch',
        output_columns={k: c for k, (_, c, _) in KINDS.items()}, schema_column_check=evidence(),
        maximum_total_received_bytes=CAP,
        estimated=dict(**estimate(len(chosen)), method='bytes per row of the receipts (quality 391, Ephor_AB interval 140.3)'),
        not_requested=['cmodel photo-z and forced/meas flags (pilot diagnostics only)', 'afterburner fluxes'],
        intake_checks=['Exactly one row per requested ID in every batch, joined IDs equal the requested ID (executed validators).'],
        before_submission=['User approval of these exact plan hashes.',
                           'The first batch is the SQL compatibility check; stop on any error, no automatic scope change.'],
        batches=batches(directory, items), input_sha256=inputs(), code_sha256={str(f): sha(f) for f in code_files()},
    )
    plan['query_plan_sha256'] = canonical_sha(plan)
    write_json(directory/'plan.json', plan)
    (directory/'PLAN_SHA256').write_text(plan['query_plan_sha256']+'  plan.json\n')
    return validate(directory, part)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    g = parser.add_mutually_exclusive_group(required=True)
    g.add_argument('--ledger', action='store_true', help='Write the ID ledger once')
    g.add_argument('--part', type=int)
    g.add_argument('--all', action='store_true')
    parser.add_argument('--verify', action='store_true', help='Verify existing local plans; no network')
    args = parser.parse_args()
    if args.ledger:
        print(json.dumps(write_ledger(), indent=1))
    else:
        for part in range(1, PARTS+1) if args.all else (args.part,):
            print(json.dumps(validate(output(part), part) if args.verify else build(part)))
