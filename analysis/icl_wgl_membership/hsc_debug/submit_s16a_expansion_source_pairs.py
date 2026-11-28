#!/usr/bin/env python3
"""Receive only the approved S16A expansion source-pair rows (Q2), one plan part at a time, serially.

Same safeguards and pair checks as submit_s16a_random_source_rows: exact plan hash per part, pinned plan directory,
cumulative 128 MiB byte budget per plan, SQL hash re-check at use, no stored credentials (--use-env-auth or one hidden
prompt), server window totals before LIMIT, a centre at its limit is refused, and sources must lie inside their
degree-valued cone. Every lens centre must return rows; a random centre may return none (user decision 2026-11-29:
RX-019b886f… has FDFC 0.995 but no S16A shape sources, so the WL catalogue can have holes the FDFC grid does not
show) and is listed in the receipt as empty.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
import fcntl
import json
import math
from pathlib import Path
import platform
import re
import sys
import urllib.error

from fetch_ancillary_catalogues import Cas, catalogue_reader, save, sha
from submit_s23b_s16a_shape_qa_pilot import FLOAT_COLUMNS, MAX_BYTES, numeric
from submit_s16a_afterburner_photoz_rows import batch_text, code_hashes, credentials
from audit_s23b_s16a_wl_random_support import angular_separation_arcmin
from cas_transfer_checks import require_line_end
import submit_s16a_random_source_rows as sr
import prepare_s16a_expansion_source_pairs as q
from prepare_s23b_s16a_quality_supplement import CAP, require

APPROVED_SHA = {  # user approved 2026-11-28 ("승인")
    'lens_1': '8bdc5694fc3a52fe98d9c80a1111984539341deae0edd7087bacc474d3bd3c96',
    'lens_2': 'fdd2020dee0e42fd348a3a8c1fda736640767b4e888a9ed964893e26c6db1add',
    'random_1': '10dae754a3dd5911b26614a55395cac63137bd4b215f5b8a09c9483603520531',
    'random_2': '965e6bf4dfaf6bcf76e7c0014853d243cb1756df858236630e2ef2b513d136de',
    'random_3': 'f0ac5d3f30b77f58836620e546c5c77e77b34184edefb747a4e2ca599664f713',
    'random_4': 'edcb3f6a0971ca137bebe660e41402ddd4100cb1dd616effa2d3372a1d2721e4',
    'random_5': 'fb871a44c8effaf8fed0a5c0df4ba4f3ed75a420a8f570a7bcaab0459107f017'}
SCHEMA = 'astrafek-s16a-expansion-source-pairs-receipt-v1'


def validate_pairs(file, batch):
    centres = {c['center_id']: c for c in batch['centres']}
    seen, matched, totals = {c: set() for c in centres}, {c: set() for c in centres}, set()
    nonfinite, excess = Counter(), -math.inf
    with Path(file).open(newline='', encoding='utf-8-sig') as stream:
        reader = catalogue_reader(stream)
        require(reader.fieldnames == q.PAIR_COLUMNS, 'CAS columns differ from the approved pair fields')
        for row in reader:
            require(None not in row and all(v is not None for v in row.values()), 'malformed CAS CSV row')
            cid = row['center_id']
            require(cid in centres, 'row belongs to another centre')
            sr.counts(row, matched, totals)
            require(re.fullmatch(r'[1-9][0-9]*', row['object_id'].strip()) is not None, 'invalid source object_id')
            ident = int(row['object_id'])
            require(ident not in seen[cid], 'duplicate (centre, object) pair')
            seen[cid].add(ident)
            values = {k: numeric(row[k]) for k in FLOAT_COLUMNS}
            ra, dec = values['source_ra'], values['source_dec']
            require(math.isfinite(ra) and 0 <= ra < 360 and math.isfinite(dec) and -90 <= dec <= 90, 'invalid raw sky coordinate')
            c = centres[cid]
            e = angular_separation_arcmin(c['ra_deg'], c['dec_deg'], ra, dec)*60-c['radius_arcsec']
            require(e <= sr.PAIR_EXCESS_ARCSEC, 'source outside the degree-valued query cone; no conversion attempted')
            excess = max(excess, e)
            nonfinite.update(k for k, v in values.items() if not math.isfinite(v))
    empty = sorted(c for c, v in seen.items() if not v)
    require(all(centres[c]['role'] == 'random' for c in empty), 'a lens centre returned no rows')
    require(all(len(v) < batch['row_limit_per_centre'] for v in seen.values()), 'per-centre row limit reached')
    require(all(matched[c] == {len(v)} for c, v in seen.items() if v), 'rows of a centre differ from its server match count')
    n = sum(len(v) for v in seen.values())
    require(totals == ({n} if n else set()), 'rows differ from the batch match count (a centre may be missing)')
    return dict(rows=n, rows_by_centre={k: len(v) for k, v in seen.items()}, empty_centres=empty,
                nonfinite_by_column=dict(nonfinite), maximum_cone_excess_arcsec=excess)


sr.VALIDATORS['pairs'] = validate_pairs  # sr.fetch_batch looks its validator up here


def adopt_partials(plan, results, state, checkpoint):
    """After a stop caused by the former empty-centre rule: re-check each recorded partial file unchanged with the
    current validator, promote it, and record the receiver code change. No network."""
    names = {Path(b['name']).stem: b for b in plan['batches']}
    old = state['code_sha256']; state['code_sha256'] = code_hashes()
    state.setdefault('code_migrations', []).append(dict(date='2026-11-29', reason='random centres may be empty (user decision)',
                                                         previous_code_sha256=old))
    for name, item in state['jobs'].items():
        if item['status'] != 'downloaded_invalid':
            continue
        partial = results/item['partial_file']
        require(sha(partial) == item['sha256'], 'partial file changed since it was refused')
        require_line_end(partial)
        meta = validate_pairs(partial, names[name])
        target = results/(name+'.csv')
        require(not target.exists(), 'target CSV already exists')
        partial.replace(target)
        item.update(status='complete', bytes=target.stat().st_size, adopted_after_rule_change=True, **meta)
        item.pop('partial_file')
        print(f'{name}: adopted {meta["rows"]} rows, empty centres {meta["empty_centres"]}', flush=True)
    state['status'] = 'stopped_on_error'
    save(checkpoint, state)


def load_plan(part, directory):
    checked = q.validate(part, directory)
    require(APPROVED_SHA[part] is not None and checked['plan_sha256'] == APPROVED_SHA[part], 'not the exact approved expansion pair plan')
    require(MAX_BYTES == CAP == 134217728, 'shared cumulative download cap differs')
    return json.loads((directory/'plan.json').read_text())


def verify_complete(part, plan, directory, state):
    payload_bytes, files, per_batch = 0, {}, {}
    results = directory/'results'
    require(set(state['jobs']) == {Path(b['name']).stem for b in plan['batches']}, 'job set differs')
    for batch in plan['batches']:
        name = Path(batch['name']).stem; item = state['jobs'][name]
        file = results/(name+'.csv')
        require(item['status'] == 'complete' and sha(file) == item['sha256'] and file.stat().st_size == item['bytes'], 'completed CSV differs')
        valid = validate_pairs(file, batch)
        require(valid['rows'] == item['rows'], 'batch count differs')
        payload_bytes += item['bytes']; files[file.name] = item['sha256']
        per_batch[name] = dict(rows=valid['rows'], rows_by_centre=valid['rows_by_centre'], nonfinite_by_column=valid['nonfinite_by_column'],
                               maximum_cone_excess_arcsec=valid['maximum_cone_excess_arcsec'])
    require(sum(len(v['rows_by_centre']) for v in per_batch.values()) == len(q.part_centres(part)), 'centre set differs')
    empty = sorted(c for v in per_batch.values() for c, n in v['rows_by_centre'].items() if n == 0)
    require(payload_bytes <= state['confirmed_bytes_received'] <= state['budget_bytes_charged'] <= CAP, 'byte budget differs')
    return dict(schema=SCHEMA, part=part, status='complete_expansion_source_pairs_download', approved_scope_plan_sha256=APPROVED_SHA[part],
                n_csv_files=len(files), per_batch=per_batch, empty_centres=empty, verified_csv_bytes=payload_bytes,
                confirmed_bytes_received=state['confirmed_bytes_received'], budget_bytes_charged=state['budget_bytes_charged'],
                maximum_total_received_bytes=CAP, output_sha256=files, code_sha256=state['code_sha256'], credentials_saved=False,
                source_objects_returned=True, science_measurement=False, calibration_applied=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--plan', action='store_true', help='Verify the local plan only; no network')
    mode.add_argument('--submit', action='store_true')
    mode.add_argument('--adopt-partials', action='store_true',
                      help='Once, after the 2026-11-29 rule change: re-check refused partial files and record the code change; no network')
    parser.add_argument('--part', choices=q.PARTS, required=True)
    parser.add_argument('--approved-plan-sha256')
    parser.add_argument('--user', default='kjhan0606')
    parser.add_argument('--use-env-auth', action='store_true', help='Use HSC_USER/HSC_PASSWORD already set in this shell')
    args = parser.parse_args()
    part = args.part
    directory = q.OUTPUT[part].resolve(); plan = load_plan(part, directory)
    print(json.dumps(dict(part=part, plan_sha256=APPROVED_SHA[part], centres=len(q.part_centres(part)), batches=len(plan['batches']),
                          maximum_csv_bytes=CAP, mode='local_plan_check' if args.plan else 'adopt_partials' if args.adopt_partials else 'approved_transfer')), flush=True)
    if args.plan:
        return 0
    require(args.approved_plan_sha256 == APPROVED_SHA[part], 'submission requires explicit user approval of the exact plan hash')
    require(platform.node().lower().startswith('lageunha'), 'run the established CPU workflow on LagEunha')
    results = directory/'results'; checkpoint = results/'status.json'
    if results.exists():
        require(checkpoint.is_file(), 'existing results have no checkpoint')
    else:
        results.mkdir(exist_ok=False)
    with (results/'run.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        code = code_hashes()
        if checkpoint.exists():
            state = json.loads(checkpoint.read_text())
            require(state['schema'] == SCHEMA and state['plan_sha256'] == APPROVED_SHA[part], 'checkpoint scope differs')
            require(0 <= state['confirmed_bytes_received'] <= state['budget_bytes_charged'] <= CAP, 'checkpoint budget differs')
            require(set(state['jobs']) <= {Path(b['name']).stem for b in plan['batches']}, 'checkpoint has unplanned jobs')
            if args.adopt_partials:
                require(state['status'] == 'stopped_on_error' and any(v['status'] == 'downloaded_invalid' for v in state['jobs'].values()),
                        'nothing to adopt')
                adopt_partials(plan, results, state, checkpoint)
                return 0
            require(state['code_sha256'] == code, 'receiver dependencies changed; review before resume')
        else:
            require(not args.adopt_partials, 'nothing to adopt')
            state = dict(schema=SCHEMA, status='pending', part=part, plan_sha256=APPROVED_SHA[part], code_sha256=code,
                         jobs={}, query_submitted=False, confirmed_bytes_received=0, budget_bytes_charged=0,
                         credentials_saved=False, source_rows_downloaded=False, science_measurement=False)
            save(checkpoint, state)
        if state['status'] == 'complete':
            verify_complete(part, plan, directory, state)
            require(sha(results/'download_summary.json') == state['summary_sha256'], 'receipt summary differs')
            print('Already complete; verified locally without credentials or network.')
            return 0
        user, password = credentials(args)
        client = Cas(user, password); password = None
        state.update(status='running', last_error_type=None); save(checkpoint, state)
        try:
            for batch in plan['batches']:
                state['current_query'] = Path(batch['name']).stem; save(checkpoint, state)
                sr.fetch_batch(client, batch, batch_text(directory, batch), results, state, checkpoint)
            summary = verify_complete(part, plan, directory, state)
            file = results/'download_summary.json'
            if file.exists():
                require(json.loads(file.read_text()) == summary, 'existing receipt summary differs')
            else:
                save(file, summary)
            state.update(status='complete', current_query=None, summary_sha256=sha(file))
            save(checkpoint, state)
        except BaseException as error:
            state.update(status='interrupted' if isinstance(error, KeyboardInterrupt) else 'stopped_on_error',
                         last_error_type=type(error).__name__)
            save(checkpoint, state)
            raise
        finally:
            client.credential.clear()
    print(f'Complete {part}: {len(plan["batches"])} CSVs; science_measurement=false.')
    return 0


if __name__ == '__main__':
    try:
        sys.exit(main())
    except urllib.error.HTTPError as error:
        print(f'HSC CAS HTTP {error.code}; no credentials or response body printed.', file=sys.stderr)
        sys.exit(1)
    except KeyboardInterrupt:
        print('Stopped; checkpoint and partial files preserved.', file=sys.stderr)
        sys.exit(130)
    except Exception as error:
        print('S16A expansion source pairs: '+(str(error) if isinstance(error, ValueError) else type(error).__name__), file=sys.stderr)
        sys.exit(1)
