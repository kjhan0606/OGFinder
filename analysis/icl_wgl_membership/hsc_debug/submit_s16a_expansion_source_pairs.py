#!/usr/bin/env python3
"""Receive only the approved S16A expansion source-pair rows (Q2), one plan part at a time, serially.

Same safeguards and pair checks as submit_s16a_random_source_rows: exact plan hash per part, pinned plan directory,
cumulative 128 MiB byte budget per plan, SQL hash re-check at use, no stored credentials (--use-env-auth or one hidden
prompt), server window totals before LIMIT, a centre at its limit is refused, every centre must return rows, and
sources must lie inside their degree-valued cone.
"""
from __future__ import annotations

import argparse
import fcntl
import json
from pathlib import Path
import platform
import sys
import urllib.error

from fetch_ancillary_catalogues import Cas, save, sha
from submit_s23b_s16a_shape_qa_pilot import MAX_BYTES
from submit_s16a_afterburner_photoz_rows import batch_text, code_hashes, credentials
from submit_s16a_random_source_rows import fetch_batch, validate_pairs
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
    require(payload_bytes <= state['confirmed_bytes_received'] <= state['budget_bytes_charged'] <= CAP, 'byte budget differs')
    return dict(schema=SCHEMA, part=part, status='complete_expansion_source_pairs_download', approved_scope_plan_sha256=APPROVED_SHA[part],
                n_csv_files=len(files), per_batch=per_batch, verified_csv_bytes=payload_bytes,
                confirmed_bytes_received=state['confirmed_bytes_received'], budget_bytes_charged=state['budget_bytes_charged'],
                maximum_total_received_bytes=CAP, output_sha256=files, code_sha256=state['code_sha256'], credentials_saved=False,
                source_objects_returned=True, science_measurement=False, calibration_applied=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--plan', action='store_true', help='Verify the local plan only; no network')
    mode.add_argument('--submit', action='store_true')
    parser.add_argument('--part', choices=q.PARTS, required=True)
    parser.add_argument('--approved-plan-sha256')
    parser.add_argument('--user', default='kjhan0606')
    parser.add_argument('--use-env-auth', action='store_true', help='Use HSC_USER/HSC_PASSWORD already set in this shell')
    args = parser.parse_args()
    part = args.part
    directory = q.OUTPUT[part].resolve(); plan = load_plan(part, directory)
    print(json.dumps(dict(part=part, plan_sha256=APPROVED_SHA[part], centres=len(q.part_centres(part)), batches=len(plan['batches']),
                          maximum_csv_bytes=CAP, mode='local_plan_check' if args.plan else 'approved_transfer')), flush=True)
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
            require(state['code_sha256'] == code, 'receiver dependencies changed; review before resume')
            require(set(state['jobs']) <= {Path(b['name']).stem for b in plan['batches']}, 'checkpoint has unplanned jobs')
        else:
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
                fetch_batch(client, batch, batch_text(directory, batch), results, state, checkpoint)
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
