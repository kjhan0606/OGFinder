#!/usr/bin/env python3
"""Receive only an approved part of the S16A expansion ID supplements (Q3: quality and Ephor_AB interval), serially.

Same safeguards as submit_s16a_random_id_supplement (whose fetch_batch is reused): exact plan hash per part, pinned
plan directory, cumulative 128 MiB byte budget per plan, SQL hash re-check at use, no stored credentials
(--use-env-auth or one hidden prompt), transport framing and final line break. Every batch must return exactly one
row per requested ID (the executed quality and photo-z interval validators).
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
import submit_s16a_photoz_interval_rows as spz
import submit_s16a_random_id_supplement as sid
import submit_s23b_s16a_quality_supplement as sq
from prepare_s16a_expansion_id_supplement import PARTS, output, validate
from prepare_s23b_s16a_quality_supplement import CAP, require

APPROVED_SHA = {  # user approved 2026-11-29 ("승인")
    1: '755a6ae5fd40e5e6fd3d52575629b7cc0bf0b894878d8928afee7a31cc8949be',
    2: '693f56ed592c58b2f0f6d895701dbfaa9eef280ebb0a69d25814235083ca28ae',
    3: '039c9c1faabf105a62d41de5e667860b334b3fe1f5272e90b94e2219ce501ecc',
    4: '55b0f32d570c071d34063ad9030da74f464381b864dd6d2bf14651a50320c225',
    5: 'fcbc9a697def3b24ad398b1d04eba1564f4e0d71a4f59f44c908d6c0105bcf91',
    6: 'da3a1b6e464d673326a8c205cf622f0f4104268dc8eb57ac96d5c60285caa1c9',
    7: 'cf4596ad33b703ba168a1ad689cab28f1c860c061322fa4988fba8de6abf19de',
    8: 'fe07e158ac35aa04fd1641cfb75d2cf7ece52f253f524b73b96aef34115495dc',
    9: 'f93d51cdaa53e7fddf3b4c8c6415cbba9adaee35538fdcd5e8aecfc773f283a9',
    10: '635aea32434258dff06351e4408acbc87c99f51e0b02e616b68d36bfa997a982',
    11: 'c04d40de054ca1cedb581732e26a2b482c44a9d176d9fd03a914f3aceb023fe8',
}
SCHEMA = 'astrafek-s16a-expansion-id-supplement-receipt-v1'
VALIDATORS = dict(quality=sq.validate_csv, pz=spz.validate_csv)
sid.VALIDATORS['pz'] = spz.validate_csv  # sid.fetch_batch looks its validator up by kind
fetch_batch, ids_of = sid.fetch_batch, sid.ids_of


def load_plan(directory, part):
    checked = validate(directory, part)
    require(APPROVED_SHA.get(part) is not None and checked['plan_sha256'] == APPROVED_SHA[part], 'not the exact approved expansion ID plan')
    require(MAX_BYTES == CAP == 134217728, 'shared cumulative download cap differs')
    return json.loads((directory/'plan.json').read_text())


def verify_complete(plan, directory, state):
    payload_bytes, files, per_batch = 0, {}, {}
    results = directory/'results'
    require(set(state['jobs']) == {Path(b['name']).stem for b in plan['batches']}, 'job set differs')
    for batch in plan['batches']:
        name = Path(batch['name']).stem; item = state['jobs'][name]
        file = results/(name+'.csv')
        require(item['status'] == 'complete' and sha(file) == item['sha256'] and file.stat().st_size == item['bytes'], 'completed CSV differs')
        valid = VALIDATORS[batch['kind']](file, ids_of(directory, batch))
        require(valid['rows'] == item['rows'] == batch['n_ids'], 'batch count differs')
        payload_bytes += item['bytes']; files[file.name] = item['sha256']
        per_batch[name] = dict(kind=batch['kind'], rows=valid['rows'])
    for kind in VALIDATORS:
        require(sum(v['rows'] for v in per_batch.values() if v['kind'] == kind) == plan['n_ids'], 'ID coverage differs: '+kind)
    require(payload_bytes <= state['confirmed_bytes_received'] <= state['budget_bytes_charged'] <= CAP, 'byte budget differs')
    return dict(schema=SCHEMA, status='complete_expansion_id_supplement_download', part=plan['part'],
                approved_scope_plan_sha256=APPROVED_SHA[plan['part']], n_ids=plan['n_ids'],
                n_csv_files=len(files), per_batch=per_batch, verified_csv_bytes=payload_bytes,
                confirmed_bytes_received=state['confirmed_bytes_received'], budget_bytes_charged=state['budget_bytes_charged'],
                maximum_total_received_bytes=CAP, output_sha256=files, code_sha256=state['code_sha256'], credentials_saved=False,
                source_objects_returned=True, science_measurement=False, calibration_applied=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--plan', action='store_true', help='Verify the local plan only; no network')
    mode.add_argument('--submit', action='store_true')
    parser.add_argument('--part', type=int, required=True, choices=range(1, PARTS+1))
    parser.add_argument('--approved-plan-sha256')
    parser.add_argument('--user', default='kjhan0606')
    parser.add_argument('--use-env-auth', action='store_true', help='Use HSC_USER/HSC_PASSWORD already set in this shell')
    args = parser.parse_args()
    part = args.part; directory = output(part).resolve(); plan = load_plan(directory, part)
    print(json.dumps(dict(part=part, plan_sha256=APPROVED_SHA[part], ids=plan['n_ids'], batches=len(plan['batches']), maximum_csv_bytes=CAP,
                          mode='local_plan_check' if args.plan else 'approved_transfer')), flush=True)
    if args.plan:
        return 0
    require(APPROVED_SHA[part] is not None and args.approved_plan_sha256 == APPROVED_SHA[part],
            'submission requires explicit user approval of the exact plan hash')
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
            require(state['schema'] == SCHEMA and state['plan_sha256'] == APPROVED_SHA[part] and state['part'] == part, 'checkpoint scope differs')
            require(0 <= state['confirmed_bytes_received'] <= state['budget_bytes_charged'] <= CAP, 'checkpoint budget differs')
            require(state['code_sha256'] == code, 'receiver dependencies changed; review before resume')
            require(set(state['jobs']) <= {Path(b['name']).stem for b in plan['batches']}, 'checkpoint has unplanned jobs')
        else:
            state = dict(schema=SCHEMA, status='pending', part=part, plan_sha256=APPROVED_SHA[part], code_sha256=code,
                         jobs={}, query_submitted=False, confirmed_bytes_received=0, budget_bytes_charged=0,
                         credentials_saved=False, source_rows_downloaded=False, science_measurement=False)
            save(checkpoint, state)
        if state['status'] == 'complete':
            verify_complete(plan, directory, state)
            require(sha(results/'download_summary.json') == state['summary_sha256'], 'receipt summary differs')
            print('Already complete; verified locally without credentials or network.')
            return 0
        user, password = credentials(args)
        client = Cas(user, password); password = None
        state.update(status='running', last_error_type=None); save(checkpoint, state)
        try:
            for batch in plan['batches']:
                state['current_query'] = Path(batch['name']).stem; save(checkpoint, state)
                fetch_batch(client, batch, batch_text(directory, batch), ids_of(directory, batch), results, state, checkpoint)
            summary = verify_complete(plan, directory, state)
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
    print(f'Complete: {len(plan["batches"])} CSVs; science_measurement=false.')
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
        print('S16A expansion ID supplement: '+(str(error) if isinstance(error, ValueError) else type(error).__name__), file=sys.stderr)
        sys.exit(1)
