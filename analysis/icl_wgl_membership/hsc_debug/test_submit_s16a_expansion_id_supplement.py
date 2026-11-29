from pathlib import Path
import subprocess
import sys

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import prepare_s16a_expansion_id_supplement as p
import submit_s16a_expansion_id_supplement as s

needs_ledger = pytest.mark.skipif(not (p.LEDGER/'summary.json').is_file(), reason='ledger is local data')


@needs_ledger
def test_parts_partition_the_ledger():
    ids = p.all_ids()
    parts = [p.part_ids(k, ids) for k in range(1, p.PARTS+1)]
    assert sum(parts, []) == ids and all(parts)


def test_queries_are_the_executed_forms():
    ids = ['40137431453797344', '40137431453797345']
    assert p.KINDS['quality'][0](ids) == p.pq.query(ids) and p.KINDS['pz'][0](ids) == p.ppz.query(ids)
    assert 'photoz_err95_min' in p.ppz.query(ids) and set(s.VALIDATORS) == set(p.KINDS)
    assert s.sid.VALIDATORS['pz'] is s.spz.validate_csv


@pytest.mark.parametrize('part', range(1, p.PARTS+1))
def test_plan_verifies_and_submit_refuses(part):
    if not (p.output(part)/'plan.json').is_file():
        pytest.skip('pinned plan is local data')
    checked = p.validate(p.output(part), part)
    assert s.APPROVED_SHA[part] in (None, checked['plan_sha256']) and checked['estimate']['csv_bytes'] < p.CAP
    had = (p.output(part)/'results').exists()
    r = subprocess.run([sys.executable, '-B', str(HERE/'submit_s16a_expansion_id_supplement.py'), '--submit', '--part', str(part)],
                       stdin=subprocess.DEVNULL, capture_output=True, text=True, cwd=HERE)
    assert r.returncode == 1
    assert ('not the exact approved' if s.APPROVED_SHA[part] is None else 'explicit user approval') in r.stderr
    assert (p.output(part)/'results').exists() == had
