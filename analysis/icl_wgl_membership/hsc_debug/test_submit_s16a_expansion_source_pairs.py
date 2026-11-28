from pathlib import Path
import subprocess
import sys

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import prepare_s16a_expansion_source_pairs as q
import submit_s16a_expansion_source_pairs as s

needs_selection = pytest.mark.skipif(not (q.SELECTION/'summary.json').is_file(), reason='selection is local data')


@needs_selection
def test_parts_cover_every_centre_once():
    L, R = q.selection()
    ids = [c['center_id'] for part in q.PARTS for c in q.part_centres(part)]
    assert len(ids) == len(set(ids)) == q.N_LENSES+q.N_RANDOMS
    assert set(ids) == {c['center_id'] for c in L+R}


@needs_selection
def test_radii_give_randoms_the_largest_lens_radius():
    L, R = q.selection()
    rmax = max(c['radius_arcsec'] for c in L)
    assert all(c['radius_arcsec'] == rmax for c in R) and min(c['radius_arcsec'] for c in L) < rmax
    assert all(c['expected_rows'] < q.PAIR_LIMIT_PER_CENTRE for c in L+R)


@needs_selection
def test_sql_cone_matches_centre():
    for part in ('lens_1', 'random_5'):
        for _, members, sql in q.groups(part):
            assert sql.count('SELECT DISTINCT') == len(members) and q.rs.NEW_WEIGHT in sql
            for c in members:
                assert f"'{c['center_id']}' AS center_id" in sql


@pytest.mark.parametrize('part', q.PARTS)
def test_plan_verifies_and_submit_refuses(part):
    if not (q.OUTPUT[part]/'plan.json').is_file():
        pytest.skip('pinned plan is local data')
    checked = q.validate(part)
    assert s.APPROVED_SHA[part] in (None, checked['plan_sha256']) and checked['estimate']['csv_bytes'] < q.CAP
    had = (q.OUTPUT[part]/'results').exists()
    r = subprocess.run([sys.executable, '-B', str(HERE/'submit_s16a_expansion_source_pairs.py'), '--submit', '--part', part],
                       stdin=subprocess.DEVNULL, capture_output=True, text=True, cwd=HERE)
    assert r.returncode == 1
    assert ('not the exact approved' if s.APPROVED_SHA[part] is None else 'explicit user approval') in r.stderr
    assert (q.OUTPUT[part]/'results').exists() == had
