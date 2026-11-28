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


import csv
import io
import math

C = [dict(center_id='LC-S23B_1', role='lens', ra_deg=150.0, dec_deg=2.0, radius_arcsec=550.0),
     dict(center_id='RX-aaaa', role='random', ra_deg=151.0, dec_deg=2.0, radius_arcsec=670.0),
     dict(center_id='RX-bbbb', role='random', ra_deg=152.0, dec_deg=2.0, radius_arcsec=670.0)]


def payload(rows, n_matched=None):
    stream = io.StringIO(); w = csv.writer(stream); w.writerow(q.PAIR_COLUMNS)
    per = {}
    for cid, _, _ in rows:
        per[cid] = per.get(cid, 0)+1
    for cid, off, obj in rows:
        c = next(x for x in C if x['center_id'] == cid)
        ra = c['ra_deg']+off/3600/math.cos(math.radians(c['dec_deg']))
        w.writerow([cid, obj, repr(ra), repr(c['dec_deg']), 0.1, -0.1, 0.3, 0.4, 2.0, -0.1, 0.0, 0.0,
                    per[cid] if n_matched is None else n_matched, len(rows)])
    return stream.getvalue().encode()


def check(tmp_path, rows, **kw):
    f = tmp_path/'p.csv'; f.write_bytes(payload(rows, **kw))
    return s.validate_pairs(f, dict(centres=C, row_limit_per_centre=5))


def test_empty_random_is_listed(tmp_path):
    v = check(tmp_path, [('LC-S23B_1', 10.0, 11), ('RX-aaaa', 600.0, 11)])
    assert v['empty_centres'] == ['RX-bbbb'] and v['rows_by_centre'] == {'LC-S23B_1': 1, 'RX-aaaa': 1, 'RX-bbbb': 0}


@pytest.mark.parametrize('kind', ['empty_lens', 'outside', 'n_matched', 'limit'])
def test_refusals(tmp_path, kind):
    rows, kw = [('LC-S23B_1', 10.0, 11), ('RX-aaaa', 600.0, 11)], {}
    if kind == 'empty_lens':
        rows = rows[1:]
    elif kind == 'outside':
        rows[0] = ('LC-S23B_1', 551.0, 11)
    elif kind == 'n_matched':
        kw = dict(n_matched=3)
    else:
        rows += [('RX-aaaa', 1.0, 20+i) for i in range(5)]
    with pytest.raises(ValueError):
        check(tmp_path, rows, **kw)


def test_pilot_fetch_uses_this_validator():
    assert q and s.sr.VALIDATORS['pairs'] is s.validate_pairs
