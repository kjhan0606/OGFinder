import csv
import io
import math
from pathlib import Path
import re
import subprocess
import sys

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import prepare_s16a_expansion_footprint as p
import submit_s16a_expansion_footprint as s

TILE = dict(tile_id='Tp02_075', ra_lo=150.0, ra_hi=152.0, dec_lo=2.0, dec_hi=3.0)


def random_payload(points=((151.0, 2.5),), density=0.0005, n_matched=None):
    stream = io.StringIO(); w = csv.writer(stream); w.writerow(p.OUTPUT_COLUMNS['random'])
    for i, (ra, dec) in enumerate(points):
        row = {k: '' for k in p.OUTPUT_COLUMNS['random']}
        row.update(tile_id=TILE['tile_id'], object_id=str(1000+i), ra=repr(ra), dec=repr(dec), iadjust_density=str(density),
                   n_matched=str(len(points) if n_matched is None else n_matched))
        w.writerow([row[k] for k in p.OUTPUT_COLUMNS['random']])
    return stream.getvalue().encode()


def fdfc_payload(cells):
    stream = io.StringIO(); w = csv.writer(stream); w.writerow(p.OUTPUT_COLUMNS['fdfc'])
    total = sum(c[2] for c in cells)
    for x, y, n, f, null in cells:
        w.writerow([TILE['tile_id'], x, y, n, f, null, len(cells), total])
    return stream.getvalue().encode()


def cell(ra, dec):
    return math.floor(ra*p.ra_scale(TILE)), math.floor(dec*60)


def test_queries_are_tile_boxes():
    f = p.fdfc_query(TILE)
    assert 'f.ra >= 150.0 AND f.ra < 152.0' in f and 'f.dec >= 2.0 AND f.dec < 3.0' in f and 'coneSearch(f.coord, 151.0000000000, 2.5000000000,' in f
    assert f.rstrip().endswith(f'LIMIT {p.FDFC_LIMIT};') and not re.search(r'object_id|JOIN|shape', f)
    r = p.random_query(TILE)
    assert 'r.dec >= 2.0 AND r.dec < 3.0' in r and 'r.ra >= 150.0 AND r.ra < 152.0' in r and f'r.iadjust_density < {p.ADJUST_MAX}' in r
    assert r.rstrip().endswith(f'LIMIT {p.RANDOM_LIMIT};')


def test_circumscribed_cone_covers_box():
    ra, dec, rad = p.circumscribed(TILE)
    corners = p.unit([150.0, 152.0, 150.0, 152.0], [2.0, 2.0, 3.0, 3.0]) @ p.unit(ra, dec)
    assert math.degrees(math.acos(corners.min()))*3600 < rad


def test_valid_batches(tmp_path):
    a = tmp_path/'r.csv'; a.write_bytes(random_payload(((150.0, 2.0), (151.999, 2.999))))
    assert s.validate_random(a, dict(tile=TILE, row_limit=5))['rows'] == 2
    b = tmp_path/'f.csv'; b.write_bytes(fdfc_payload([(*cell(150.0, 2.0), 30, 29, 0), (*cell(151.99, 2.99), 5, 0, 1)]))
    assert s.validate_fdfc(b, dict(tile=TILE, row_limit=5)) == dict(rows=2, n_primary=35, n_fdfc=29, n_fdfc_null=1)


def test_empty_tile_is_accepted(tmp_path):
    a = tmp_path/'r.csv'; a.write_bytes(random_payload(()))
    assert s.validate_random(a, dict(tile=TILE, row_limit=5))['rows'] == 0


@pytest.mark.parametrize('kind', ['ra_edge', 'dec_low', 'density', 'cut', 'limit'])
def test_random_refusals(tmp_path, kind):
    args = dict(ra_edge=dict(points=((152.0, 2.5),)), dec_low=dict(points=((151.0, 1.999),)), density=dict(density=0.001),
                cut=dict(n_matched=5), limit=dict(points=tuple((150.1+0.1*i, 2.5) for i in range(5))))[kind]
    f = tmp_path/'r.csv'; f.write_bytes(random_payload(**args))
    with pytest.raises(ValueError):
        s.validate_random(f, dict(tile=TILE, row_limit=5))


@pytest.mark.parametrize('c', [lambda: (*cell(151.0, 3.0), 3, 1, 0), lambda: (cell(150.0, 2.5)[0]-1, cell(150.0, 2.5)[1], 3, 1, 0),
                               lambda: (*cell(151.0, 2.5), 3, 4, 0)])
def test_fdfc_refusals(tmp_path, c):
    f = tmp_path/'f.csv'; f.write_bytes(fdfc_payload([c()]))
    with pytest.raises(ValueError):
        s.validate_fdfc(f, dict(tile=TILE, row_limit=5))


def test_tiles_disjoint_and_cover_lenses():
    t = p.tiles()
    keys = {(x['ra_lo'], x['dec_lo']) for x in t}
    assert len(keys) == len(t)
    for l in p.lenses():
        ra, dec = float(l['ra_deg']), float(l['dec_deg'])
        assert any(s.in_box(x, ra, dec) for x in t)


@pytest.mark.parametrize('kind', ['fdfc', 'random'])
def test_plan_verifies_and_submit_refuses(kind):
    if not (p.OUTPUT[kind]/'plan.json').is_file():
        pytest.skip('pinned plan is local data')
    checked = p.validate(kind)
    assert s.APPROVED_SHA[kind] in (None, checked['plan_sha256']) and checked['estimate']['full_coverage_bytes'] < p.CAP
    had = (p.OUTPUT[kind]/'results').exists()
    r = subprocess.run([sys.executable, '-B', str(HERE/'submit_s16a_expansion_footprint.py'), '--submit', '--kind', kind],
                       stdin=subprocess.DEVNULL, capture_output=True, text=True, cwd=HERE)
    assert r.returncode == 1
    assert ('not the exact approved' if s.APPROVED_SHA[kind] is None else 'explicit user approval') in r.stderr
    assert (p.OUTPUT[kind]/'results').exists() == had
