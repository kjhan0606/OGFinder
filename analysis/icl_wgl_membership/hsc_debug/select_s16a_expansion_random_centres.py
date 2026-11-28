"""Pooled random discs and spatial jackknife regions for the 135 S16A expansion lenses; local files only.

Rules approved by the user on 2026-11-28 ("승인" after the feasibility report):
- candidate centres: Q1 thinned random points with patch/tract inner and primary;
- disc radius: 3 proper Mpc at the median z of the 135 lenses (FlatLambdaCDM 70, 0.3);
- no overlap with any of the 146 lens discs (135 new + 11 pilot, each 3 Mpc at its own z);
- no CAMIRA cluster (S16A wide, S20A wide_sm, S23B wide_sm) within 2 proper Mpc of the disc edge at the cluster z;
- in sha256(object_id) order, keep a centre if its disc overlaps no kept disc and its FDFC fraction on the accepted
  global grid is >= 0.95;
- jackknife: k-means (scipy kmeans2, K 15, seed 1, '++') on the 135 lens unit vectors; randoms go to the nearest centre.
"""
import argparse
import csv
import glob
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import scipy
from astropy.cosmology import FlatLambdaCDM
from scipy.cluster.vq import kmeans2
from scipy.spatial import cKDTree

import audit_s16a_expansion_fdfc_grid as au
import prepare_s16a_expansion_footprint as p
import select_s16a_random_centres as sel
from audit_s16a_random_point_areas import inner_ok, truthy, unit
from audit_s23b_icl_random_control_candidates import read_camira

ACCEPTANCE = Path('/home/kjhan/BACKUP/Astrafek/s16a_expansion_fdfc_acceptance_20261128_01/user_acceptance.json')
CAMIRA = {**sel.CAMIRA, Path('/gpfs/kjhan/Astrafek/data/catalogue_s16a_camira_2026-11-28_01/camira_hsc_s16a_wide.tbl'):
          'cc570373'}
H0, OM0 = 70.0, 0.3
CLEAR_MPC = 2.0
DISC_MPC = 3.0
FDFC_MIN = 0.95
K, SEED = 15, 1


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def sep(a, b):
    return np.degrees(np.arccos(np.clip(a @ b.T, -1, 1)))


def chord(deg):
    return 2*math.sin(math.radians(deg)/2)


def load_randoms():
    res = p.OUTPUT['random']/'results'
    s = json.loads((res/'download_summary.json').read_text())
    rows = []
    for name, digest in sorted(s['output_sha256'].items()):
        if sha(res/name) != digest:
            raise ValueError('random CSV changed '+name)
        with (res/name).open() as stream:
            reader = csv.reader(stream)
            head = [h.lstrip('# ').strip() for h in next(reader)]
            rows += [dict(zip(head, r)) for r in reader]
    return sha(res/'download_summary.json'), rows


def run(output):
    if output.exists():
        raise FileExistsError(output)
    acc = json.loads(ACCEPTANCE.read_text())
    new = au.load_new()
    if not (acc.get('accepted') and acc['grid_summary_sha256'] == new['summary_sha256']):
        raise SystemExit('expansion FDFC grid has no matching user acceptance')
    for path, digest in CAMIRA.items():
        if not sha(path).startswith(digest):
            raise ValueError('CAMIRA catalogue changed '+str(path))
    cosmo = FlatLambdaCDM(H0=H0, Om0=OM0)
    L = p.lenses()
    lz = np.array([float(l['z_cl']) for l in L])
    z_ref = float(np.median(lz))
    R = math.degrees(DISC_MPC/cosmo.angular_diameter_distance(z_ref).value)
    pilot = [r for r in sel.centres() if r['role'] == 'lens']
    lens_ra = np.array([float(l['ra_deg']) for l in L]+[float(r['ra_deg']) for r in pilot])
    lens_dec = np.array([float(l['dec_deg']) for l in L]+[float(r['dec_deg']) for r in pilot])
    lens_r = np.array([math.degrees(DISC_MPC/cosmo.angular_diameter_distance(float(l['z_cl'])).value) for l in L]
                      + [float(r['radius_arcsec'])/3600 for r in pilot])
    lu = unit(lens_ra, lens_dec)
    cam = [c for path in CAMIRA for c in read_camira(path)]
    cu = unit(np.array([c['ra_deg'] for c in cam]), np.array([c['dec_deg'] for c in cam]))
    da = cosmo.angular_diameter_distance(np.array([c['z'] for c in cam])).value
    ctree = cKDTree(cu)
    random_sha, rows = load_randoms()
    counts = dict(points=len(rows))
    rows = [r for r in rows if inner_ok(r) and truthy(r['idetect_is_primary'])]
    counts['inner_primary'] = len(rows)
    ru = unit(np.array([float(r['ra']) for r in rows]), np.array([float(r['dec']) for r in rows]))
    ok = (sep(ru, lu) > R+lens_r).all(1)
    counts['no_lens_overlap'] = int(ok.sum())
    reach = chord(R+math.degrees(CLEAR_MPC/da.min()))
    cand = []
    for i in np.flatnonzero(ok):
        near = ctree.query_ball_point(ru[i], reach)
        clear = math.inf
        if near:
            clear = float(np.min(np.radians(np.maximum(sep(ru[i:i+1], cu[near])[0]-R, 0))*da[near]))
            if clear <= CLEAR_MPC:
                continue
        cand.append((hashlib.sha256(rows[i]['object_id'].encode()).hexdigest(), i, clear))
    counts['camira_clear'] = len(cand)
    cand.sort()
    chosen = []
    for tie, i, clear in cand:
        if chosen and (sep(ru[i:i+1], ru[[c['index'] for c in chosen]])[0] <= 2*R).any():
            continue
        a, d = au.lattice(float(rows[i]['ra']), float(rows[i]['dec']), R)
        frac = float(np.mean([bool(x) for x in au.new_decision(new, a, d)]))
        if frac >= FDFC_MIN:
            chosen.append(dict(index=i, tie=tie, clear=clear, fdfc=frac))
    counts['selected'] = len(chosen)
    centres, labels = kmeans2(lu[:len(L)], K, seed=SEED, minit='++')
    centres = centres/np.linalg.norm(centres, axis=1, keepdims=True)
    rlab = np.argmax(ru[[c['index'] for c in chosen]] @ centres.T, 1)
    nl, nr = np.bincount(labels, minlength=K), np.bincount(rlab, minlength=K)
    if (nl == 0).any() or (nr < 3).any():
        raise ValueError(f'jackknife regions too small: lenses {nl.tolist()} randoms {nr.tolist()}')
    output.mkdir(parents=True)
    with (output/'selected_centres.tsv').open('w', newline='') as stream:
        w = csv.writer(stream, delimiter='\t')
        w.writerow(['center_id', 'random_object_id', 'ra_deg', 'dec_deg', 'z_ref', 'radius_arcsec', 'fdfc_fraction',
                    'camira_clearance_mpc', 'region', 'order'])
        for k, (c, g) in enumerate(zip(chosen, rlab)):
            r = rows[c['index']]
            w.writerow([f"RX-{c['tie'][:20]}", r['object_id'], r['ra'], r['dec'], repr(z_ref), repr(R*3600), repr(c['fdfc']),
                        repr(c['clear']), int(g), k])
    with (output/'lens_regions.tsv').open('w', newline='') as stream:
        w = csv.writer(stream, delimiter='\t')
        w.writerow(['lens_id', 'ra_deg', 'dec_deg', 'z_cl', 'radius_arcsec', 'region'])
        for l, rr, g in zip(L, lens_r, labels):
            w.writerow([l['lens_id'], l['ra_deg'], l['dec_deg'], l['z_cl'], repr(float(rr)*3600), int(g)])
    summary = dict(
        schema='astrafek-s16a-expansion-random-selection-v1', status='selected_user_approved_rules',
        rules_approval='user, 2026-11-28 ("승인" after the feasibility report)',
        counts=counts, z_ref=z_ref, radius_arcsec=R*3600, n_selected=len(chosen),
        regions=dict(k=K, seed=SEED, lenses=nl.tolist(), randoms=nr.tolist(), centres=centres.tolist()),
        constants=dict(h0=H0, om0=OM0, clear_mpc=CLEAR_MPC, disc_mpc=DISC_MPC, fdfc_min=FDFC_MIN, lattice_arcmin=au.STEP*60),
        input_sha256=dict(fdfc_grid=new['summary_sha256'], random_points=random_sha, acceptance=sha(ACCEPTANCE),
                          **{str(k): sha(k) for k in CAMIRA}),
        code_sha256={n: sha(Path(__file__).with_name(n)) for n in (Path(__file__).name, 'audit_s16a_expansion_fdfc_grid.py',
                                                                  'prepare_s16a_expansion_footprint.py', 'select_s16a_random_centres.py')},
        versions=dict(numpy=np.__version__, scipy=scipy.__version__),
        output_sha256={n: sha(output/n) for n in ('selected_centres.tsv', 'lens_regions.tsv')})
    (output/'summary.json').write_text(json.dumps(summary, indent=1)+'\n')
    return summary


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', type=Path, default=Path('/home/kjhan/BACKUP/Astrafek/s16a_expansion_random_selection_20261128_02'))
    s = run(ap.parse_args().output)
    print(json.dumps({k: v for k, v in s.items() if k not in ('regions', 'input_sha256', 'code_sha256')}
                     | dict(regions={k: s['regions'][k] for k in ('lenses', 'randoms')}), indent=1))
