"""F11.3: evaluate the production I-CUBE sampler on a frozen catalogue.

Compare explicit spatial smoothing radii and an optional nominal radial/node screen.
The resulting annualized intensities are NOT validated real collision rates.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from kessler_sim import orbits
from kessler_sim.cascade import (DAY, YEAR, CubeConfig, sample_pairs, sphere_pairs,
                                sphere_intensity, controlled_geometry_exclusion)
from kessler_sim.full_catalogue import DEFAULT_FULL_CATALOGUE, load_full_catalogue

ROOT = Path(__file__).resolve().parents[1]
RADII = (5., 10., 20.)
MARGINS = (None, 0., 1., 5.)
AVOID = (0., .9)
STEPS = (3600., 21600., DAY)


def run(dataset, samples=720, days=30., seed=912, unknown_propulsion='assumed'):
    if samples < 2 or not np.isfinite(days) or days <= 0:
        raise ValueError('invalid sampling')
    dataset = Path(dataset)
    tb, epoch, _ = load_full_catalogue(dataset, unknown_propulsion=unknown_propulsion)
    rows = tb.alive_rows(0.)
    rows = rows[orbits.perigee_radius(tb.elements_at(0.,rows)) > orbits.R_MEAN+150.]
    ids, radii, parents = tb.ids[rows], tb.radius_m[rows], tb.parent_event[rows]
    rng = np.random.default_rng(seed)
    times = (np.arange(samples)+rng.random(samples))*days*DAY/samples
    store = {(r,m,a):[] for r in RADII for m in MARGINS for a in AVOID}
    check_count = 0
    for k,t in enumerate(times):
        el = tb.elements_at(float(t),rows)
        r,v = orbits.elements_to_state(el,0.)
        rp,ra = orbits.perigee_radius(el),orbits.apogee_radius(el)
        ranges = np.column_stack((rp,ra))
        active = tb.controlled(float(t),rows)
        for rad in RADII:
            i,j = sphere_pairs(ids,r,rad)
            cc = active[i]&active[j]
            mixed = active[i]^active[j]
            lam = sphere_intensity(np.linalg.norm(v[i]-v[j],axis=1),radii[i],radii[j],DAY,rad)
            for margin in MARGINS:
                excluded = (np.zeros(len(i),bool) if margin is None else
                            controlled_geometry_exclusion(i,j,active,r,v,rp,ra,radii,margin))
                for avoid in AVOID:
                    x=lam[~excluded]*np.where(cc[~excluded],1.-avoid,1.)
                    classes = [cc[~excluded], mixed[~excluded], ~(cc|mixed)[~excluded]]
                    row=dict(annualized=float(x.sum()*YEAR/DAY),candidate_pairs=len(x),
                        geometry_excluded=int(excluded.sum()),
                        classes=[float(x[c].sum()*YEAR/DAY) for c in classes],
                        saturated=[int(np.count_nonzero(x*dt/DAY>=1.)) for dt in STEPS],
                        poisson=[float((-np.expm1(-x*dt/DAY)).sum()*YEAR/dt) for dt in STEPS])
                    store[rad,margin,avoid].append(row)
                    # Cross-check the vectorized audit against the actual production draw,
                    # and check grid-width/offset independence on the first geometry.
                    if k == 0:
                        reference = None
                        for width in (5.,10.,20.):
                            cfg=CubeConfig(cube_km=width, encounter_radius_km=rad,
                                controlled_geometry_margin_km=margin,active_pair_avoidance=avoid,
                                probability='poisson',exclude_siblings=False)
                            sample=sample_pairs(ids,r,v,radii,parents,cfg,np.random.default_rng(42),
                                intact_active=active,radial_ranges_km=ranges)
                            assert sample.candidate_count == len(x)
                            assert sample.geometry_excluded_count == int(excluded.sum())
                            np.testing.assert_allclose(sample.expected_intensity, x.sum(),rtol=1e-12,atol=1e-14)
                            if reference is not None:
                                assert sample.expected_intensity == reference.expected_intensity
                                np.testing.assert_array_equal(sample.pairs,reference.pairs)
                            reference = sample
                            check_count += 1
    variants=[]
    for (rad,margin,avoid),rs in store.items():
        values=np.array([z['annualized'] for z in rs]); cc,cp,pp=np.mean([z['classes'] for z in rs],axis=0)
        variants.append(dict(encounter_radius_km=rad,controlled_geometry_margin_km=margin,
            active_pair_avoidance=avoid,annualized_intensity_mean=float(values.mean()),
            annualized_intensity_se=float(values.std(ddof=1)/np.sqrt(samples)),
            candidate_pairs=sum(z['candidate_pairs'] for z in rs),
            geometry_excluded=sum(z['geometry_excluded'] for z in rs),
            controlled_controlled=float(cc),controlled_passive=float(cp),passive_passive=float(pp),
            saturated={str(int(dt)):int(x) for dt,x in zip(STEPS,np.sum([z['saturated'] for z in rs],axis=0))},
            annualized_poisson={str(int(dt)):float(x) for dt,x in zip(STEPS,np.mean([z['poisson'] for z in rs],axis=0))},
            per_sample_annualized=values.tolist()))
    return dict(scope=__doc__,catalogue_sha256=hashlib.sha256(dataset.read_bytes()).hexdigest(),
        source_sha256={f:hashlib.sha256((ROOT/f).read_bytes()).hexdigest() for f in ('src/kessler_sim/cascade.py','src/kessler_sim/orbits.py','src/kessler_sim/state.py','src/kessler_sim/full_catalogue.py')},
        numpy_version=np.__version__,epoch_jd=epoch,objects=len(rows),controlled=int(tb.controlled(0.,rows).sum()),
        days=days,samples=samples,seed=seed,unknown_propulsion=unknown_propulsion,
        production_grid_crosschecks=check_count,
        assumptions=['Frozen catalogue without drag, failures, births or breakup evolution.',
                     'No measured relative covariance or manoeuvre history; kernel radius and avoidance are sensitivity parameters.',
                     'Geometry screen uses current nominal mean ellipses and an assumed bound on relative 3D position deviations.',
                     'No independent phase randomization or actual conjunction forecast.'],variants=variants)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--dataset',type=Path,default=DEFAULT_FULL_CATALOGUE)
    p.add_argument('--samples',type=int,default=720)
    p.add_argument('--days',type=float,default=30.)
    p.add_argument('--seed',type=int,default=912)
    p.add_argument('--unknown-propulsion',choices=['assumed','passive'],default='assumed')
    p.add_argument('--output',type=Path,default=ROOT/'results/f11_3_icube.json')
    a=p.parse_args(); result=run(a.dataset,a.samples,a.days,a.seed,a.unknown_propulsion)
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    for v in result['variants']:
        print(v['encounter_radius_km'],v['controlled_geometry_margin_km'],v['active_pair_avoidance'],round(v['annualized_intensity_mean'],3))
    print(a.output)

if __name__=='__main__': main()
