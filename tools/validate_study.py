"""Common-state check of CUBE and I-CUBE and 1-year fast/reference comparison."""
import argparse
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from kessler_sim import orbits
from kessler_sim.cascade import YEAR, DAY, sample_pairs, sphere_pairs
from kessler_sim.study import (CASES, SCENARIO, START, prepare, provenance, simulate,
                               study_options, study_paths)
from kessler_sim.study_report import NASA
from collision_physics.fragmentation import CATASTROPHIC_EMR_JG


def cube_pairs(r, offset, side):
    cells = np.floor((r+offset)/side)
    order = np.lexsort(cells.T)
    breaks = np.flatnonzero(np.any(np.diff(cells[order],axis=0),axis=1))+1
    bounds = np.r_[0,breaks,len(r)]
    pairs = []
    for g in np.flatnonzero(np.diff(bounds)>1):
        ids = order[bounds[g]:bounds[g+1]]
        a,b = np.triu_indices(len(ids),k=1)
        pairs.append(np.column_stack((ids[a],ids[b])))
    return np.vstack(pairs).T if pairs else (np.array([],int),)*2


def frozen(samples,seed,scenario=SCENARIO):
    """Use the same times, no drag, EOL, launches, failures or population evolution."""
    sim, cfg, _ = prepare(CASES['closed'],seed,scenario=scenario)
    tb = sim.table
    rows = tb.alive_rows(START)
    el = tb.elements_at(START,rows)
    ids, radii, masses = tb.ids[rows], tb.radius_m[rows], tb.mass_kg[rows]
    active = tb.controlled(START,rows)
    families = tb.constellation[rows]
    rng = np.random.default_rng(seed)
    ts = (np.arange(samples)+rng.random(samples))*YEAR/samples
    offsets = rng.uniform(0.,cfg.cube_km,(samples,3))
    values = {}
    regimes = ['cube','closed','radius_15']
    for k,t in enumerate(ts):
        r,v = orbits.elements_to_state(el,t)
        # One exact maximum-radius query, filtered down to smaller spheres.
        a,b = sphere_pairs(ids,r,20.)
        for name in regimes:
            case = CASES[name]
            if case.kernel=='cube':
                i,j=cube_pairs(r,offsets[k],cfg.cube_km)
                volume=cfg.cube_km**3
            else:
                within=np.linalg.norm(r[a]-r[b],axis=1)<=case.radius
                i,j=a[within],b[within]
                volume=4*np.pi*case.radius**3/3
            vrel = np.linalg.norm(v[i]-v[j],axis=1)
            raw = vrel*np.pi*((radii[i]+radii[j])/1000)**2*YEAR/volume
            classes = active[i].astype(int)+active[j].astype(int)
            avoided = raw*np.choose(classes,[1.,1.-case.avoid_one,1.-case.avoid_two])
            n = np.where(masses[i]>=masses[j],i,j)
            alt = np.linalg.norm(r[n],axis=1)-orbits.R_MEAN
            emr = 500*vrel**2*np.minimum(masses[i],masses[j])/masses[n]
            leo_cat = (alt>=0)&(alt<=2000)&(emr>=CATASTROPHIC_EMR_JG)
            def poisson(ticks):
                return (-np.expm1(-avoided[leo_cat]/ticks)*ticks).sum()
            managed = classes==2
            same = managed & (families[i]!='') & (families[i]==families[j])
            def no_avoid(ticks):
                return (-np.expm1(-raw/ticks)*ticks).sum()
            values.setdefault(name,[]).append([raw.sum(),avoided.sum(),avoided[leo_cat].sum(),
                *[avoided[leo_cat & (classes==j)].sum() for j in range(3)],
                poisson(6),poisson(12),poisson(YEAR/DAY),
                raw[managed].sum(),raw[same].sum(),no_avoid(6),no_avoid(12),no_avoid(YEAR/DAY)])
            if k%30==0:
                from dataclasses import replace
                conf=replace(cfg,encounter_radius_km=None if case.kernel=='cube' else case.radius)
                s=sample_pairs(ids,r,v,radii,np.full(len(ids),-1),conf,np.random.default_rng(k),
                               intact_active=active,grid_offset_km=offsets[k])
                if s.candidate_count!=len(i) or not np.isclose(s.expected_intensity*6,avoided.sum(),
                                                              rtol=1e-10,atol=1e-12):
                    raise RuntimeError("hazard computation differs from production")
    labels=['raw_all','after_avoidance_all','catastrophic_LEO','cat_passive_passive',
            'cat_mixed','cat_controlled_controlled','cat_6','cat_12','cat_daily',
            'raw_both_controlled','raw_controlled_same_family','raw_6','raw_12','raw_daily']
    return dict(n=len(ids),samples=samples,seed=seed,
                measure='Annualized on fixed initial orbits. cat_6/12/daily use Poisson weights. '
                        'SE describes scatter across stratified time samples, not calibration uncertainty.',
                kernels={name:{label:dict(mean=float(column.mean()),
                    se=float(column.std(ddof=1)/np.sqrt(samples))) for label,column in zip(labels,np.array(v).T)}
                    for name,v in values.items()})


def consistency(scenario=SCENARIO):
    reports, times = [], []
    for fast in [False,True]:
        t = perf_counter()
        sim,r = simulate(CASES['closed'],1,1,fast,scenario)
        times.append(perf_counter()-t)
        tb = sim.table
        rows = tb.alive_rows(r['end_s'])
        elements = tb.elements_at(r['end_s'],rows)
        reports.append((tb.ids[rows],elements,r,sim.reentries))
    (ids0,el0,r0,decays0),(ids1,el1,r1,decays1) = reports
    np.testing.assert_array_equal(ids0,ids1)
    if decays0.keys()!=decays1.keys() or [(e['id_a'],e['id_b']) for e in r0['events']]!=[
            (e['id_a'],e['id_b']) for e in r1['events']]:
        raise RuntimeError("one-year events differ")
    return dict(years=1, seed=1, scenario='closed', reference_seconds=times[0],fast_seconds=times[1],
                live_ids_identical=True, collisions=r0['secondary_collisions'], alive=len(ids0),
                reentries=len(decays0), max_decay_error_s=max(abs(decays1[k]-v) for k,v in decays0.items()),
                max_axis_error_km=float(np.abs(el0.a-el1.a).max()),
                exposure_delta=r1['expected_intensity']-r0['expected_intensity'])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--samples',type=int,default=720)
    study_options(parser)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    if args.samples<2:
        parser.error('at least two samples required')
    scenario, out = study_paths(args)
    args.output = args.output or out/'benchmark.json'
    check=consistency(scenario)
    print(check,flush=True)
    result=dict(source=provenance(scenario),comparison=NASA,one_year=check,
                frozen=frozen(args.samples,912,scenario))
    args.output.parent.mkdir(exist_ok=True,parents=True)
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(args.output)
