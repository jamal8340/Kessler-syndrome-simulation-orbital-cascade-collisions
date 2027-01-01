"""F11.2: frozen catalogue CUBE attribution and geometry/step sensitivity.
Not a collision forecast. No production changes or catalogue identities in output.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from kessler_sim import orbits
from kessler_sim.cascade import DAY, YEAR, collision_intensity
from kessler_sim.full_catalogue import DEFAULT_FULL_CATALOGUE, load_full_catalogue

ROOT = Path(__file__).resolve().parents[1]
WIDTHS = (5., 10., 20.)
STEPS = (3600., 21600., DAY)
AVOID = (0., .9)


def same_cell_pairs(r, width, offset):
    """Enumerate all unordered pairs in translated cells; no all-to-all matrix."""
    cells = np.floor((r + offset) / width).astype(np.int64)
    order = np.lexsort((cells[:, 2], cells[:, 1], cells[:, 0]))
    ordered = cells[order]
    bounds = np.r_[0, np.flatnonzero(np.any(ordered[1:] != ordered[:-1], axis=1))+1, len(r)]
    aa, bb = [], []
    for g in np.flatnonzero(np.diff(bounds)>1):
        idx = order[bounds[g]:bounds[g+1]]
        i,j = np.triu_indices(len(idx), 1)
        aa.append(idx[i]); bb.append(idx[j])
    if not aa:
        return np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64)
    return np.concatenate(aa), np.concatenate(bb)


def attribution(r, v, radius, controlled, constellation, rp, ra, width, offset):
    i,j = same_cell_pairs(r,width,offset)
    rel = np.linalg.norm(v[i]-v[j],axis=1)
    lam = collision_intensity(rel,radius[i],radius[j],DAY,width)
    cc = controlled[i]&controlled[j]
    mixed = controlled[i]^controlled[j]
    same = (constellation[i]!='')&(constellation[i]==constellation[j])
    # Lower bound for separation of frozen Kepler ellipses, NOT actual orbits
    # with unmodelled short-period motion or state uncertainty.
    gap = np.maximum(rp[i]-ra[j],rp[j]-ra[i])-(radius[i]+radius[j])/1000.
    masks = {'controlled_controlled':cc,'controlled_passive':mixed,
             'passive_passive':~(cc|mixed),'same_named_constellation':same,
             'same_constellation_controlled':same&cc,
             'radially_disjoint':gap>0.,'radially_disjoint_gt_1km':gap>1.,
             'radially_disjoint_gt_5km':gap>5.,'relative_speed_lt_0_1':rel<.1,
             'relative_speed_gt_5':rel>5.,'starlink_starlink':(constellation[i]=='STARLINK')&(constellation[j]=='STARLINK')}
    return lam,cc,masks


def aggregate_sample(lam, cc, masks, avoid):
    x=lam*np.where(cc,1.-avoid,1.)
    factor=YEAR/DAY
    out={'annualized_intensity':float(x.sum()*factor),
         'candidate_pairs':len(x),
         'breakdown':{k:float(x[m].sum()*factor) for k,m in masks.items()},
         'step_sensitivity':{}}
    for dt in STEPS:
        l=x*dt/DAY
        out['step_sensitivity'][str(int(dt))]={'saturated':int(np.count_nonzero(l>=1)),
            'linear':float(np.minimum(1.,l).sum()*YEAR/dt),
            'poisson':float((-np.expm1(-l)).sum()*YEAR/dt)}
    return out


def summarise(rows):
    a=np.array([r['annualized_intensity'] for r in rows])
    return {'annualized_intensity_mean':float(a.mean()),'annualized_intensity_se':float(a.std(ddof=1)/np.sqrt(len(a))),
        'candidate_pairs':sum(r['candidate_pairs'] for r in rows),
        'breakdown_annualized':{k:float(np.mean([r['breakdown'][k] for r in rows])) for k in rows[0]['breakdown']},
        'step_sensitivity':{k:{m:(sum(r['step_sensitivity'][k][m] for r in rows) if m=='saturated' else float(np.mean([r['step_sensitivity'][k][m] for r in rows]))) for m in rows[0]['step_sensitivity'][k]} for k in rows[0]['step_sensitivity']},
        'per_sample_annualized':a.tolist()}


def run(dataset,samples=720,days=30.,seed=912,phase_control=False,unknown_propulsion='assumed',
        table=None,start_s=0.):
    """`table` and `start_s` replace the loaded catalogue by an already prepared state."""
    if samples<2 or not np.isfinite(days) or days<=0: raise ValueError('invalid sampling')
    if table is None:
        tb,epoch,_=load_full_catalogue(dataset,unknown_propulsion=unknown_propulsion)
    else:
        tb,epoch=table,json.loads(Path(dataset).read_text(encoding='utf-8'))['epoch_jd']
    rows=tb.alive_rows(start_s)
    rows=rows[orbits.perigee_radius(tb.elements_at(start_s,rows))>orbits.R_MEAN+150.]
    rng=np.random.default_rng(seed)
    times=start_s+(np.arange(samples)+rng.random(samples))*days*DAY/samples
    offsets=rng.random((samples,3))
    phase_rng=np.random.default_rng(np.random.SeedSequence([seed,112]))
    radius=tb.radius_m[rows]; names=tb.constellation[rows].copy()
    # Extend reporting tags only; never change production eligibility.
    for prefix in ('KUIPER','GUOWANG','QIANFAN'):
        mask=np.array([str(s).upper().startswith(prefix) for s in tb.names[rows]])&(tb.category[rows]=='active')
        names[mask]=prefix
    el0=tb.elements_at(start_s,rows); rp=orbits.perigee_radius(el0); ra=orbits.apogee_radius(el0)
    modes=('time','random_phase') if phase_control else ('time',)
    store={(mode,w,av):[] for mode in modes for w in WIDTHS for av in AVOID}
    for t,offset in zip(times,offsets):
        active=tb.controlled(float(t),rows)
        for mode in modes:
            if mode=='time': r,v=tb.states(float(t),rows)
            else:
                el=tb.elements_at(float(t),rows)
                el.m=phase_rng.uniform(0.,orbits.TWO_PI,len(rows))
                r,v=orbits.elements_to_state(el,0.)
            for w in WIDTHS:
                lam,cc,masks=attribution(r,v,radius,active,names,rp,ra,w,offset*w)
                for av in AVOID:
                    store[mode,w,av].append(aggregate_sample(lam,cc,masks,av))
    return dict(scope=__doc__,catalogue_sha256=hashlib.sha256(Path(dataset).read_bytes()).hexdigest(),
        source_sha256={f:hashlib.sha256((ROOT/f).read_bytes()).hexdigest() for f in ('src/kessler_sim/cascade.py','src/kessler_sim/orbits.py','src/kessler_sim/full_catalogue.py','src/kessler_sim/state.py')},
        numpy_version=np.__version__,epoch_jd=epoch,objects=len(rows),controlled=int(tb.controlled(start_s,rows).sum()),samples=samples,days=days,seed=seed,unknown_propulsion=unknown_propulsion,
        limitations=['All rates are frozen population quadrature estimates, not observed collision frequencies.','Breakdown masks overlap except the three controlled/passive classes.','Radial gaps use fixed mean ellipses, not true orbit separation; do not use them to exclude real collisions.','Random phase destroys actual coordination and is sensitivity only.','Step sensitivity holds sampled geometry fixed; no event draws or time evolution.'],
        variants=[dict(mode=mode,cube_km=w,active_pair_avoidance=av,**summarise(rs)) for (mode,w,av),rs in store.items()])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--dataset',type=Path,default=DEFAULT_FULL_CATALOGUE)
    p.add_argument('--samples',type=int,default=720); p.add_argument('--days',type=float,default=30.)
    p.add_argument('--seed',type=int,default=912); p.add_argument('--phase-control',action='store_true')
    p.add_argument('--unknown-propulsion',choices=['assumed','passive'],default='assumed')
    p.add_argument('--output',type=Path,default=ROOT/'results/f11_2_cube_geometry.json')
    a=p.parse_args(); report=run(a.dataset,a.samples,a.days,a.seed,a.phase_control,a.unknown_propulsion)
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    for x in report['variants']:
        print(x['mode'],x['cube_km'],x['active_pair_avoidance'],round(x['annualized_intensity_mean'],3))
    print(a.output)

if __name__=='__main__': main()
