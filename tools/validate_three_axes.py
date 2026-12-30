"""F11.1: historical count/decay sensitivity and frozen catalogue CUBE audit.
No calibration or production changes. Not an observed collision-rate validation.
"""
from datetime import datetime, timezone
import argparse
import hashlib
import json
from pathlib import Path
import tempfile
import numpy as np
from validate_historical_modes import (ROOT, TLE_DIR, VALIDATIONS, event_metrics,
    load_scenario, resolve, stats, variant_spec, load_real_debris)
from validate_historical_survival import surviving_population
from kessler_sim import orbits
from kessler_sim.catalogue import datetime_to_jd
from kessler_sim.cascade import CubeConfig, DAY, YEAR, sample_pairs
from kessler_sim.drag import DragConfig
from kessler_sim.full_catalogue import DEFAULT_FULL_CATALOGUE, load_full_catalogue

OBS2016 = {24946: 364, 22675: 1141, 25730: 2880}
SOURCE = 'https://www.orbitaldebris.jsc.nasa.gov/quarterly-news/pdfs/odqnv20i1-2.pdf'
EPOCHS = ('2016-01-01', '2026-11-12')


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def historical(seeds, sizes, f107=None, observed=False):
    out = []
    for name in VALIDATIONS:
        path = resolve(name)
        base = json.loads(path.read_text(encoding='utf-8'))
        from validate_nine import debris_only
        with tempfile.TemporaryDirectory() as td:
            obs = {pid: (OBS2016[pid], debris_only(TLE_DIR/fname,pid,Path(td)/fname)[0].count)
                   for pid, _, fname in VALIDATIONS[name]['parents']}
            spec_path = Path(td)/'scenario.json'
            for size in sizes:
                rows = []
                for seed in range(seeds):
                    spec = variant_spec(base, name, 'parental_remnants', seed)
                    spec['l_min_m'] = size
                    spec_path.write_text(json.dumps(spec), encoding='utf-8')
                    sim = load_scenario(spec_path)
                    ev = sim.events[0]
                    m = event_metrics(ev)
                    m['effective_l_min_m'] = float(ev.l_min_m)
                    initial = {pid: surviving_population(sim, ev, pid, ev.t).count for pid in obs}
                    sim.enable_drag(DragConfig(f107=f107, stationkeeping=False,
                        solar_cycle="observed" if observed else None, max_step_s=(10 if observed else 90)*DAY,
                        reentry_altitude_km=sim.config.reentry_altitude_km), t=ev.t)
                    counts = []
                    for date in EPOCHS:
                        end = (datetime_to_jd(datetime.fromisoformat(date).replace(tzinfo=timezone.utc))-sim.epoch_jd)*DAY
                        sim.advance_drag(end)
                        counts.append({pid: surviving_population(sim, ev, pid, end).count for pid in obs})
                    per_parent = {}
                    for pid in obs:
                        a,b,c = initial[pid],counts[0][pid],counts[1][pid]
                        if not 0 <= c <= b <= a:
                            raise RuntimeError('invalid population accounting')
                        per_parent[str(pid)] = dict(initial=a, count_2016=b, count_2026=c,
                            survival_2016_to_2026=c/b if b else None)
                    rows.append(dict(seed=seed,event=m,parents=per_parent))
                parents = {}
                for pid,(b,c) in obs.items():
                    p = [r['parents'][str(pid)] for r in rows]
                    parents[str(pid)] = dict(observed_2016=b, observed_2026=c,
                        observed_catalogue_ratio=c/b, **{k: stats([r[k] for r in p]) for k in p[0]})
                out.append(dict(scenario=name, requested_l_min_m=size, scenario_sha256=sha(path),
                    effective_l_min_m=stats([r['event']['effective_l_min_m'] for r in rows]),
                    parents=parents, invariant_violations=sum(r['event']['invariant_violation'] for r in rows), per_seed=rows))
                print(name,size,{pid:[round(p['count_2016']['mean'],1),round(p['count_2026']['mean'],1)] for pid,p in parents.items()},flush=True)
    return out


def uniform_cube(repeats=1000, seed=912):
    """Independent reference: iid uniform positions in aligned cubic cells.
    Half of 100 particles travel +5 km/s and half -5; only unlike pairs contribute.
    """
    rng=np.random.default_rng(seed)
    n,side,dt,radius=100,40.,3600.,2.
    ids=np.arange(n)
    v=np.zeros((n,3)); v[:n//2,0]=5.; v[n//2:,0]=-5.
    expected=(n//2)**2*10*np.pi*(2*radius/1000)**2*dt/side**3
    out=[]
    for size in (5.,10.,20.):
        cfg=CubeConfig(cube_km=size,step_s=dt,grid='fixed',probability='poisson')
        values=[]; hits=0; saturated=0
        for _ in range(repeats):
            r=rng.uniform(0,side,(n,3))
            s=sample_pairs(ids,r,v,np.full(n,radius),np.full(n,-1),cfg,rng)
            values.append(s.expected_intensity); hits+=len(s.pairs); saturated+=s.saturated_count
        mean=float(np.mean(values))
        out.append(dict(cube_km=size,analytic_intensity=expected,measured_mean=mean,
            standard_error=float(np.std(values,ddof=1)/np.sqrt(repeats)),
            relative_error=mean/expected-1,drawn_accepted=hits,saturated=saturated))
    return out


def catalogue_rate(dataset, days=30., samples=180, seed=912):
    """Fixed original population: same stratified times across every grid width.
    Annualized intensity, not cascade event count; no drag/births/collisions/failures.
    """
    tb,epoch,_=load_full_catalogue(dataset)
    rows=tb.alive_rows(0.)
    rows=rows[orbits.perigee_radius(tb.elements_at(0.,rows))>orbits.R_MEAN+150.]
    rng=np.random.default_rng(seed)
    times=(np.arange(samples)+rng.random(samples))*days*DAY/samples
    offsets=rng.random((samples,3))
    configs=[(size,avoid) for size in (5.,10.,20.) for avoid in (0.,.9)]
    values={k:[] for k in configs}; saturated={k:0 for k in configs}; candidates={k:0 for k in configs}
    for t,offset in zip(times,offsets):
        r,v=tb.states(float(t),rows)
        active=tb.controlled(float(t),rows)
        for k in configs:
            size,avoid=k
            cfg=CubeConfig(cube_km=size,step_s=DAY,active_pair_avoidance=avoid)
            s=sample_pairs(tb.ids[rows],r,v,tb.radius_m[rows],tb.parent_event[rows],cfg,rng,
                grid_offset_km=offset*size,intact_active=active)
            values[k].append(s.expected_intensity*YEAR/DAY)
            saturated[k]+=s.saturated_count; candidates[k]+=s.candidate_count
    out=[]
    for k in configs:
        a=np.array(values[k]); size,avoid=k
        out.append(dict(cube_km=size,active_pair_avoidance=avoid,
            annualized_intensity_mean=float(a.mean()), annualized_intensity_se=float(a.std(ddof=1)/np.sqrt(samples)),
            saturated=saturated[k],candidate_pairs=candidates[k],per_sample_annualized=a.tolist()))
    return dict(catalogue_sha256=sha(dataset),epoch_jd=epoch,objects=len(rows),days=days,samples=samples,seed=seed,variants=out)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--seeds',type=int,default=10)
    p.add_argument('--sizes',type=float,nargs='+',default=[.1,.075])
    flux = p.add_mutually_exclusive_group()
    flux.add_argument('--f107',type=float)
    flux.add_argument('--observed',action='store_true',help='Use historical 81-day mean F10.7, no predictions')
    p.add_argument('--samples',type=int,default=180)
    p.add_argument('--uniform-repeats',type=int,default=1000)
    p.add_argument('--days',type=float,default=30.)
    p.add_argument('--dataset',type=Path,default=DEFAULT_FULL_CATALOGUE)
    p.add_argument('--part',choices=['all','historical','cube'],default='all')
    p.add_argument('--output',type=Path,default=ROOT/'results/f11_1_three_axes.json')
    a=p.parse_args()
    if min(a.seeds,a.samples,a.uniform_repeats)<2 or not np.isfinite(a.days) or a.days<=0 or any(not np.isfinite(x) or x<=0 for x in a.sizes):
        p.error('at least two samples/seeds/repeats, positive finite days/sizes required')
    report=dict(scope=__doc__,numpy_version=np.__version__,seeds=a.seeds,f107=a.f107,observation_2016_source=SOURCE,
        observation_epochs=EPOCHS,limitations=['2016 and 2026 catalogue definitions/completeness can differ; ratios are not exact cohort survival.',
        ('81-day mean observed flux, density clipped to 70..250 sfu, Ap proxy.' if a.observed
         else 'Nominal or constant flux is not measured historical weather.'), 'Different size thresholds are sensitivity, not calibrated detection.',
        'Frozen catalogue rate is a numerical convergence test; not an observed event rate.', 'Avoidance is an uncalibrated sensitivity parameter.'],
        source_sha256={f:sha(ROOT/f) for f in ('src/kessler_sim/breakup.py','src/kessler_sim/drag.py','src/kessler_sim/engine.py','src/kessler_sim/cascade.py','src/collision_physics/fragmentation.py')})
    if a.part in ('all','historical'):
        from kessler_sim.drag import OBS_FILE
        report['observed_f107_sha256']=sha(OBS_FILE) if a.observed else None
        report['historical']=historical(a.seeds,a.sizes,a.f107,a.observed)
    if a.part in ('all','cube'):
        report['uniform_cube']=uniform_cube(a.uniform_repeats)
        report['catalogue_cube']=catalogue_rate(a.dataset,a.days,a.samples)
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(a.output,flush=True)
    if any(x['invariant_violations'] for x in report.get('historical',[])): raise SystemExit(1)

if __name__=='__main__': main()
