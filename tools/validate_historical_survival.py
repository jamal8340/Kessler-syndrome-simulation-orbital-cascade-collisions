"""F10.3: isolated historical clouds with production drag, to a late TLE epoch.
Nominal atmosphere or constant F10.7; no secondary collisions or detection model.
"""
from datetime import datetime, timezone
import argparse
import hashlib
import json
from pathlib import Path
import tempfile
import numpy as np
from validate_historical_modes import (ROOT, TLE_DIR, VALIDATIONS, aggregate,
    compare_population, event_metrics, load_real_debris, load_scenario, resolve, variant_spec)
from kessler_sim.catalogue import datetime_to_jd
from kessler_sim.drag import DragConfig
from kessler_sim.validation import _population


def surviving_population(sim, event, pid, t):
    ids = event.fragment_ids[event.fragment_origin_ids == pid]
    rows = np.array([sim.table.row(int(i)) for i in ids], dtype=int)
    rows = rows[(sim.table.t_created[rows] <= t) & (sim.table.t_destroyed[rows] > t)]
    el = sim.table.elements_at(t, rows)
    return _population('simulated', el.a, el.e, el.i)


def run_case(name, seeds, seed_start, tle_dir, target, f107=None):
    path = resolve(name)
    base = json.loads(path.read_text(encoding='utf-8'))
    real, sources = {}, {}
    for pid, label, fname in VALIDATIONS[name]['parents']:
        f = Path(tle_dir)/fname
        real[pid] = p = load_real_debris(f)
        sources[str(pid)] = dict(label=label, count=p.count, epoch=p.epoch,
            sha256=hashlib.sha256(f.read_bytes()).hexdigest())
    modes = ['legacy_remnants', 'parental_remnants']
    if name == 'fengyun_1c_2007':
        modes.append('parental_remnants_sc_interceptor')
    output = dict(scenario=name, scenario_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                  real_survivors=sources, modes={})
    with tempfile.TemporaryDirectory() as td:
        spec_path = Path(td)/'scenario.json'
        for mode in modes:
            by_parent = {pid:[] for pid in real}
            rows = []
            for seed in range(seed_start,seed_start+seeds):
                spec=variant_spec(base,name,'parental_remnants' if mode.endswith('_sc_interceptor') else mode,seed)
                if mode.endswith('_sc_interceptor'):
                    for obj in spec['objects']:
                        if obj['id']==900001: obj['am_parent_type']='SC'
                spec_path.write_text(json.dumps(spec),encoding='utf-8')
                sim=load_scenario(spec_path)
                ev=sim.events[0]
                metrics=event_metrics(ev)
                end=(datetime_to_jd(target)-sim.epoch_jd)*86400
                if end<ev.t: raise ValueError('target precedes breakup')
                initial={pid:surviving_population(sim,ev,pid,ev.t).count for pid in real}
                sim.enable_drag(DragConfig(f107=f107,stationkeeping=False,
                    reentry_altitude_km=sim.config.reentry_altitude_km),t=ev.t)
                sim.advance_drag(end)
                per_parent={}
                for pid,p in real.items():
                    final=surviving_population(sim,ev,pid,end)
                    cmp=compare_population(final,p)
                    cmp.update(initial_count=initial[pid], drag_lost=initial[pid]-final.count,
                        count_ratio=final.count/p.count,
                        survival_fraction=final.count/initial[pid] if initial[pid] else None)
                    if not 0<=final.count<=initial[pid]: raise RuntimeError('invalid population accounting')
                    by_parent[pid].append(cmp)
                    per_parent[str(pid)]=cmp
                rows.append(dict(seed=seed, event=metrics, parents=per_parent))
            output['modes'][mode]=dict(parents={str(pid):aggregate(r) for pid,r in by_parent.items()},
                invariant_violations=sum(r['event']['invariant_violation'] for r in rows),per_seed=rows)
            print(name,mode,{pid:round(aggregate(r)['count']['mean'],2) for pid,r in by_parent.items()},flush=True)
    return output


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--seeds',type=int,default=20)
    p.add_argument('--seed-start',type=int,default=0)
    p.add_argument('--scenario',choices=['all',*VALIDATIONS],default='all')
    p.add_argument('--tle-dir',type=Path,default=TLE_DIR)
    p.add_argument('--target',default='2026-11-12')
    p.add_argument('--f107',type=float,default=None)
    p.add_argument('--output',type=Path,default=ROOT/'results/f10_3_historical_survival.json')
    args=p.parse_args()
    if args.seeds<1 or args.seed_start<0: p.error('invalid seeds')
    target=datetime.strptime(args.target,'%Y-%m-%d').replace(tzinfo=timezone.utc)
    names=list(VALIDATIONS) if args.scenario=='all' else [args.scenario]
    report=dict(scope=__doc__,target_utc=target.isoformat(),seeds=args.seeds,seed_start=args.seed_start,
        f107=args.f107,numpy_version=np.__version__,assumptions=[
        'Observation TLE epochs vary within each group; no SGP4 re-epoching or catalogue completeness model.',
        'Only initial fragments, no secondary collisions or external populations.',
        'Fengyun interceptor SC/RB is an uncertainty sensitivity, not a verified historical classification.',
        'Constant nominal density or fixed F10.7 is not observed historical space weather.',
        'No calibration to observed counts.'],
        source_sha256={f:hashlib.sha256((ROOT/f).read_bytes()).hexdigest() for f in (
        'src/kessler_sim/breakup.py','src/kessler_sim/drag.py','src/kessler_sim/engine.py','src/collision_physics/fragmentation.py')},
        cases=[run_case(n,args.seeds,args.seed_start,args.tle_dir,target,args.f107) for n in names])
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(args.output)
    if any(m['invariant_violations'] for c in report['cases'] for m in c['modes'].values()): raise SystemExit(1)

if __name__=='__main__': main()
