"""Replicated, resumable Kessler study. Each horizon is read from the same trajectory."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass, replace
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np

from . import load_scenario, orbits
from .measurements import Exposure
from .failures import schedule_failures
from .cascade import CubeConfig, YEAR, run_batch
from .cascade_preview import initial_impact
from .drag import DragConfig, SOLAR_ACTIVITY_FILE, AP_DENSITY_FILE
from .ensemble import parse_seeds
from .full_catalogue import DEFAULT_FULL_CATALOGUE
from .missions import Missions, schedule
from .scenario import resolve, study_physics


@dataclass(frozen=True)
class Case:
    missions: Missions = Missions()
    avoid_two: float = .999
    avoid_one: float = .9
    radius: float = 20.
    kernel: str = 'sphere'
    ticks: int = 6
    solar: str = 'nominal'
    minimum: float = .10
    impact: bool = False
    impact_km: float = 800.
    blackout: bool = False


CASES = {
    'closed': Case(),
    'cube': Case(kernel='cube'),
    'impact': Case(impact=True),
    'no_avoidance': Case(avoid_one=0., avoid_two=0.),
    'avoid_50': Case(avoid_one=.50, avoid_two=.50),
    'avoid_90': Case(avoid_one=.90, avoid_two=.90),
    'avoid_99': Case(avoid_one=.99, avoid_two=.99),
    'avoid_999': Case(avoid_one=.999, avoid_two=.999),
    'blackout': Case(blackout=True, missions=Missions(annual_failure=1.)),
    'impact_500': Case(impact=True, impact_km=500.),
    'impact_1000': Case(impact=True, impact_km=1000.),
    'failures': Case(missions=Missions(annual_failure=.05)),
    'low_sun': Case(solar='low'),
    'high_sun': Case(solar='high'),
    'launches': Case(missions=Missions(launches=1500)),
    'growth': Case(missions=Missions(launches=3000)),
    'radius_15': Case(radius=15.),
}
START = 600.
SCENARIO = 'catalogue_full_remnants'
V2 = 'catalogue_full_v2'
V3 = 'catalogue_full_v3'


def study_options(parser):
    parser.add_argument('--v2', action='store_true',
                        help='use per-parent unknown A/M and a 50 percent proxy limit')
    parser.add_argument('--v3', action='store_true',
                        help='V2 with per-fragment speed limit, rotating atmosphere with Ap and refitted A/M')
    parser.add_argument('--out', type=Path)


def study_paths(args):
    if getattr(args, 'v3', False):
        if args.v2:
            raise ValueError('choose --v2 or --v3, not both')
        out = args.out or Path('results/nine_v3')
        if out.resolve() in (Path('results/nine').resolve(), Path('results/nine_v2').resolve()):
            raise ValueError('choose a separate --out for v3')
        return V3, out
    if args.v2:
        out = args.out or Path('results/nine_v2')
        if out.resolve() == Path('results/nine').resolve():
            raise ValueError('choose a separate --out for v2')
        return V2, out
    return SCENARIO, args.out or Path('results/nine')


def prepare(case, seed, fast=False, scenario=SCENARIO, *, drag_limits=None, max_proxy_fraction=None):
    if drag_limits and set(drag_limits) - {'max_step_s', 'max_axis_change_km'}:
        raise ValueError('drag_limits may only set max_step_s and max_axis_change_km')
    sim = load_scenario(scenario)
    # Disable secular extrapolation of one-day measured ndot for high, passive orbits too.
    sim.table.elements.ndot[:] = 0.
    sim.config = replace(sim.config, max_fragments=60000)
    if max_proxy_fraction is not None:        # before the initial impact breaks up
        sim.config = replace(sim.config, max_proxy_fraction=max_proxy_fraction)
    if case.impact:
        initial_impact(sim, altitude_km=case.impact_km, t=START, seed=seed, l_min_m=case.minimum)
    if case.blackout:
        if case.missions.launches or case.missions.annual_failure != 1.:
            raise ValueError('blackout requires 100% failure without launches')
        schedule_failures(sim, 1., seed=seed, start_s=START)
        sim.failure_config['scope'] = 'all controlled, all orbits at t0'
        empty = np.array([], dtype=int)
        schedule_info = empty, empty, empty.astype(float), empty
    else:
        schedule_info = schedule(sim, case.missions, seed, START)
    sim.fast_forward = fast
    sim.enable_drag(DragConfig(solar_cycle=case.solar, **getattr(sim, 'drag_options', {}),
                               **(drag_limits or {})), t=START)
    cfg = CubeConfig(seed=seed, cube_km=float(np.cbrt(4*np.pi/3)*case.radius),
                     encounter_radius_km=case.radius if case.kernel == 'sphere' else None,
                     step_s=YEAR/case.ticks, probability='poisson', min_fragment_size_m=case.minimum,
                     active_pair_avoidance=case.avoid_two, single_avoidance=case.avoid_one)
    return sim, cfg, schedule_info


def simulate(case, seed, years, fast=False, scenario=SCENARIO, *, prepared=None, year_grid=False,
             observer=None, on_year_end=None, limits=None, pair_observer=None):
    """One trajectory. The keyword-only options are for V4 and default to the V1-V3 path:
    `prepared` is a checked result of prepare(), `year_grid` selects the exact annual
    clock, `observer` additionally sees every sample, `limits` are run_batch stop limits."""
    sim, cfg, (new, disposed, ends, abandoned) = prepared or prepare(case, seed, fast, scenario)
    exposure = Exposure()
    def observe(*sample, **kw):
        exposure(*sample, **kw)
        if observer is not None:
            observer(*sample, **kw)
    report = run_batch(sim, cfg, years*YEAR, start_s=START, record_every_days=365.25,
                       progress_every_days=0, observer=observe, on_year_end=on_year_end,
                       pair_observer=pair_observer,
                       ticks_per_year=case.ticks if year_grid else None, **(limits or {}))
    exposure.finish(sim, report)
    tb = sim.table
    generations = np.array([ev['generation'] for ev in report['initial_event_details']+report['events']])
    for snap in report['history']:
        t = snap['t']
        alive = tb.alive_rows(t)
        parents = tb.parent_event[alive]
        gen = generations[parents[parents>=0]] if len(generations) else np.array([],dtype=int)
        snap.update(launched=int(np.sum(tb.t_created[new]<=t)),
                    disposed=int(np.sum((ends<=t) & (tb.t_destroyed[disposed]==ends))),
                    retired_passive=int(np.sum((tb.t_retired[abandoned]<=t) &
                                               (tb.t_retired[abandoned]<tb.t_destroyed[abandoned]))),
                    alive_by_generation=np.bincount(gen.astype(int)).tolist())
        if len(alive) != snap['alive'] or len(gen) != snap['fragments_alive']:
            raise RuntimeError("population accounting failed")
    report.update(case=asdict(case), scenario=scenario, fast=fast,
                  effective_min_fragment_size_m=case.minimum,
                  effective_max_fragments=sim.config.max_fragments)
    if getattr(sim, 'drag_options', None):
        report.update(drag_options=sim.drag_options,
                      am_refit=getattr(sim.load_report, 'am_refit', None))
    return sim, report


def provenance(scenario=SCENARIO):
    root = Path(__file__).parent
    files = [DEFAULT_FULL_CATALOGUE, SOLAR_ACTIVITY_FILE, resolve(scenario),
             root.parent/'collision_physics/fragmentation.py', root/'fast_drag.cpp']
    files += [root/(name+'.py') for name in ('study','measurements','scenario','catalogue','missions','cascade','engine','state','orbits',
              'drag','fast_drag','breakup','full_catalogue','failures','residual_remnants','cascade_preview')]
    if study_physics(scenario)[1].get('ap') is not None:
        files.append(AP_DENSITY_FILE)
    # Git for Windows may check out text files with CRLF. This does not
    # change the model. The private catalogue is still hashed byte for byte.
    return {f.name: hashlib.sha256(f.read_bytes() if f == DEFAULT_FULL_CATALOGUE
                                  else f.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
            for f in files}


def run_job(job):
    name, seed, years, fast, out, hashes, scenario = job
    path = out/'runs'/f'{name}-{seed}.json.gz'
    meta = dict(case_name=name, seed=seed, years=years, fast=fast, case=asdict(CASES[name]),
                sha256=hashes, numpy=np.__version__)
    if path.exists():
        with gzip.open(path,'rt',encoding='utf-8') as f:
            report = json.load(f)
        if report['study'] != meta:
            raise ValueError(f'Incompatible cached file {path}, choose a new --out')
    else:
        _, report = simulate(CASES[name],seed,years,fast,scenario)
        report['study'] = meta
        temp = path.with_suffix('.tmp')
        with gzip.open(temp,'wt',encoding='utf-8') as f:
            json.dump(report,f,allow_nan=False)
        temp.replace(path)
    print(name,seed,report['status'],report['simulated_years'],report['final_alive'],
          report['secondary_collisions'],round(report['elapsed_s'],1),flush=True)
    return path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cases',nargs='+',choices=CASES,default=list(CASES))
    p.add_argument('--seeds',type=parse_seeds,default='1-10')
    p.add_argument('--years',type=int,default=100)
    p.add_argument('--workers',type=int,default=1)
    p.add_argument('--fast', action='store_true')
    study_options(p)
    args = p.parse_args()
    if args.years < 1 or args.workers < 1 or len(set(args.cases)) != len(args.cases):
        p.error('positive years/workers and distinct cases required')
    scenario, args.out = study_paths(args)
    hashes = provenance(scenario)
    (args.out/'runs').mkdir(parents=True,exist_ok=True)
    jobs = [(name,seed,args.years,args.fast,args.out,hashes,scenario)
            for seed in args.seeds for name in args.cases]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        paths = list(pool.map(run_job,jobs))
    from .study_report import write_report
    write_report(sorted((args.out/'runs').glob('*.json.gz')),args.out,scenario)


if __name__ == '__main__':
    main()
