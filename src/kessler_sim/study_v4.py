"""V4 study path: one checked factory, an exact annual clock and resumable records.

V4 is the V3 physics (`prepare(CASES['closed'], seed, scenario=V3)`) with one change per
arm. V1-V3 keep their own entry points and results; nothing here is added to CASES.

    python -m kessler_sim.study_v4 --arms B --seeds 1-2 --years 1 --k 6 --out results/v4/smoke --fast

Only this module may build V4 simulations (not the `cascade` or `ensemble` command line).
The pilot and production campaigns of the specification belong to P3.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass, replace
import gzip
import json
import os
from pathlib import Path
from time import perf_counter, process_time

import numpy as np

from . import drag, fast_drag, full_catalogue, study
from .cascade import YEAR
from .ensemble import parse_seeds
from .measurements import PairExposure, finalize_v4
from .missions import apply_adr
from .scenario import resolve
from .study import CASES, START, V3, Case
from .study_provenance import digest, v4_manifest

DRAG_PROFILES = {
    '90d': dict(max_step_s=90 * 86400., max_axis_change_km=5.),
    '45d': dict(max_step_s=45 * 86400., max_axis_change_km=2.5),
    '22d': dict(max_step_s=22.5 * 86400., max_axis_change_km=1.25),
}
MAX_FRAGMENTS = 60000
LIMITS = dict(max_objects=100_000, max_catalogue=250_000)   # technical stop limits
EXPECTED_SNAPSHOT_OBJECTS = 32598
PHASES = ('validation', 'validation_long', 'pilot', 'production', 'review')
# Independent random streams of one trajectory: SeedSequence(seed) with these keys.
RNG_STREAMS = dict(family='numpy SeedSequence / default_rng', block_id='seed', sample_time=0,
                   grid=1, pair_draw=2, breakup_seed=3, failure_time=4, residual_age=5,
                   disposal=6, launch_template=7, launch_angles=8)


@dataclass(frozen=True)
class V4Case:
    key: str
    case: Case
    max_proxy_fraction: float = .5
    adr_per_year: int = 0
    adr_first_year: int = 1
    adr_last_year: int = 20


def cases_v4(k):
    """The ten arms of the specification at k samples per year."""
    if not isinstance(k, (int, np.integer)) or isinstance(k, bool) or k <= 0:
        raise ValueError('k must be a positive integer')
    base = replace(CASES['closed'], ticks=int(k))
    missions = base.missions
    arms = [
        V4Case('B', base),
        V4Case('I5', replace(base, impact=True, impact_km=500.)),
        V4Case('I10', replace(base, impact=True, impact_km=1000.)),
        V4Case('A', replace(base, avoid_one=.50)),
        V4Case('S_low', replace(base, solar='low')),
        V4Case('S_high', replace(base, solar='high')),
        V4Case('L', replace(base, missions=replace(missions, launches=1500, launch_years=10))),
        V4Case('R', base, adr_per_year=5),
        V4Case('D', replace(base, missions=replace(missions, disposal=.50))),
        V4Case('F', base, max_proxy_fraction=0.),
    ]
    return {a.key: a for a in arms}


def _flat(obj, prefix=''):
    for key, value in obj.items():
        if isinstance(value, dict):
            yield from _flat(value, f'{prefix}{key}.')
        else:
            yield prefix + key, value


def changes_from_base(v4case, base):
    """Fields of an arm that differ from the base arm."""
    a, b = (dict(_flat(asdict(x))) for x in (v4case, base))
    return {k: a[k] for k in a if k != 'key' and a[k] != b[k]}


def _require(condition, what):
    if not condition:
        raise RuntimeError(f'V4 profile check failed: {what}')


def prepare_v4(v4case, seed, fast=False, drag_profile='90d'):
    """study.prepare with the V3 scenario, followed by a check of what was really built."""
    case = v4case.case
    if case.kernel not in ('sphere', 'cube'):
        raise ValueError("kernel must be 'sphere' or 'cube'")
    if not isinstance(case.ticks, (int, np.integer)) or case.ticks <= 0:
        raise ValueError('k must be a positive integer')
    if drag_profile not in DRAG_PROFILES:
        raise ValueError(f'drag_profile must be one of {sorted(DRAG_PROFILES)}')
    spec = json.loads(resolve(V3).read_text(encoding='utf-8'))
    if spec.get('dv_law') or spec.get('am_laws'):
        raise ValueError('V4 forbids dv_law and am_laws')
    limits = DRAG_PROFILES[drag_profile]
    sim, cfg, plan = study.prepare(case, seed, fast, V3, drag_limits=limits,
                                   max_proxy_fraction=v4case.max_proxy_fraction)
    br, dc = sim.config, sim.drag_config
    _require(br.am_model == 'parental_v2' and br.velocity_cap == 'per_fragment', 'fragmentation law')
    _require(br.dv_law is None and br.am_laws is None, 'experimental laws are off')
    _require(br.track_residual_remnants and br.max_proxy_fraction == v4case.max_proxy_fraction,
             'structural proxies')
    _require(br.max_fragments == MAX_FRAGMENTS, 'fragment cap')
    _require(dc.corotation and dc.ap == 'series' and dc.solar_cycle == case.solar
             and dc.epoch_jd == sim.epoch_jd, 'atmosphere')
    _require(all(getattr(dc, k) == v for k, v in limits.items()), 'drag limits')
    _require(getattr(sim.load_report, 'am_refit', None) is not None, 'A/M refit')
    _require(cfg.step_s == YEAR / case.ticks and cfg.probability == 'poisson'
             and cfg.sampling == 'random' and cfg.grid == 'random'
             and cfg.controlled_geometry_margin_km is None
             and cfg.encounter_radius_km == (case.radius if case.kernel == 'sphere' else None)
             and (cfg.single_avoidance, cfg.active_pair_avoidance) == (case.avoid_one, case.avoid_two),
             'collision sampling')
    return sim, cfg, plan


def simulate_v4(v4case, seed, years, fast=False, drag_profile='90d', *, observer=None, limits=None):
    prepared = prepare_v4(v4case, seed, fast, drag_profile)

    def remove(sim, year, t):
        if v4case.adr_first_year <= year <= v4case.adr_last_year:
            apply_adr(sim, t, v4case.adr_per_year, year=year)

    pairs = PairExposure()
    sim, report = study.simulate(v4case.case, seed, years, fast, V3, prepared=prepared, year_grid=True,
                                 observer=observer, on_year_end=remove if v4case.adr_per_year else None,
                                 pair_observer=pairs, limits={**LIMITS, **(limits or {})})
    report['v4'] = dict(arm=v4case.key, drag_profile=drag_profile,
                        max_proxy_fraction=v4case.max_proxy_fraction,
                        changes_from_base=changes_from_base(v4case, cases_v4(v4case.case.ticks)['B']),
                        rng=RNG_STREAMS, **finalize_v4(sim, report, pairs))
    return sim, report


# ---------------------------------------------------------------- inputs and manifest

def input_files():
    """Binary inputs of the model, read at call time so that tests can substitute them."""
    return dict(catalogue=full_catalogue.DEFAULT_FULL_CATALOGUE, scenario=resolve(V3),
                solar_forecast=drag.SOLAR_ACTIVITY_FILE, ap_density=drag.AP_DENSITY_FILE)


def catalogue_summary(path=None, *, expected_objects=None):
    """Aggregates only: the snapshot and its identifiers stay local."""
    data = json.loads(Path(path or full_catalogue.DEFAULT_FULL_CATALOGUE).read_text(encoding='utf-8'))
    rows = data['objects']
    ids = {o['norad_id'] for o in rows}
    if len(ids) != len(rows):
        raise ValueError('catalogue IDs are not unique')
    if expected_objects is not None and len(rows) != expected_objects:
        raise ValueError(f'snapshot has {len(rows)} objects, expected {expected_objects}; '
                         'a different snapshot needs its own campaign label')

    def count(key):
        values = [str(o.get(key, 'unknown')) for o in rows]
        return {v: values.count(v) for v in sorted(set(values))}

    ranges = {k: [float(min(o[k] for o in rows)), float(max(o[k] for o in rows))]
              for k in ('mass_kg', 'radius_m', 'am_m2_per_kg')}
    powered = [o for o in rows if o['maneuverable']]
    return dict(objects=len(rows), unique_ids=len(ids), epoch_jd=data['epoch_jd'],
                category=count('category'), object_class=count('object_class'),
                parameter_source=count('param_source'), ranges=ranges, maneuverable=len(powered),
                maneuverable_unknown_propulsion=sum(o.get('object_type') == 'payload_unknown'
                                                    for o in powered),
                decay_fitted=sum('decay_fit' in str(o.get('param_source', '')) for o in rows))


def check_tables():
    """Forecast and density tables: complete, finite, increasing; share clipped to the tables."""
    years, curves = drag.solar_cycle_table()
    ap = drag.forecast_ap_table()
    levels, log_density = drag.ap_density_table()
    if np.any(np.diff(years) <= 0):
        raise ValueError('forecast dates must increase')
    for name, series in [*curves.items(), *ap.items()]:
        if series.shape != years.shape or not np.isfinite(series).all() or np.any(series < 0):
            raise ValueError(f'forecast column {name} is incomplete')
    nominal = curves['nominal']
    period = float(years[-1] - years[np.argmin(nominal[:np.argmax(nominal)])])
    if not period > 0:
        raise ValueError('the repeated solar cycle needs a positive period')
    if len(levels) < 2 or np.any(np.diff(levels) <= 0) or not np.isfinite(log_density).all():
        raise ValueError('the Ap density table needs two levels and positive densities')

    def clipped(series, low, high):
        return float(np.mean((series < low) | (series > high)))

    f107 = np.concatenate(list(curves.values()))
    geomagnetic = np.concatenate(list(ap.values()))
    return dict(forecast_rows=len(years), decimal_years=[float(years[0]), float(years[-1])],
                repeat_period_years=period, ap_levels=levels.tolist(),
                f107_clipped_share=clipped(f107, drag._F107[0], drag._F107[-1]),
                ap_clipped_share=clipped(geomagnetic, levels[0], levels[-1]))


def pairing_diagnostics(x, y):
    """Correlation of paired results and Var(Y-X)/(Var(Y)+Var(X)); above 1 pairing hurts."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    if x.shape != y.shape or x.ndim != 1 or len(x) < 2:
        raise ValueError('two paired series of at least two values are required')
    vx, vy = x.var(ddof=1), y.var(ddof=1)
    return dict(n=len(x),
                correlation=float(np.corrcoef(x, y)[0, 1]) if vx > 0 and vy > 0 else None,
                variance_ratio=float((y - x).var(ddof=1) / (vx + vy)) if vx + vy > 0 else None)


def campaign_manifest(k, years, fast, drag_profile, phase, *, synthetic=False):
    registry = {key: asdict(value) for key, value in cases_v4(k).items()}
    run_config = dict(k=int(k), years=int(years), drag_profile=drag_profile, phase=phase,
                      start_s=START, limits=LIMITS)
    return v4_manifest(inputs=input_files(), registry=registry, run_config=run_config,
                       backend='cpp' if fast else 'python',
                       library=fast_drag.LIBRARY if fast else None, synthetic=synthetic)


# ---------------------------------------------------------------- runs

def peak_memory_bytes():
    """Peak resident memory of this process (lifetime of the worker), if the OS tells."""
    if os.name != 'nt':
        import resource
        import sys
        return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (1 if sys.platform == 'darwin' else 1024)
    import ctypes
    from ctypes import wintypes

    class Counters(ctypes.Structure):
        _fields_ = [('cb', wintypes.DWORD), ('PageFaultCount', wintypes.DWORD)] + [
            (name, ctypes.c_size_t) for name in (
                'PeakWorkingSetSize', 'WorkingSetSize', 'QuotaPeakPagedPoolUsage',
                'QuotaPagedPoolUsage', 'QuotaPeakNonPagedPoolUsage', 'QuotaNonPagedPoolUsage',
                'PagefileUsage', 'PeakPagefileUsage')]

    counters = Counters(cb=ctypes.sizeof(Counters))
    kernel, psapi = ctypes.WinDLL('kernel32'), ctypes.WinDLL('psapi')
    kernel.GetCurrentProcess.restype = wintypes.HANDLE
    psapi.GetProcessMemoryInfo.argtypes = [wintypes.HANDLE, ctypes.POINTER(Counters), wintypes.DWORD]
    ok = psapi.GetProcessMemoryInfo(kernel.GetCurrentProcess(), ctypes.byref(counters), counters.cb)
    return int(counters.PeakWorkingSetSize) if ok else None


def record_path(out, meta):
    config = digest({k: meta[k] for k in ('arm', 'k', 'years', 'drag_profile', 'backend')})[:16]
    return Path(out) / 'runs' / meta['phase'] / f"{meta['arm']}-{config}" / f"{meta['seed']}.json.gz"


def load_record(path):
    with gzip.open(path, 'rt', encoding='utf-8') as stream:
        record = json.load(stream)
    if digest(record['report']) != record['report_sha256']:
        raise ValueError(f'{path}: checksum mismatch')
    return record


def run_job_v4(job):
    """Run one record or accept an existing one with the same identity and checksum."""
    arm, seed, years, k, fast, drag_profile, phase, out, manifest = job
    meta = dict(arm=arm, seed=int(seed), years=int(years), k=int(k), drag_profile=drag_profile,
                phase=phase, backend='cpp' if fast else 'python',
                model_and_data=manifest['model_and_data']['id'], plan=manifest['plan']['id'],
                synthetic=manifest['synthetic'])
    path = record_path(out, meta)
    if path.exists():
        record = load_record(path)
        if record['meta'] != meta:
            raise ValueError(f'{path}: stored with a different model, data or configuration; '
                             'use a new --out')
        if not record['report']['completed']:
            raise ValueError(f"{path}: partial record ({record['report']['status']}), not resumed")
        return path
    wall, cpu, fallbacks = perf_counter(), process_time(), fast_drag.FALLBACKS['sphere_pairs']
    _, report = simulate_v4(cases_v4(k)[arm], seed, years, fast, drag_profile)
    runtime = dict(wall_s=perf_counter() - wall, cpu_s=process_time() - cpu,
                   peak_memory_bytes=peak_memory_bytes(),
                   native_fallbacks=fast_drag.FALLBACKS['sphere_pairs'] - fallbacks)
    report = json.loads(json.dumps(report, allow_nan=False))
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix('.tmp')
    with gzip.open(temp, 'wt', encoding='utf-8') as stream:
        json.dump(dict(meta=meta, report=report, report_sha256=digest(report), runtime=runtime),
                  stream, allow_nan=False)
    temp.replace(path)
    return path


def write_manifest(out, manifest):
    """Create the campaign manifest once; a resumed campaign must match it."""
    path = Path(out) / f"manifest_{manifest['run_config']['id'][:16]}_{manifest['environment']['backend']}.json"
    identity = ('schema', 'synthetic', 'model_and_data', 'plan', 'run_config')
    if path.exists():
        stored = json.loads(path.read_text(encoding='utf-8'))
        changed = [k for k in identity if stored[k] != manifest[k]]
        if changed:
            raise ValueError(f'{path}: changed since the campaign started: {", ".join(changed)}')
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix('.tmp')
    temp.write_text(json.dumps(manifest, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    temp.replace(path)
    return path


def check_out(out):
    closed = [Path('results') / name for name in ('nine', 'nine_v2', 'nine_v3', 'check')]
    resolved = Path(out).resolve()
    if any(resolved == c.resolve() or c.resolve() in resolved.parents for c in closed):
        raise ValueError('V4 must not write into the closed V1-V3 results')
    return Path(out)


def run_campaign(arms, seeds, years, k, fast, out, *, drag_profile='90d', phase='validation',
                 workers=1, synthetic=False, pool_setup=()):
    out = check_out(out)
    if years < 1 or workers < 1 or len(set(arms)) != len(arms) or len(set(seeds)) != len(seeds):
        raise ValueError('positive years/workers and distinct arms and seeds required')
    if phase not in PHASES:
        raise ValueError(f'phase must be one of {PHASES}')
    unknown = set(arms) - set(cases_v4(k))
    if unknown:
        raise ValueError(f'unknown arms {sorted(unknown)}')
    # Inputs over their full range, before any trajectory.
    catalogue_summary(expected_objects=None if synthetic else EXPECTED_SNAPSHOT_OBJECTS)
    check_tables()
    manifest = campaign_manifest(k, years, fast, drag_profile, phase, synthetic=synthetic)
    write_manifest(out, manifest)
    jobs = [(arm, seed, years, k, fast, drag_profile, phase, out, manifest)
            for seed in seeds for arm in arms]
    if workers == 1:
        return [run_job_v4(job) for job in jobs]
    setup = dict(initializer=pool_setup[0], initargs=pool_setup[1:]) if pool_setup else {}
    with ProcessPoolExecutor(max_workers=workers, **setup) as pool:
        return list(pool.map(run_job_v4, jobs))


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--arms', nargs='+', default=['B'], choices=sorted(cases_v4(6)))
    p.add_argument('--seeds', type=parse_seeds, default=[1])
    p.add_argument('--years', type=int, default=1)
    p.add_argument('--k', type=int, default=6)
    p.add_argument('--drag-profile', default='90d', choices=sorted(DRAG_PROFILES))
    p.add_argument('--phase', default='validation', choices=PHASES)
    p.add_argument('--workers', type=int, default=1)
    p.add_argument('--fast', action='store_true')
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args(argv)
    for path in run_campaign(a.arms, a.seeds, a.years, a.k, a.fast, a.out,
                             drag_profile=a.drag_profile, phase=a.phase, workers=a.workers):
        report = load_record(path)['report']
        print(path, report['status'], report['simulated_years'], report['final_alive'],
              report['secondary_collisions'])


if __name__ == '__main__':
    main()
