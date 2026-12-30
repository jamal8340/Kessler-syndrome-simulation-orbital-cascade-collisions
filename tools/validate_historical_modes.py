"""F10.1: compare immediate breakup clouds with late-epoch TLE survivors.

This is a distributional diagnostic, not an epoch-matched validation.
No tuning, drag evolution, catalogue downloads, or production changes.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
from kessler_sim.scenario import load_scenario, resolve
from kessler_sim.validation import VALIDATIONS, TLE_DIR, load_real_debris, simulated_debris

MODES = {
    'legacy': ('legacy', False),
    'legacy_remnants': ('legacy', True),
    'parental': ('parental', False),
    'parental_remnants': ('parental', True),
}
FIELDS = ('inclination_deg', 'perigee_km', 'apogee_km', 'period_min')


def distances(a, b):
    """Exact empirical two-sample KS and 1-Wasserstein distances (no scipy)."""
    a, b = np.sort(np.asarray(a, float)), np.sort(np.asarray(b, float))
    if not len(a) or not len(b):
        return {'ks': None, 'wasserstein': None}
    if not np.all(np.isfinite(a)) or not np.all(np.isfinite(b)):
        raise ValueError('nonfinite orbital sample')
    x = np.unique(np.concatenate([a, b]))
    d = np.abs(np.searchsorted(a, x, side='right') / len(a)
               - np.searchsorted(b, x, side='right') / len(b))
    return {'ks': float(d.max()), 'wasserstein': float(np.sum(d[:-1] * np.diff(x)))}


def stats(x):
    x = np.array([v for v in x if v is not None], float)
    if not x.size:
        return {'n': 0, 'mean': None, 'p05': None, 'median': None, 'p95': None}
    q = np.percentile(x, [5, 50, 95])
    return dict(n=int(x.size), mean=float(x.mean()), p05=float(q[0]),
                median=float(q[1]), p95=float(q[2]))


def compare_population(simulated, real):
    out = {'count': simulated.count}
    for key in FIELDS:
        a, b = getattr(simulated, key), getattr(real, key)
        d = distances(a, b)
        out[key + '_ks'] = d['ks']
        out[key + '_wasserstein'] = d['wasserstein']
        out[key + '_median_difference'] = float(np.median(a) - np.median(b)) if len(a) and len(b) else None
    return out


def aggregate(rows):
    return {k: stats([r[k] for r in rows]) for k in rows[0]}


def variant_spec(base, name, mode, seed):
    # Copy to preserve source inputs. Interceptor type is a sensitivity assumption,
    # not a verified breakup classification for the actual kill vehicle.
    spec = json.loads(json.dumps(base))
    am, remnants = MODES[mode]
    spec.update(seed=seed, am_model=am, track_residual_remnants=remnants)
    for obj in spec['objects']:
        obj['am_parent_type'] = 'RB' if name == 'fengyun_1c_2007' and obj['id'] == 900001 else 'SC'
    return spec


def event_metrics(event):
    d = event.delta_v_diagnostics
    proxy = d['residual_remnants']
    if not event.catastrophic:
        raise ValueError('historical scenario expected to be catastrophic')
    total = event.mass_a_kg + event.mass_b_kg
    error = abs(event.tracked_mass_kg + event.untracked_mass_kg + event.lost_mass_kg - total)
    energy = event.cm_energy_after_j / event.cm_energy_before_j
    return dict(count=event.n_fragments, reentered=event.reentered_count,
                escaped=event.escaped_count, tracked_mass_kg=event.tracked_mass_kg,
                lost_mass_kg=event.lost_mass_kg, untracked_mass_kg=event.untracked_mass_kg,
                proxy_created=proxy['created_count'], proxy_retained=len(proxy['retained_ids']),
                proxy_retained_mass_kg=proxy['retained_mass_kg'],
                mass_error_kg=error, momentum_error_kg_kms=event.cm_momentum_error_kg_kms,
                cm_energy_fraction=energy, cloud_bulk_scale=event.cloud_bulk_scale,
                cloud_cm_cap_scale=d['cloud_cm_frame_cap_scale'],
                cap_applied=int(d['hypervelocity_cap_applied']),
                cap_violation=int(d['hypervelocity_cap_violation']),
                invariant_violation=int(error > 1e-8 * max(1., total) or energy > 1.+1e-10
                                        or event.cm_momentum_error_kg_kms > 1e-8
                                        or d['hypervelocity_cap_violation']))


def run_case(name, seeds, seed_start, tle_dir, modes=MODES):
    path = resolve(name)
    base = json.loads(path.read_text(encoding='utf-8'))
    real, sources = {}, {}
    for pid, label, fname in VALIDATIONS[name]['parents']:
        tle_path = Path(tle_dir) / fname
        p = load_real_debris(tle_path)
        real[pid] = p
        sources[str(pid)] = dict(label=label, file=fname, count=p.count, epoch=p.epoch,
                                 sha256=hashlib.sha256(tle_path.read_bytes()).hexdigest(),
                                 median={k: float(np.median(getattr(p,k))) for k in FIELDS})
    output = dict(scenario=name, scenario_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                  real_survivors=sources, modes={})
    with tempfile.TemporaryDirectory() as td:
        spec_path = Path(td) / 'scenario.json'
        for mode in modes:
            events, parents, rows = [], {pid: [] for pid in real}, []
            for seed in range(seed_start, seed_start + seeds):
                spec = variant_spec(base, name, mode, seed)
                spec_path.write_text(json.dumps(spec), encoding='utf-8')
                sim = load_scenario(spec_path)
                event = sim.events[0]
                m = event_metrics(event)
                events.append(m)
                per_parent = {}
                for pid, p in real.items():
                    s = simulated_debris(sim, event, pid)
                    cmp = compare_population(s,p)
                    parents[pid].append(cmp)
                    per_parent[str(pid)] = cmp
                rows.append(dict(seed=seed, event=m, parents=per_parent,
                                 effective_am_model=event.delta_v_diagnostics['am_model_effective']))
            output['modes'][mode] = dict(event=aggregate(events), parents={str(pid): aggregate(r) for pid,r in parents.items()},
                                         invariant_violations=sum(r['invariant_violation'] for r in events), per_seed=rows)
    return output


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--seeds', type=int, default=100)
    p.add_argument('--seed-start', type=int, default=0)
    p.add_argument('--scenario', choices=['all', *VALIDATIONS], default='all')
    p.add_argument('--tle-dir', type=Path, default=TLE_DIR)
    p.add_argument('--output', type=Path, default=ROOT / 'results/f10_1_historical_modes.json')
    args = p.parse_args()
    if args.seeds <= 0 or args.seed_start < 0:
        p.error('seeds must be positive and seed-start nonnegative')
    names = list(VALIDATIONS) if args.scenario == 'all' else [args.scenario]
    report = dict(scope='Immediate post-breakup versus surviving TLE population; unequal epochs. No drag evolution. No causal inference or model tuning.',
                  seeds=args.seeds, seed_start=args.seed_start, numpy_version=np.__version__,
                  source_sha256={str(f.relative_to(ROOT)): hashlib.sha256(f.read_bytes()).hexdigest()
                                 for f in [ROOT/'src/collision_physics/fragmentation.py', ROOT/'src/kessler_sim/breakup.py', ROOT/'src/kessler_sim/residual_remnants.py']},
                  assumptions=['Fengyun interceptor RB is hypothetical; its mass and trajectory are approximate.',
                               'Same seed numbers do not guarantee identical random draws across models.',
                               'KS and Wasserstein describe differences only, not a significance test.',
                               'Real TLEs are mean elements at their own epochs; initial simulated elements differ in convention and epoch.',
                               'Only historical target debris is compared for Fengyun.'],
                  cases=[run_case(n,args.seeds,args.seed_start,args.tle_dir) for n in names])
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    for case in report['cases']:
        print(case['scenario'])
        for mode,r in case['modes'].items():
            print(f"  {mode:20s} count={r['event']['count']['mean']:.2f} untracked={r['event']['untracked_mass_kg']['mean']:.2f} kg violations={r['invariant_violations']}")
    print(args.output)
    if any(r['invariant_violations'] for c in report['cases'] for r in c['modes'].values()):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
