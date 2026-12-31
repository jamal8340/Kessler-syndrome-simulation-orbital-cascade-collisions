"""Reconstruct fixed cohorts. The intermediate NPZ is local, never committed."""
import argparse
import csv
from datetime import datetime
import hashlib
import json
from pathlib import Path
import tempfile

import numpy as np
from kessler_sim import drag, fast_drag, orbits, load_scenario
from kessler_sim.scenario import resolve
from validate_historical_modes import variant_spec

SAT = 'https://celestrak.org/pub/satcat.csv'
GCAT = 'https://planet4589.org/space/gcat/tsv/cat/satcat.tsv'
CLOUDS = {'IRIDIUM 33': 24946, 'COSMOS 2251': 22675, 'FENGYUN 1C': 25730}
GRID = np.geomspace(.0001, 10., 41)
BASE = np.datetime64('2006-01-01')
EPOCH = float(BASE.astype(int)) + 2440587.5
DAY = drag.DAY
YEARS = np.arange(2013, 2027)


def seconds(day):
    return float((np.datetime64(day, 'D') - BASE).astype(int)) * DAY


DATES = np.array([seconds(f'{year}-01-01') for year in YEARS])


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_cohorts(satcat, gcat, clouds=CLOUDS, cutoff=39000, year=2013):
    members = {cloud: [] for cloud in clouds}
    with open(satcat, encoding='utf-8-sig') as f:
        sat = {int(r['NORAD_CAT_ID']): r for r in csv.DictReader(f)
               if r['OBJECT_NAME'] in {n+' DEB' for n in clouds}
               and int(r['NORAD_CAT_ID']) <= cutoff and (r['DECAY_DATE'] or '9999') >= str(year)}
    with open(gcat, encoding='utf-8-sig') as f:
        for r in csv.DictReader(f, delimiter='\t'):
            key = (r['Satcat'] or '').strip()
            if not key.isdigit() or int(key) not in sat:
                continue
            obj = sat.pop(int(key))
            d = datetime.strptime(r['ODate'].strip(), '%Y %b %d').date()
            if d.year >= year:
                continue
            hp, ha = float(r['Perigee']), float(r['Apogee'])
            if not 150 < hp <= ha < 10000:
                raise ValueError(f'check GCAT orbit {key}')
            a = orbits.R_EQ + (hp + ha)/2
            end = seconds(obj['DECAY_DATE']) if obj['DECAY_DATE'] else np.inf
            members[obj['OBJECT_NAME'][:-4]].append((seconds(d), a, (ha-hp)/(2*a), end))
    if sat or any(not v for v in members.values()):
        raise ValueError('incomplete GCAT match or missing cloud')
    return {k: np.array(v).T for k, v in members.items()}


def solar(repeat, table=drag.observed_table):
    jd, obs = table()
    if repeat:
        # Past-only scenario. Even the last day of the 81-day centred window
        # must precede the origin. Replay 11 Julian years with interpolation.
        safe = jd + 40 < EPOCH + seconds('2020-01-01')/DAY
        past = jd[~safe] - 11 * 365.25
        if not (jd[0] <= past.min() <= past.max() <= jd[safe][-1]):
            raise ValueError('outside historical training interval')
        obs = obs.copy()
        obs[~safe] = np.interp(past, jd[safe], obs[safe])
    return jd, obs


def native_model(repeat, step_days=30, **drag_options):
    """Tables of the native integrator with daily historical F10.7."""
    cfg = drag.DragConfig(solar_cycle='nominal', epoch_jd=EPOCH, max_step_s=step_days*DAY,
                          **drag_options)
    base, n = fast_drag.parameters(cfg)
    jd, obs = solar(repeat)
    # Replace forecast block with daily history. The guard prevents periodic wrap.
    return cfg, jd, np.r_[base[:-2*n], drag.decimal_year(jd), obs]


def native_extension(cfg, repeat):
    """Opt-in physics with historical Ap (same replay rule as F10.7)."""
    if cfg.ap == 'series':
        series = solar(repeat, drag.observed_ap_table)[1]
    else:
        series = None if cfg.ap is None else np.full(len(drag.observed_table()[0]), float(cfg.ap))
    return fast_drag.extension(cfg, series)


def propagate(start, axis, ecc, am, repeat, step_days=30, inc_deg=None, **drag_options):
    """Same forward integrator as the study. Only a,e affect reentry times.

    inc_deg is needed with corotation=True.
    """
    cfg, jd, params = native_model(repeat, step_days, **drag_options)
    until = DATES[-1]
    if (np.min(start)/DAY + EPOCH < jd[0] or
            (until+cfg.max_step_s/2)/DAY + EPOCH > jd[-1]):
        raise ValueError('outside solar coverage')
    start, axis, ecc, am = np.broadcast_arrays(start, axis, ecc, am)
    if not (np.all(np.isfinite(start+axis+ecc+am)) and np.all(am > 0) and
            np.all((ecc >= 0) & (ecc < 1)) and np.all(axis > 0)):
        raise ValueError('invalid orbit or ballistic input')
    rows = np.zeros((start.size, drag.WIDTH))
    rows[:, drag.START] = rows[:, drag.END] = start.ravel()
    rows[:, drag.A], rows[:, drag.E] = axis.ravel(), ecc.ravel()
    if cfg.corotation:
        if inc_deg is None:
            raise ValueError('a co-rotating atmosphere needs inc_deg')
        rows[:, drag.I] = np.radians(np.broadcast_to(inc_deg, start.shape)).ravel()
    deaths = np.full(start.size, np.inf)
    if fast_drag.run(len(rows), rows, am.ravel().copy(), until, deaths, params, len(jd),
                     native_extension(cfg, repeat)):
        raise ArithmeticError('integration failure')
    return deaths.reshape(start.shape)


def synthetic(seeds, mode):
    """Orbits and actual A/M from the two simulated breakups, before drag."""
    groups = {c: [] for c in CLOUDS}
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)/'cloud.json'
        for name in ('iridium_cosmos_2009', 'fengyun_1c_2007'):
            base = json.loads(resolve(name).read_text())
            for seed in range(1, seeds+1):
                spec = variant_spec(base, name, 'parental_remnants', seed)
                if mode == 'v2':
                    spec.update(am_model='parental_v2', max_proxy_fraction=.5)
                path.write_text(json.dumps(spec))
                sim = load_scenario(path)
                tb, ev = sim.table, sim.events[0]
                for cloud, pid in CLOUDS.items():
                    ids = ev.fragment_ids[ev.fragment_origin_ids == pid]
                    if not len(ids):
                        continue
                    idx = np.array([tb.row(i) for i in ids])
                    start = (sim.epoch_jd - EPOCH)*DAY + ev.t
                    groups[cloud].append(np.array([np.full(len(ids), start),
                        tb.elements.a[idx], tb.elements.e[idx], tb.am_m2_per_kg[idx],
                        np.full(len(ids), seed)]))
    return {c: np.hstack(v) for c, v in groups.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('satcat', type=Path)
    parser.add_argument('gcat', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--seeds', type=int, default=10)
    parser.add_argument('--step', type=float, default=30)
    args = parser.parse_args()
    args.output.parent.mkdir(exist_ok=True, parents=True)
    data = dict(seeds=args.seeds, step=args.step, grid=GRID, years=YEARS,
                sat=digest(args.satcat), gcat=digest(args.gcat), solar=digest(drag.OBS_FILE))
    cohorts = read_cohorts(args.satcat, args.gcat)
    for c, (t, a, e, decay) in cohorts.items():
        print(c, len(t), flush=True)
        data[c] = decay
        for repeat in (True, False):
            data[f'{c}_{repeat}'] = propagate(t[:, None], a[:, None], e[:, None],
                                             GRID, repeat, args.step)
    for mode in ('v2', 'original'):
        for c, (t, a, e, am, seed) in synthetic(args.seeds, mode).items():
            print(c, mode, len(t), flush=True)
            data[f'{c}_{mode}_seed'] = seed
            for repeat in (True, False):
                data[f'{c}_{mode}_{repeat}'] = propagate(t, a, e, am, repeat, args.step)
    np.savez_compressed(args.output, **data)


if __name__ == '__main__':
    main()
