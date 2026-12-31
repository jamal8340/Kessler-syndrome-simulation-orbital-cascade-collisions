"""Historical TLEs: event geometry, ballistic parameters, observed delta-v, lifetime check.

Reads the non-sealed files of tools/fetch_spacetrack.ps1. Per-object results and the
scenarios built from parent TLEs go to ``cache`` (local only, not to be committed).

    python -I -c <wrapper> tools/tle_analysis.py satcat tle_dir cache output
"""
import argparse
import csv
from datetime import datetime, timedelta, timezone
import json
from pathlib import Path

import numpy as np
from sgp4.api import Satrec, jday

import historical_orbits as ho
from cohort_orbits import EPOCH, propagate
from cohort_score import save
from kessler_sim import drag, load_scenario, orbits
from kessler_sim.scenario import resolve

DAY = drag.DAY
EVENTS = {   # published instant of each event, UTC
    'iridium_cosmos_2009': datetime(2009, 2, 10, 16, 55, 59, 806000, tzinfo=timezone.utc),
    'fengyun_1c_2007': datetime(2007, 1, 11, 22, 26, 10, tzinfo=timezone.utc),
    'cosmos_1408_2021': datetime(2021, 11, 15, 2, 50, tzinfo=timezone.utc),
}
CLOUDS = {   # stem of the query files: parent, event, SATCAT name
    'iridium': (24946, 'iridium_cosmos_2009', 'IRIDIUM 33 DEB'),
    'cosmos2251': (22675, 'iridium_cosmos_2009', 'COSMOS 2251 DEB'),
    'fengyun': (25730, 'fengyun_1c_2007', 'FENGYUN 1C DEB'),
    'cosmos1408': (13552, 'cosmos_1408_2021', 'COSMOS 1408 DEB'),
}
ATMOSPHERES = {'base': {}, 'improved': dict(corotation=True, ap='series')}
FIRST = 10          # element sets that define the initial orbit


def julian(when):
    return sum(jday(when.year, when.month, when.day, when.hour, when.minute,
                    when.second + when.microsecond / 1e6))


def read_sets(folder):
    """{id: (Satrec list, array of jd, a, e, i)} from all files that are not sealed."""
    found = {}
    for path in sorted(Path(folder).glob('*.tle')):
        if path.name.startswith('sealed'):
            continue
        lines = path.read_text(encoding='utf-8').splitlines()
        for first, second in zip(lines, lines[1:]):
            if first.startswith('1 ') and second.startswith('2 '):
                s = Satrec.twoline2rv(first, second)
                found.setdefault(s.satnum, {})[s.jdsatepoch + s.jdsatepochF] = s
    out = {}
    for oid, by_epoch in found.items():
        jd = np.array(sorted(by_epoch))
        sats = [by_epoch[t] for t in jd]
        table = np.column_stack((jd, [(orbits.MU / (s.no_kozai / 60) ** 2) ** (1 / 3) for s in sats],
                                 [s.ecco for s in sats], np.degrees([s.inclo for s in sats])))
        out[oid] = sats, table
    return out


def sgp4_state(sat, jd):
    error, r, v = sat.sgp4(np.floor(jd - .5) + .5, jd - np.floor(jd - .5) - .5)
    if error:
        raise ValueError(f'SGP4 error {error} for object {sat.satnum}')
    return np.array(r), np.array(v)


def rtn(r, v):
    radial = r / np.linalg.norm(r)
    normal = np.cross(r, v)
    normal /= np.linalg.norm(normal)
    return np.array([radial, np.cross(normal, radial), normal])


# -- geometry and scenarios ------------------------------------------------------
def parent_record(sets, pid, jd_event):
    sats, table = sets[pid]
    before = np.flatnonzero(table[:, 0] < jd_event)
    if not len(before):
        raise ValueError(f'no element set of {pid} before the event')
    last = before[-1]
    r, v = sgp4_state(sats[last], jd_event)
    frame = rtn(r, v)
    node = np.cross([0, 0, 1], frame[2])
    # spread of the earlier sets, propagated to the same instant: a lower bound of the error
    recent = [k for k in before[:-1] if jd_event - table[k, 0] <= 5][-10:]
    spread = np.array([frame @ (sgp4_state(sats[k], jd_event)[0] - r) for k in recent])
    return dict(id=pid, r=r, v=v, a=table[last, 1], e=table[last, 2], i=table[last, 3],
                age_d=jd_event - table[last, 0], sets_used=len(recent),
                sigma_rtn=np.sqrt(np.mean(spread**2, axis=0)) if len(recent) else np.full(3, np.nan),
                cos_u=float(r @ node / np.linalg.norm(r) / np.linalg.norm(node)), sat=sats[last])


def scenario(name, parents):
    """Experimental scenario with the parents' SGP4 states at the event (TEME)."""
    when = EVENTS[name]
    base = (ho.specification(name) if name == 'cosmos_1408_2021'
            else json.loads(resolve(name).read_text(encoding='utf-8')))
    t = base['breakups'][0]['t_s']
    target = parents[0]
    old = load_scenario(name if name != 'cosmos_1408_2021' else 'cosmos_1408_2021_odqn')
    interceptor = [o for o in base['objects'] if o['id'] >= 900000]
    if name == 'fengyun_1c_2007':   # keep the interceptor velocity relative to the target (RTN)
        rows = [old.table.row(o['id']) for o in (base['objects'][0], interceptor[0])]
        r, v = old.table.states(t, rows)
        relative = rtn(r[0], v[0]) @ (v[1] - v[0])
        interceptor[0]['state'] = dict(r_km=target['r'].tolist(),
                                       v_kms=(target['v'] + rtn(target['r'], target['v']).T @ relative).tolist())
    if name == 'cosmos_1408_2021':
        up = target['r'] / np.linalg.norm(target['r'])
        east = np.cross([0., 0., 1.], up)
        east /= np.linalg.norm(east)
        interceptor[0]['state'] = dict(r_km=target['r'].tolist(), v_kms=(1.5 * up + .4 * east).tolist())
    by_id = {p['id']: p for p in parents}
    for obj in base['objects']:
        if obj['id'] in by_id:
            obj.pop('elements', None)
            obj['state'] = dict(r_km=by_id[obj['id']]['r'].tolist(), v_kms=by_id[obj['id']]['v'].tolist())
            obj['t_ref_s'] = t
    for obj in base['objects']:
        if obj['id'] == 25730:
            obj['mass_kg'] = 958.    # GCAT (ODQN 11(2): 960 kg); the idealised scenario has 880
    base.update(catalogue=False,
                epoch_utc=(when - timedelta(seconds=t)).isoformat().replace('+00:00', 'Z'),
                name=name + '_tle', description='EXPERIMENTAL, parent states from historical '
                'TLEs (Space-Track data, do not redistribute).')
    return ho.with_v3(base)


def geometry(name, parents):
    row = dict(event=name, tle_age_days=' / '.join(f"{p['age_d']:.2f}" for p in parents),
               altitude_km=np.linalg.norm(parents[0]['r']) - orbits.R_EQ,
               sigma_R_T_N_km=' / '.join(' '.join(f'{x:.2f}' for x in p['sigma_rtn']) for p in parents),
               cos_u=' / '.join(f"{p['cos_u']:.2f}" for p in parents),
               miss_km='', tca_offset_s='', tca_miss_km='', v_rel_kms='', angle_deg='')
    if len(parents) == 2:
        a, b = parents
        offsets = np.arange(-30, 30.0001, .01)
        jd = julian(EVENTS[name]) + offsets / DAY
        miss = [np.linalg.norm(sgp4_state(a['sat'], x)[0] - sgp4_state(b['sat'], x)[0]) for x in jd]
        k = int(np.argmin(miss))
        cos = a['v'] @ b['v'] / np.linalg.norm(a['v']) / np.linalg.norm(b['v'])
        row.update(miss_km=np.linalg.norm(a['r'] - b['r']), tca_offset_s=offsets[k], tca_miss_km=miss[k],
                   v_rel_kms=np.linalg.norm(a['v'] - b['v']), angle_deg=np.degrees(np.arccos(cos)))
    return row


# -- ballistic parameter ---------------------------------------------------------
def robust_line(x, y, rounds=15):
    """Huber-weighted least squares y = c0 + c1*x."""
    weight = np.ones_like(y)
    design = np.column_stack((np.ones_like(x), x))
    for _ in range(rounds):
        coef = np.linalg.lstsq(design * np.sqrt(weight)[:, None], y * np.sqrt(weight), rcond=None)[0]
        residual = y - design @ coef
        scale = max(1.4826 * np.median(np.abs(residual)), 1e-4)
        weight = np.minimum(1., 1.345 * scale / np.maximum(np.abs(residual), 1e-12))
    return coef, residual, weight


def decay_integral(table, jd_event, options):
    """C(t): change of a [km] per unit A/M from the event, along the observed orbit."""
    cfg = drag.DragConfig(solar_cycle='observed', epoch_jd=jd_event, **options)
    t = (table[:, 0] - jd_event) * DAY
    rate, _ = drag.decay_rates(table[:, 1], np.clip(table[:, 2], 0, .99), 1.0, cfg, t,
                               np.radians(table[:, 3]))
    return rate[0] * t[0] + np.r_[0., np.cumsum((rate[1:] + rate[:-1]) / 2 * np.diff(t))]


def fit_ballistic(table, jd_event, options, rng, min_days=60.):
    """Effective A/M (Cd = 2.2) of one object and its uncertainty; flags weak decay."""
    jd, a = table[:, 0], table[:, 1]
    first = slice(0, FIRST)
    out = dict(am=np.nan, am_se=np.nan, half1=np.nan, half2=np.nan, rms_km=np.nan, usable=False,
               a_event=float(np.median(a[first])))
    if len(jd) < FIRST or jd[-1] - jd[0] < min_days:
        return out
    c = decay_integral(table, jd_event, options)
    (_, am), residual, weight = robust_line(c, a)
    block = ((jd - jd[0]) // 30).astype(int)
    groups = [np.flatnonzero(block == b) for b in np.unique(block)]
    draws = []
    for _ in range(60):
        pick = np.concatenate([groups[k] for k in rng.integers(0, len(groups), len(groups))])
        w = np.sqrt(weight[pick])
        design = np.column_stack((np.ones(len(pick)), c[pick])) * w[:, None]
        draws.append(np.linalg.lstsq(design, a[pick] * w, rcond=None)[0][1])
    half = jd < (jd[0] + jd[-1]) / 2
    for name, part in (('half1', half), ('half2', ~half)):
        if part.sum() >= 5:
            out[name] = robust_line(c[part], a[part])[0][1]
    se = float(np.std(draws))
    out.update(am=float(am), am_se=se, rms_km=float(np.sqrt(np.mean(residual**2))),
               usable=bool(am > 0 and am > 3 * se))
    if out['usable']:
        out['a_event'] = float(np.median(a[first] - am * c[first]))
    return out


def slope_fit(am, dv, sigma_log_am, rng):
    """Slope of log10|dv| on log10 A/M, raw and corrected for noise in A/M."""
    x, y = np.log10(am), np.log10(np.maximum(np.abs(dv), .1))
    values = []
    for k in [np.arange(len(x))] + list(rng.integers(0, len(x), (1000, len(x)))):
        var = np.var(x[k], ddof=1)
        raw = np.cov(x[k], y[k])[0, 1] / var
        values.append((raw, raw * var / max(var - np.mean(sigma_log_am[k]**2), .25 * var)))
    values = np.array(values)
    low, high = np.percentile(values[1:], [2.5, 97.5], axis=0)
    return dict(n=len(x), slope=values[0, 0], low=low[0], high=high[0],
                corrected=values[0, 1], corrected_low=low[1], corrected_high=high[1])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('satcat', 'tle', 'cache', 'output'):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    args.output.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(3)
    sets = read_sets(args.tle)
    with open(args.satcat, encoding='utf-8-sig') as f:
        catalog = list(csv.DictReader(f))
    decay_jd = {int(r['NORAD_CAT_ID']): julian(datetime.fromisoformat(r['DECAY_DATE']))
                for r in catalog if r['DECAY_DATE']}
    queries = dict(line.split('\t') for line in
                   (ho.SCENARIO_DIR.parents[2] / 'docs/validation_v3/spacetrack/queries.tsv')
                   .read_text(encoding='utf-8').splitlines())

    parents, rows = {}, []
    for name, when in EVENTS.items():
        ids = [pid for pid, event, _ in CLOUDS.values() if event == name]
        parents[name] = [parent_record(sets, pid, julian(when)) for pid in ids]
        rows.append(geometry(name, parents[name]))
        (args.cache / f'{name}.json').write_text(json.dumps(scenario(name, parents[name]), indent=1))
    save(args.output / 'geometry.csv', rows)

    ballistic, slopes, survival, sample = [], [], [], []
    for stem, (pid, event, sat_name) in CLOUDS.items():
        jd_event = julian(EVENTS[event])
        parent = next(p for p in parents[event] if p['id'] == pid)
        asked = [int(x) for key, url in queries.items() if key.startswith(stem + '_b') and key.endswith('_y1')
                 for x in url.split('/NORAD_CAT_ID/')[1].split('/')[0].split(',')]
        objects = []
        for oid in asked:
            if oid in sets:
                table = sets[oid][1]
                table = table[(table[:, 0] > jd_event) & (table[:, 0] <= jd_event + 366)]
                if len(table):
                    objects.append((oid, table))
        total = sum(r['OBJECT_NAME'] == sat_name for r in catalog)
        sample.append(dict(cloud=stem, asked=len(asked), with_tle=len(objects), satcat_total=total,
                           catalogued_in_year1=total * len(objects) / len(asked),
                           missing_but_still_in_orbit=sum(o not in sets and o not in decay_jd for o in asked)))
        fits = {atm: [fit_ballistic(t, jd_event, opt, rng) for _, t in objects]
                for atm, opt in ATMOSPHERES.items()}
        for atm, fit in fits.items():
            am = np.array([f['am'] for f in fit])
            good = np.array([f['usable'] for f in fit])
            halves = np.array([(f['half1'], f['half2']) for f in fit])[good]
            halves = halves[np.all(halves > 0, axis=1)]
            scatter = 1.4826 * np.median(np.abs(np.diff(np.log10(halves), axis=1)
                                                - np.median(np.diff(np.log10(halves), axis=1))))
            sigma = np.hypot(scatter / 2, np.array([f['am_se'] for f in fit]) / np.abs(am) / np.log(10))
            a_event = np.array([f['a_event'] for f in fit])
            inc = np.array([np.median(t[:FIRST, 3]) for _, t in objects])
            ecc = np.array([np.median(t[:FIRST, 2]) for _, t in objects])
            speed = np.linalg.norm(parent['v']) * 1000
            dv_t = (a_event - parent['a']) * speed / (2 * parent['a'])
            ballistic.append(dict(
                cloud=stem, atmosphere=atm, objects=len(objects), usable=int(good.sum()),
                am_p16=np.percentile(am[good], 16), am_p50=np.median(am[good]),
                am_p84=np.percentile(am[good], 84),
                median_relative_se=np.median(np.array([f['am_se'] for f in fit])[good] / am[good]),
                split_half_scatter_dex=scatter,
                split_half_drift_dex=np.median(np.diff(np.log10(halves), axis=1)),
                residual_rms_km=np.median(np.array([f['rms_km'] for f in fit])[good])))
            slopes.append(dict(cloud=stem, atmosphere=atm,
                               **slope_fit(am[good], dv_t[good], sigma[good], rng)))
            np.savez(args.cache / f'observed_{stem}_{atm}.npz', id=[o for o, _ in objects],
                     da=a_event - parent['a'], di=inc - parent['i'], e=ecc,
                     dates=(np.array([t[0, 0] for _, t in objects]) - EPOCH) * DAY,
                     am=np.where(good, am, np.nan), sigma=np.where(good, sigma, np.nan),
                     am_raw=am, am_se=np.array([f['am_se'] for f in fit]),
                     catalogued=sample[-1]['catalogued_in_year1'])

            # out of sample: fit on year 1, predict who is still up later (SATCAT decay dates)
            keep = [k for k, (o, t) in enumerate(objects)
                    if t[-1, 0] > jd_event + 300 and decay_jd.get(o, np.inf) > t[-1, 0] + 1
                    and np.isfinite(am[k])]
            start = np.array([(objects[k][1][-1, 0] - EPOCH) * DAY for k in keep])
            last = np.array([np.median(objects[k][1][-FIRST:, 1:4], axis=0) for k in keep])
            deaths = propagate(start, last[:, 0], last[:, 1], np.maximum(am[keep], 1e-3), False,
                               inc_deg=last[:, 2], **ATMOSPHERES[atm])
            real = np.array([(decay_jd.get(objects[k][0], np.inf) - EPOCH) * DAY for k in keep])
            stamps = dict(plus2y=(jd_event + 730.5 - EPOCH) * DAY, plus4y=(jd_event + 1461 - EPOCH) * DAY,
                          y2026=(julian(datetime(2026, 1, 1)) - EPOCH) * DAY)
            for label, when in stamps.items():
                if when > (julian(datetime(2026, 12, 1)) - EPOCH) * DAY or (stem == 'cosmos1408' and label == 'plus4y'):
                    continue
                survival.append(dict(cloud=stem, atmosphere=atm, date=label, objects=len(keep),
                                     observed_alive=int((real > when).sum()),
                                     predicted_alive=int((deaths > when).sum()),
                                     wrong_fate=int(((real > when) != (deaths > when)).sum())))
        print(stem, len(objects), flush=True)
    for name, table in dict(ballistic=ballistic, slopes=slopes, survival=survival, sample=sample).items():
        save(args.output / f'{name}.csv', table)


if __name__ == '__main__':
    main()
