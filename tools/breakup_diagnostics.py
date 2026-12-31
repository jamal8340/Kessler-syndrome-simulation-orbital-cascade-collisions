"""Compare the breakup generator with early catalogue orbits. No engine physics is changed.

Variants named cf_* replace engine functions inside this process only, to measure
the effect of one constraint. Some of them break energy or momentum conservation
on purpose and are not candidate models.

Single threaded. Each (variant, seed) is cached, so an interrupted run resumes.
"""
import argparse
from contextlib import contextmanager
import csv
from datetime import datetime
import json
from pathlib import Path
import tempfile

import numpy as np
from scipy.stats import ks_2samp, spearmanr

from collision_physics import fragmentation as fr
from kessler_sim import breakup, drag, fast_drag, load_scenario, orbits
from kessler_sim.scenario import resolve
from cohort_orbits import CLOUDS, DATES, EPOCH, YEARS, native_model, propagate, read_cohorts
from cohort_score import ORIGIN, counts, save
from validate_historical_modes import variant_spec
import historical_orbits

DAY = drag.DAY
SCENARIOS = ('iridium_cosmos_2009', 'fengyun_1c_2007')
WINDOW_DAYS = 365
VARIANTS = ('legacy', 'v1', 'v2', 'v3', 'cf_no_contraction', 'cf_no_centering', 'cf_pure_sbm',
            'cf_no_proxy', 'cf_dv_x0.75', 'cf_dv_x0.5',
            # published parent orbits (historical_orbits.py); nu = true anomaly at the event
            'v2_orbit', 'v3_orbit', 'v3_orbit_nu0', 'v3_orbit_nu180', 'v3_orbit_nu270')
ORBIT_KEYS = ('perigee', 'apogee', 'a', 'e', 'i')


def second(date):
    return float((np.datetime64(date, 'D') - np.datetime64('2006-01-01')).astype(int)) * DAY


# -- catalogue ----------------------------------------------------------------
def read_real(satcat, gcat):
    """All DEB with NORAD <= 39000, including those already decayed (no survival filter)."""
    names = {c + ' DEB': c for c in CLOUDS}
    with open(satcat, encoding='utf-8-sig') as f:
        rows = {int(r['NORAD_CAT_ID']): r for r in csv.DictReader(f)}
    wanted = {k: r for k, r in rows.items() if r['OBJECT_NAME'] in names and k <= 39000}
    out = {c: [] for c in CLOUDS}
    parents = {}
    with open(gcat, encoding='utf-8-sig') as f:
        for r in csv.DictReader(f, delimiter='\t'):
            key = (r['Satcat'] or '').strip()
            if not key.isdigit():
                continue
            key = int(key)
            is_parent = key in CLOUDS.values()
            if not is_parent and key not in wanted:
                continue
            try:
                date = datetime.strptime(' '.join(r['ODate'].split()[:3]), '%Y %b %d').date()
                hp, ha, inc = float(r['Perigee']), float(r['Apogee']), float(r['Inc'])
            except ValueError:
                continue
            if is_parent:
                parents[key] = dict(a=orbits.R_EQ + (hp + ha) / 2, i=inc)
                continue
            sat = wanted[key]
            out[names[sat['OBJECT_NAME']]].append((
                second(date.isoformat()), hp, ha, inc,
                second(sat['DECAY_DATE']) if sat['DECAY_DATE'] else np.inf,
                float(sat['RCS']) if sat['RCS'].strip() else np.nan))
    return {c: np.array(v).T for c, v in out.items()}, parents


# -- generator variants -------------------------------------------------------
def _cloud_velocities_uncentred(masses, kicks, owner, parent_masses, parent_velocities, v_cm,
                                energy_cm, max_cm_delta_v_kms=None, return_cap_scale=False):
    budget = energy_cm * (1 - 1e-12)
    energy = .5e6 * np.sum(masses * np.sum(kicks**2, axis=1))
    bulk = parent_velocities - v_cm
    bulk_energy = .5e6 * np.sum(parent_masses * np.sum(bulk**2, axis=1))
    scale = min(1., np.sqrt(max(0., budget - energy) / bulk_energy))
    centres = v_cm + scale * bulk
    return centres[owner] + kicks, centres, float(scale), 1.


@contextmanager
def patched(variant):
    cloud, centre = breakup._cloud_velocities, fr._mass_centre_delta_v
    sample = fr.sample_delta_v_kms

    def unlimited(*args, **kwargs):
        return cloud(*args[:6], 1e30, **kwargs)

    def uncentred_unlimited(*args, **kwargs):
        return _cloud_velocities_uncentred(*args[:6], 1e30, **kwargs)

    try:
        if variant == 'cf_no_contraction':
            breakup._cloud_velocities = unlimited
        elif variant in ('cf_no_centering', 'cf_pure_sbm'):
            breakup._cloud_velocities = (_cloud_velocities_uncentred
                                         if variant == 'cf_no_centering' else uncentred_unlimited)
            fr._mass_centre_delta_v = lambda dv, mass: np.asarray(dv, float).copy()
        elif variant.startswith('cf_dv_x'):
            # Same random draws, every sampled kick speed scaled by one factor.
            factor = float(variant.removeprefix('cf_dv_x'))
            fr.sample_delta_v_kms = lambda chi, rng: factor * sample(chi, rng)
        yield
    finally:
        breakup._cloud_velocities, fr._mass_centre_delta_v = cloud, centre
        fr.sample_delta_v_kms = sample


def specification(variant, name, seed):
    base = json.loads(resolve(name).read_text())
    if '_orbit' in variant:
        variant, _, phase = variant.partition('_orbit')
        base = historical_orbits.specification(name, float(phase[3:]) if phase else 90.)
        base.pop('velocity_cap')
    spec = variant_spec(base, name, 'parental_remnants', seed)
    if variant == 'legacy':
        spec.update(am_model='legacy', track_residual_remnants=False)
    elif variant != 'v1':
        spec.update(am_model='parental_v2', max_proxy_fraction=.5)
        if variant == 'v3':
            spec.update(velocity_cap='per_fragment')
        if variant == 'cf_no_proxy':
            spec.update(track_residual_remnants=False)
    return spec


def rtn(r, v):
    radial = r / np.linalg.norm(r)
    normal = np.cross(r, v)
    normal /= np.linalg.norm(normal)
    return np.array([radial, np.cross(normal, radial), normal])


def generate(variant, seed, tmp):
    """Per-fragment arrays (kept fragments) and per-cloud event audit for one seed."""
    fragments, audit = {}, []
    path = Path(tmp) / 'cloud.json'
    for name in SCENARIOS:
        path.write_text(json.dumps(specification(variant, name, seed)))
        with patched(variant):
            sim = load_scenario(path)
        tb, ev = sim.table, sim.events[0]
        d = ev.delta_v_diagnostics
        for cloud, pid in CLOUDS.items():
            if pid not in (ev.id_a, ev.id_b):
                continue
            side = 0 if pid == ev.id_a else 1
            r, v = tb.states(ev.t, [tb.row(pid)])
            r, v = r[0], v[0]
            frame = rtn(r, v)
            node = np.cross([0, 0, 1], frame[2])
            cos_u = float(r @ node / np.linalg.norm(r) / np.linalg.norm(node))
            pick = np.flatnonzero(ev.fragment_origin_ids == pid)
            ids = ev.fragment_ids[pick]
            idx = np.array([tb.row(i) for i in ids])
            dv = ev.fragment_dv_kms[pick] * 1000
            shift = (ev.untracked_parent_velocity_kms[side] - v) * 1000
            proxy = np.array(['PROXY' in str(n) for n in tb.names[idx]])
            fragments[cloud] = dict(
                a=tb.elements.a[idx], e=tb.elements.e[idx], i=np.degrees(tb.elements.i[idx]),
                am=tb.am_m2_per_kg[idx], lc=ev.fragment_lc_m[pick],
                mass=ev.fragment_mass_kg[pick], proxy=proxy,
                dv=dv @ frame.T, kick=(dv - shift) @ frame.T)
            centre = frame @ shift
            audit.append(dict(
                variant=variant, seed=seed, cloud=cloud, retained=len(pick),
                proxies=int(proxy.sum()), shift_R=centre[0], shift_T=centre[1],
                shift_N=centre[2], shift_norm=np.linalg.norm(shift),
                bulk_scale=ev.cloud_bulk_scale, sbm_energy_scale=d['sbm_energy_scale'],
                cap_applied=int(d['hypervelocity_cap_applied']),
                cloud_cap_scale=d['cloud_cm_frame_cap_scale'],
                cap_kms=d['hypervelocity_cap_kms'] or 0.,
                sampled_max_kick_kms=d['sampled_max_delta_v_before_cap_kms'],
                kick_energy_fraction=d['kick_energy_fraction_of_cm'],
                event_reentered=ev.reentered_count, event_escaped=ev.escaped_count,
                event_rejected=ev.assignment_untracked_count,
                event_untracked_kg=ev.untracked_mass_kg, cos_u=cos_u,
                event_tracked_kg=ev.tracked_mass_kg, event_lost_kg=ev.lost_mass_kg,
                mass_error_kg=abs(ev.tracked_mass_kg + ev.untracked_mass_kg + ev.lost_mass_kg
                                  - ev.mass_a_kg - ev.mass_b_kg),
                momentum_error_kg_kms=ev.cm_momentum_error_kg_kms,
                energy_ratio=ev.cm_energy_after_j / ev.cm_energy_before_j,
                cap_violation=int(d['hypervelocity_cap_violation']),
                fragments_limited=d.get('cloud_cm_frame_fragments_limited', 0),
                parent_a=tb.elements.a[tb.row(pid)],
                parent_i=np.degrees(tb.elements.i[tb.row(pid)]),
                speed=float(np.linalg.norm(v) * 1000),
                t0=(sim.epoch_jd - EPOCH) * DAY + ev.t,
                v_rel_kms=ev.v_rel_kms, separation_km=ev.separation_km,
                event_altitude_km=float(np.linalg.norm(ev.position_km) - orbits.R_EQ)))
    return fragments, audit


def cached_generation(cache, variant, seed):
    path = cache / f'gen_{variant}_{seed}.npz'
    meta = path.with_suffix('.json')
    if meta.exists():
        with np.load(path) as data:
            frags = {}
            for key in data.files:
                cloud, field = key.split('|')
                frags.setdefault(cloud, {})[field] = data[key]
        return frags, json.loads(meta.read_text())
    with tempfile.TemporaryDirectory() as tmp:
        frags, audit = generate(variant, seed, tmp)
    np.savez_compressed(path, **{f'{c}|{k}': v for c, f in frags.items() for k, v in f.items()})
    audit = [{k: (v if isinstance(v, str) else float(v)) for k, v in row.items()} for row in audit]
    meta.write_text(json.dumps(audit))
    return frags, audit


# -- common epoch ---------------------------------------------------------------
def at_dates(t0, a, e, am, dates, bins=20):
    """Mean a, e of every fragment at its sampled catalogue date; dead ones are flagged."""
    _, _, params = native_model(False)
    order = np.argsort(dates, kind='stable')
    out_a, out_e = np.full(len(a), np.nan), np.full(len(a), np.nan)
    for group in np.array_split(order, bins):
        if not len(group):
            continue
        until = float(np.median(dates[group]))
        rows = np.zeros((len(group), drag.WIDTH))
        rows[:, drag.START] = rows[:, drag.END] = t0
        rows[:, drag.A], rows[:, drag.E] = a[group], e[group]
        deaths = np.full(len(group), np.inf)
        if fast_drag._load().advance(len(rows), rows, np.ascontiguousarray(am[group]), until,
                                     deaths, params, int((len(params) - 198) // 2)):
            raise ArithmeticError('integration failure')
        alive = ~np.isfinite(deaths)
        el = drag.segment_elements(rows[alive], until)
        out_a[group[alive]], out_e[group[alive]] = el.a, el.e
    return out_a, out_e


# -- statistics -----------------------------------------------------------------
def robust_sigma(x):
    return float(np.subtract(*np.percentile(x, [84, 16])) / 2) if len(x) else np.nan


def orbit_row(a, e, inc, parent):
    values = dict(perigee=a * (1 - e) - orbits.R_EQ, apogee=a * (1 + e) - orbits.R_EQ,
                  a=a, e=e, i=inc)
    row = {f'{k}_p{q}': np.percentile(v, q) for k, v in values.items() for q in (10, 50, 90)}
    h = parent['a'] - orbits.R_EQ
    row.update(da_median=np.median(a - parent['a']), da_sigma=robust_sigma(a - parent['a']),
               di_median=np.median(inc - parent['i']), di_sigma=robust_sigma(inc - parent['i']),
               perigee_above_parent_pct=100 * np.mean(values['perigee'] > h),
               perigee_below_600_pct=100 * np.mean(values['perigee'] < 600),
               apogee_above_1000_pct=100 * np.mean(values['apogee'] > 1000))
    return row, values


def inferred_dv(orbit_rows, audit):
    """One estimator for catalogue and model: tangential kick from the spread of a,
    normal kick from the spread of inclination (near-circular parent orbit)."""
    rows = []
    for row in orbit_rows:
        meta = next(x for x in audit if x['cloud'] == row['cloud'])
        rows.append(dict(cloud=row['cloud'], source=row['source'],
                         sigma_T_mps=row['da_sigma'] * meta['speed'] / (2 * meta['parent_a']),
                         sigma_N_mps=np.radians(row['di_sigma']) * meta['speed'] / abs(meta['cos_u'])))
    return rows


def rtn_rows(variant, cloud, frags):
    rows = []
    for name in ('dv', 'kick'):
        x = np.concatenate([f[name] for f in frags])
        row = dict(variant=variant, cloud=cloud, vector=name, n=len(x),
                   speed_p50=np.median(np.linalg.norm(x, axis=1)),
                   speed_p90=np.percentile(np.linalg.norm(x, axis=1), 90))
        for k, axis in enumerate('RTN'):
            row.update({f'{axis}_median': np.median(x[:, k]), f'{axis}_sigma': robust_sigma(x[:, k])})
        rows.append(row)
    return rows


def coupling_rows(cloud, pooled):
    """Spearman correlations and medians by A/M quartile (V2, SBM fragments only)."""
    keep = ~pooled['proxy'].astype(bool)
    am, e, a = pooled['am'][keep], pooled['e'][keep], pooled['a'][keep]
    values = dict(log_am=np.log10(am), lc=pooled['lc'][keep], mass=pooled['mass'][keep],
                  kick=np.linalg.norm(pooled['kick'][keep], axis=1),
                  perigee=a * (1 - e) - orbits.R_EQ, apogee=a * (1 + e) - orbits.R_EQ)
    corr = [dict(cloud=cloud, x=x, y=y, spearman=spearmanr(values[x], values[y])[0])
            for x, y in (('log_am', 'lc'), ('log_am', 'mass'), ('log_am', 'kick'),
                         ('lc', 'kick'), ('kick', 'apogee'), ('log_am', 'perigee'),
                         ('log_am', 'apogee'))]
    edges = np.quantile(values['log_am'], [0, .25, .5, .75, 1])
    quart = []
    for k in range(4):
        sel = (values['log_am'] >= edges[k]) & (values['log_am'] <= edges[k + 1])
        quart.append(dict(cloud=cloud, am_quartile=k + 1, am_median=10**np.median(values['log_am'][sel]),
                          lc_median=np.median(values['lc'][sel]),
                          mass_median=np.median(values['mass'][sel]),
                          kick_median=np.median(values['kick'][sel]),
                          perigee_median=np.median(values['perigee'][sel]),
                          apogee_p90=np.percentile(values['apogee'][sel], 90)))
    return corr, quart


def cosmos_1408(args):
    """Forward prediction for the ASAT cloud; its counts are not used to choose anything."""
    cloud, pid, event = 'COSMOS 1408', 13552, second('2021-11-15')
    with open(args.satcat, encoding='utf-8-sig') as f:
        sat = {int(r['NORAD_CAT_ID']): r for r in csv.DictReader(f)
               if r['OBJECT_NAME'] == cloud + ' DEB' and int(r['NORAD_CAT_ID']) <= 50500}
    early = []
    with open(args.gcat, encoding='utf-8-sig') as f:
        for r in csv.DictReader(f, delimiter='\t'):
            key = (r['Satcat'] or '').strip()
            if not key.isdigit() or int(key) not in sat:
                continue
            try:
                date = datetime.strptime(' '.join(r['ODate'].split()[:3]), '%Y %b %d').date()
                hp, ha, inc = float(r['Perigee']), float(r['Apogee']), float(r['Inc'])
            except ValueError:
                continue
            if second(date.isoformat()) <= event + WINDOW_DAYS * DAY:
                early.append((second(date.isoformat()), hp, ha, inc))
    t, hp, ha, inc = np.array(early).T
    a = orbits.R_EQ + (hp + ha) / 2
    hp0, ha0, inc0, _ = historical_orbits.PARENTS[pid]
    parent = dict(a=orbits.R_EQ + (hp0 + ha0) / 2, i=inc0)
    row, real_values = orbit_row(a, (ha - hp) / (2 * a), inc, parent)
    table = [dict(source='catalogue', latitude_argument='', objects=len(a), **row)]
    times = DATES[YEARS >= 2022]
    observed = counts(read_cohorts(args.satcat, args.gcat, [cloud], 50500, 2022)[cloud][3], times)
    life = [dict(source='catalogue', latitude_argument='',
                 **{f'n{y}': float(v) for y, v in zip(YEARS[YEARS >= 2022], observed)})]
    for variant, cap in (('v2_orbit', 'common'), ('v3_orbit', 'per_fragment')):
        for u in (30., 60., 120., 150.):
            parts = []
            for seed in range(1, args.seeds + 1):
                spec = historical_orbits.specification('cosmos_1408_2021', latitude_argument=u)
                spec.update(seed=seed, velocity_cap=cap)
                with tempfile.TemporaryDirectory() as tmp:
                    path = Path(tmp) / 'cloud.json'
                    path.write_text(json.dumps(spec))
                    sim = load_scenario(path)
                tb, ev = sim.table, sim.events[0]
                idx = np.array([tb.row(i) for i, o in zip(ev.fragment_ids, ev.fragment_origin_ids)
                                if o == pid])
                parts.append((tb.elements.a[idx], tb.elements.e[idx],
                              np.degrees(tb.elements.i[idx]), tb.am_m2_per_kg[idx]))
            a0, e0, i0, am = (np.concatenate(x) for x in zip(*parts))
            t0 = (sim.epoch_jd - EPOCH) * DAY + ev.t
            dates = np.random.default_rng(11).choice(t, len(a0))
            a1, e1 = at_dates(t0, a0, e0, am, dates)
            alive = np.isfinite(a1)
            row, values = orbit_row(a1[alive], e1[alive], i0[alive], parent)
            table.append(dict(source=variant, latitude_argument=u,
                              objects=alive.sum() / args.seeds, **row))
            path = args.cache / f'life1408_{variant}_{int(u)}_{args.seeds}.npy'
            if path.exists():
                deaths = np.load(path)
            else:
                deaths = propagate(np.full(len(a0), t0), a0, e0, am, False)
                np.save(path, deaths)
            model = counts(deaths, times)
            model = observed[0] * model / model[0]
            life.append(dict(source=variant, latitude_argument=u,
                             **{f'n{y}': float(v) for y, v in zip(YEARS[YEARS >= 2022], model)}))
            print(cloud, variant, u, flush=True)
    save(args.output / 'cosmos1408_orbits.csv', table)
    save(args.output / 'cosmos1408_lifetime.csv', life)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('satcat', type=Path)
    parser.add_argument('gcat', type=Path)
    parser.add_argument('cache', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--seeds', type=int, default=5)
    parser.add_argument('--variants', nargs='+', choices=VARIANTS, default=list(VARIANTS))
    parser.add_argument('--cosmos1408', action='store_true')
    args = parser.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    args.output.mkdir(parents=True, exist_ok=True)
    if args.cosmos1408:
        cosmos_1408(args)
        return

    real, real_parents = read_real(args.satcat, args.gcat)
    cohorts = read_cohorts(args.satcat, args.gcat)
    events = {c: second('2007-01-11' if c == 'FENGYUN 1C' else '2009-02-10') for c in CLOUDS}
    windows = {c: real[c][0] <= events[c] + WINDOW_DAYS * DAY for c in CLOUDS}
    tables = dict(orbits=[], ks=[], sizes=[], counts=[])
    real_values = {}
    for c in CLOUDS:
        t, hp, ha, inc, decay, rcs = real[c]
        a = orbits.R_EQ + (hp + ha) / 2
        e = (ha - hp) / (2 * a)
        parent = real_parents[CLOUDS[c]]
        w = windows[c]
        for label, sel in (('real_first_year', w), ('real_first_year_alive_2013', w & (decay >= second('2013-01-01'))),
                           ('real_later_odate', ~w)):
            row, values = orbit_row(a[sel], e[sel], inc[sel], parent)
            tables['orbits'].append(dict(cloud=c, source=label, objects=int(sel.sum()), **row))
            if label == 'real_first_year':
                real_values[c] = values
        tables['counts'].append(dict(cloud=c, catalogued=len(t), first_year=int(w.sum()),
                                     first_year_decayed_before_2013=int(np.sum(w & (decay < second('2013-01-01')))),
                                     odate_days_p50=np.median((t[w] - events[c]) / DAY),
                                     rcs_known=int(np.isfinite(rcs[w]).sum())))
        known = w & np.isfinite(rcs)
        for k, group in enumerate(np.array_split(np.flatnonzero(known)[np.argsort(rcs[known], kind='stable')], 3)):
            row, _ = orbit_row(a[group], e[group], inc[group], parent)
            tables['sizes'].append(dict(cloud=c, source='real_rcs', tercile=k + 1,
                                        size_median=np.median(rcs[group]), da_sigma=row['da_sigma'],
                                        di_sigma=row['di_sigma'], apogee_p90=row['apogee_p90']))

    audit, rtn_table, lifetime, corr, quart, shuffled = [], [], [], [], [], []
    for variant in args.variants:
        runs = []
        for seed in range(1, args.seeds + 1):
            frags, rows = cached_generation(args.cache, variant, seed)
            runs.append((frags, rows))
            audit += rows
        totals = np.zeros((2, len(DATES[ORIGIN:])))
        for c in CLOUDS:
            meta = next(r for r in runs[0][1] if r['cloud'] == c)
            frags = [r[0][c] for r in runs]
            pooled = {k: np.concatenate([f[k] for f in frags]) for k in frags[0]}
            rtn_table += rtn_rows(variant, c, frags)
            parent = dict(a=meta['parent_a'], i=meta['parent_i'])
            rng = np.random.default_rng(11)
            dates = rng.choice(real[c][0][windows[c]], len(pooled['a']))
            a, e = at_dates(meta['t0'], pooled['a'], pooled['e'], pooled['am'], dates)
            alive = np.isfinite(a)
            row, values = orbit_row(a[alive], e[alive], pooled['i'][alive], parent)
            tables['orbits'].append(dict(cloud=c, source=variant, objects=alive.sum() / args.seeds, **row))
            tables['ks'].append(dict(cloud=c, variant=variant, **{
                k: ks_2samp(values[k], real_values[c][k]).statistic for k in ORBIT_KEYS}))
            order = np.argsort(pooled['lc'][alive], kind='stable')
            for k, group in enumerate(np.array_split(order, 3)):
                sub, _ = orbit_row(a[alive][group], e[alive][group], pooled['i'][alive][group], parent)
                tables['sizes'].append(dict(cloud=c, source=variant, tercile=k + 1,
                                            size_median=np.median(pooled['lc'][alive][group]),
                                            da_sigma=sub['da_sigma'], di_sigma=sub['di_sigma'],
                                            apogee_p90=sub['apogee_p90']))
            if variant == 'v2':
                x, y = coupling_rows(c, pooled)
                corr += x
                quart += y
            path = args.cache / f'life_{variant}_{args.seeds}_{c}.npy'
            if path.exists():
                deaths = np.load(path)
            else:
                deaths = propagate(np.full(len(pooled['a']), meta['t0']), pooled['a'], pooled['e'],
                                   pooled['am'], False)
                np.save(path, deaths)
            times = DATES[ORIGIN:]
            y = counts(cohorts[c][3], times)
            model = counts(deaths, times)
            model = y[0] * model / model[0]
            totals += [y, model]
            lifetime.append(dict(variant=variant, cloud=c, observed_2026=y[-1], predicted_2026=model[-1],
                                 wape_stock_pct=100 * np.abs(model - y)[1:].sum() / y[1:].sum()))
            if variant in ('v2', 'cf_dv_x0.5'):
                # Same orbits and same A/M values, pairing destroyed: isolates the coupling.
                path = args.cache / f'life_{variant}_shuffled_{args.seeds}_{c}.npy'
                if path.exists():
                    other = np.load(path)
                else:
                    other = propagate(np.full(len(pooled['a']), meta['t0']), pooled['a'], pooled['e'],
                                      np.random.default_rng(5).permutation(pooled['am']), False)
                    np.save(path, other)
                alive = counts(other, times)
                alive = y[0] * alive / alive[0]
                shuffled.append(dict(variant=variant, cloud=c, observed_2026=y[-1],
                                     predicted_2026=alive[-1], paired_2026=model[-1]))
            print(variant, c, flush=True)
        y, model = totals
        lifetime.append(dict(variant=variant, cloud='TOTAL', observed_2026=y[-1], predicted_2026=model[-1],
                             wape_stock_pct=100 * np.abs(model - y)[1:].sum() / y[1:].sum()))
        for name, rows in dict(audit=audit, rtn=rtn_table, lifetime=lifetime, coupling=corr,
                               am_quartiles=quart, shuffled=shuffled,
                               dv_inferred=inferred_dv(tables['orbits'], audit), **tables).items():
            if rows:
                save(args.output / f'{name}.csv', rows)
    print('all done', flush=True)


if __name__ == '__main__':
    main()
