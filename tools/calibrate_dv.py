"""Calibration of the EXPERIMENTAL delta-v law on the Iridium 33 / Cosmos 2251 clouds.

Input is the cache of tools/tle_analysis.py: per-object delta a and delta i at the event,
first-catalogue dates and the scenarios built from parent TLEs. Criteria K1-K5 and N2 of
docs/validation_v3/PLAN_delta_v.md decide. Fengyun and Cosmos 1408 are evaluated with the
same parameters, without fitting. Parameters are frozen only when a family passes; the
sealed Microsat-R test set is never read here.

    python -I -c <wrapper> tools/calibrate_dv.py satcat cache output [--freeze]
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np

import breakup_diagnostics as bd
from cohort_orbits import propagate
from cohort_score import save
from dv_selection_check import spread, w1
from tle_analysis import slope_fit
from kessler_sim import load_scenario

CLOUDS = {'IRIDIUM 33': ('iridium', 24946, 'iridium_cosmos_2009'),
          'COSMOS 2251': ('cosmos2251', 22675, 'iridium_cosmos_2009'),
          'FENGYUN 1C': ('fengyun', 25730, 'fengyun_1c_2007'),
          'COSMOS 1408': ('cosmos1408', 13552, 'cosmos_1408_2021')}
CALIBRATION = ('IRIDIUM 33', 'COSMOS 2251')
TRANSFER = ('FENGYUN 1C', 'COSMOS 1408')
ROOT = Path(__file__).resolve().parents[1]
FAMILIES = {          # grids of the free parameters; R is the unchanged NASA SBM
    'E': [dict(explosion_fraction=1.)],          # diagnostic only, never frozen
    'M': [dict(explosion_fraction=k / 10) for k in range(1, 10)],
    'S': [dict(slope=b) for b in (0., .15, .3, .45, .6, .75)],
    'SP': [dict(slope=b, level_shift=d) for b in (0., .15, .3, .45, .6, .75, .9)
           for d in (-.6, -.5, -.4, -.3, -.2, -.1)],
}


def observations(cache, atmosphere='base'):
    out = {}
    for cloud, (stem, _, _) in CLOUDS.items():
        with np.load(cache / f'observed_{stem}_{atmosphere}.npz') as f:
            out[cloud] = {k: f[k] for k in f.files}
    return out


# -- model ---------------------------------------------------------------------
def generate(cache, event, law, seeds, cap='per_fragment', am=None):
    """Fragments of one event, pooled over seeds, per parent cloud."""
    parts, momentum = {}, 0.
    base = json.loads((cache / f'{event}.json').read_text())
    for seed in range(1, seeds + 1):
        spec = dict(base, seed=seed, velocity_cap=cap, max_proxy_fraction=.5)
        if law:
            spec['dv_law'] = law
        if am:      # (laws by class, {parent id: class})
            spec = json.loads(json.dumps(spec))
            spec['am_laws'] = am[0]
            for obj in spec['objects']:
                if obj['id'] in am[1]:
                    obj['am_class'] = am[1][obj['id']]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'cloud.json'
            path.write_text(json.dumps(spec))
            sim = load_scenario(path)
        tb, ev = sim.table, sim.events[0]
        momentum = max(momentum, ev.cm_momentum_error_kg_kms)
        t0 = (sim.epoch_jd - bd.EPOCH) * bd.DAY + ev.t
        for cloud, (_, pid, name) in CLOUDS.items():
            if name != event:
                continue
            idx = np.array([tb.row(i) for i in ev.fragment_ids[ev.fragment_origin_ids == pid]])
            parent = tb.row(pid)
            parts.setdefault(cloud, []).append((
                tb.elements.a[idx], tb.elements.e[idx], np.degrees(tb.elements.i[idx]),
                tb.am_m2_per_kg[idx], np.full(len(idx), t0),
                tb.elements.a[idx] - tb.elements.a[parent],
                np.degrees(tb.elements.i[idx] - tb.elements.i[parent]),
                ev.fragment_lc_m[ev.fragment_origin_ids == pid]))
    keys = ('a', 'e', 'i', 'am', 't0', 'da', 'di', 'lc')
    return {c: dict(zip(keys, (np.concatenate(x) for x in zip(*v)))) for c, v in parts.items()}, momentum


def model(cache, law, observed, seeds, clouds, cap='per_fragment', am=None):
    """What the catalogue would see: survivors at the first-TLE dates of the data.

    delta a and delta i are taken at the event, like the back-propagated observations.
    """
    out, momentum = {}, 0.
    for event in dict.fromkeys(CLOUDS[c][2] for c in clouds):
        raw, error = generate(cache, event, law, seeds, cap, am)
        momentum = max(momentum, error)
        for cloud, f in raw.items():
            if cloud not in clouds:
                continue
            dates = np.random.default_rng(11).choice(observed[cloud]['dates'], len(f['a']))
            a1, e1 = bd.at_dates(float(f['t0'][0]), f['a'], f['e'], f['am'], dates)
            alive = np.isfinite(a1)
            out[cloud] = dict(da=f['da'][alive], di=f['di'][alive], e=e1[alive], am=f['am'][alive],
                              count=alive.sum() / seeds, raw=f)
    return out, momentum


def metrics(obs, mod, catalogued):
    row = {}
    for key in ('da', 'di', 'e'):
        row[f'W_{key}'] = w1(mod[key], obs[key]) / np.subtract(*np.percentile(obs[key], [75, 25]))
        if key != 'e':
            row[f'R_{key}'] = float(spread(mod[key]) / spread(obs[key]))
    row['N'] = float(mod['count'] / catalogued)
    return row


def criteria(row, ref, noise_e):
    k1 = all(row[f'W_{k}'] <= .75 * ref[f'W_{k}'] and ref[f'W_{k}'] - row[f'W_{k}'] > .16
             for k in ('da', 'di'))
    k2 = all(.75 <= row[f'R_{k}'] <= 1.33 for k in ('da', 'di'))
    k3 = row['W_e'] - ref['W_e'] <= max(.1 * ref['W_e'], noise_e)
    n2 = abs(np.log(row['N'])) - abs(np.log(ref['N'])) <= .05
    return dict(K1=bool(k1), K2=bool(k2), K3=bool(k3), N2=bool(n2))


def objective(rows, ref):
    return float(np.mean([(rows[c]['W_da'] + rows[c]['W_di']) / (ref[c]['W_da'] + ref[c]['W_di'])
                          for c in rows]))


def interval(clouds, observed, family, cloud, key, rng, draws=200):
    """95 % bootstrap interval of one fitted parameter using one cloud only."""
    obs = observed[cloud]
    picks = []
    for _ in range(draws):
        k = rng.integers(0, len(obs['da']), len(obs['da']))
        loss = [sum(w1(mod[cloud][q], obs[q][k]) / np.subtract(*np.percentile(obs[q][k], [75, 25]))
                    for q in ('da', 'di')) for _, mod in clouds]
        picks.append(clouds[int(np.argmin(loss))][0].get(key, .9 if key == 'slope' else 0.))
    return [float(x) for x in np.percentile(picks, [2.5, 97.5])]


def lifetime(clouds, satcat, seeds, options):
    """Absolute number still in orbit on 2026-01-01, no normalisation."""
    with open(satcat, encoding='utf-8-sig') as f:
        catalog = list(csv.DictReader(f))
    until = bd.second('2026-01-01')
    out = {}
    for cloud, mod in clouds.items():
        f = mod['raw']
        deaths = propagate(f['t0'], f['a'], f['e'], f['am'], False, inc_deg=f['i'], **options)
        real = [r for r in catalog if r['OBJECT_NAME'] == cloud + ' DEB']
        observed = sum(not r['DECAY_DATE'] or r['DECAY_DATE'] >= '2026-01-01' for r in real)
        alive = int((deaths > until).sum())
        out[cloud] = dict(observed=observed, model=alive / seeds, ratio=alive / seeds / observed,
                          survival_of_generated=alive / len(deaths), am_median=float(np.median(f['am'])))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('satcat', 'cache', 'output'):
        parser.add_argument(name, type=Path)
    parser.add_argument('--seeds', type=int, default=3)
    parser.add_argument('--freeze', action='store_true')
    args = parser.parse_args()
    rng = np.random.default_rng(5)
    observed = observations(args.cache)
    catalogued = {c: float(observed[c]['catalogued']) for c in CLOUDS}
    reference, _ = model(args.cache, {}, observed, args.seeds, CLOUDS)
    ref = {c: metrics(observed[c], reference[c], catalogued[c]) for c in CLOUDS}
    noise_e = {}
    for c in CLOUDS:
        e = observed[c]['e']
        noise_e[c] = float(np.percentile([w1(rng.choice(e, len(e)), e) for _ in range(500)], 95)
                           / np.subtract(*np.percentile(e, [75, 25])))
    result = dict(status='experimental', seeds=args.seeds, reference=ref, families={}, gate={})
    for c in CALIBRATION:   # same estimator on the SBM cloud, with the measured A/M noise
        am, sigma = observed[c]['am'], observed[c]['sigma']
        good = np.isfinite(am)
        data = slope_fit(am[good], observed[c]['da'][good], sigma[good], rng)
        noise = rng.choice(sigma[good], len(reference[c]['am']))
        noisy = reference[c]['am'] * 10 ** rng.normal(0, noise)
        sbm = slope_fit(noisy, reference[c]['da'], np.zeros_like(noisy), rng)
        result['gate'][c] = dict(data=data, sbm=sbm, open=bool(data['high'] < sbm['low']))
        print('gate', c, round(data['slope'], 2), 'vs SBM', round(sbm['slope'], 2),
              result['gate'][c]['open'], flush=True)
    gate_open = all(g['open'] for g in result['gate'].values())

    variants = {'V2': ({}, 'common'), 'R': ({}, 'per_fragment')}
    for family, grid in FAMILIES.items():
        runs = [(law, *model(args.cache, law, observed, args.seeds, CALIBRATION)) for law in grid]
        clouds = [(law, mod) for law, mod, _ in runs]
        momentum = max(error for _, _, error in runs)
        rows = [{c: metrics(observed[c], mod[c], catalogued[c]) for c in CALIBRATION} for _, mod in clouds]
        best = int(np.argmin([objective(r, ref) for r in rows]))
        checks = {c: criteria(rows[best][c], ref[c], noise_e[c]) for c in CALIBRATION}
        entry = dict(law=clouds[best][0], objective=objective(rows[best], ref), metrics=rows[best],
                     checks=checks, K5_momentum_error=momentum)
        if len(grid) > 1:
            entry['intervals'], overlap = {}, []
            for key in grid[0]:
                ci = {c: interval(clouds, observed, family, c, key, rng) for c in CALIBRATION}
                entry['intervals'][key] = ci
                (lo1, hi1), (lo2, hi2) = ci.values()
                overlap.append(lo1 <= hi2 and lo2 <= hi1)
            entry['K4'] = bool(all(overlap))
        entry['accepted'] = bool(all(all(v.values()) for v in checks.values())
                                 and entry.get('K4', True) and momentum < 1e-8
                                 and (family not in ('S', 'SP') or gate_open) and family != 'E')
        result['families'][family] = entry
        variants[family] = (entry['law'], 'per_fragment')
        print(family, entry['law'], round(entry['objective'], 3), 'K4', entry.get('K4'),
              'accepted', entry['accepted'], flush=True)

    table, life = [], []
    for name, (law, cap) in variants.items():
        mod, _ = model(args.cache, law, observed, args.seeds, CLOUDS, cap)
        for c in CLOUDS:
            row = metrics(observed[c], mod[c], catalogued[c])
            checks = criteria(row, ref[c], noise_e[c])
            table.append(dict(variant=name, cloud=c, role='calibration' if c in CALIBRATION else 'transfer',
                              **row, **checks))
        for atmosphere, options in (('base', {}), ('improved', dict(corotation=True, ap='series'))):
            for c, row in lifetime(mod, args.satcat, args.seeds, options).items():
                life.append(dict(variant=name, atmosphere=atmosphere, cloud=c, **row))
    args.output.mkdir(parents=True, exist_ok=True)
    save(args.output / 'comparison.csv', table)
    save(args.output / 'lifetime_2026.csv', life)
    (args.output / 'calibration_tle.json').write_text(json.dumps(result, indent=1), encoding='utf-8')
    if args.freeze:
        passed = {k: v for k, v in result['families'].items() if v['accepted']}
        if not passed:
            print('no family passes: nothing is frozen, the test set stays sealed')
            return
        frozen = ROOT / 'docs/validation_v3/frozen_model.json'
        if frozen.exists():
            raise SystemExit('frozen_model.json already exists; it is not overwritten')
        family = min(passed, key=lambda k: passed[k]['objective'])
        head = subprocess.run(['git', 'rev-parse', 'HEAD'], cwd=ROOT, capture_output=True, text=True)
        code = hashlib.sha256((ROOT / 'src/collision_physics/fragmentation.py').read_bytes())
        frozen.write_text(json.dumps(dict(family=family, **passed[family], head=head.stdout.strip(),
                                          fragmentation_sha256=code.hexdigest()), indent=1))
        print('frozen:', family, passed[family]['law'])


if __name__ == '__main__':
    main()
