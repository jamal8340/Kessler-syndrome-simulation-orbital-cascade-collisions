"""Calibration of the EXPERIMENTAL A/M law on Iridium 33 / Cosmos 2251 TLE histories.

Parent classes come from the GCAT shape, not from names: "panel" (box with solar arrays:
Iridium 33, Fengyun-1C) and "cylinder" (Cosmos 2251, Cosmos 1408). Each class has one
calibration cloud, so only the transfer to the other member can test the class idea.

Acceptance criteria, fixed before the first run:
  A1  each calibration cloud: W (Wasserstein distance of log10 A/M over the observed IQR)
      at least 25 % smaller than with the NASA SBM and by more than the sampling noise;
  A2  each calibration cloud: 16-84 % width model/observed within 0.75-1.33;
  A3  Fengyun and Cosmos 1408 (no fitting): W not larger than SBM plus the noise;
  and for a combination with a delta-v law also K1-K3, N2 of calibrate_dv.
A size slope is used only if both calibration clouds give the same sign with 95 %
intervals that exclude zero.

    python -I -c <wrapper> tools/calibrate_am.py satcat cache output [--freeze]
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np

import breakup_diagnostics as bd
import calibrate_dv as cal
from cohort_score import save
from collision_physics import fragmentation as fr
from dv_selection_check import spread, w1

CLASSES = {24946: 'panel', 25730: 'panel', 22675: 'cylinder', 13552: 'cylinder'}
SHIFTS = np.round(np.arange(-1., 1.001, .05), 2)
WIDTHS = np.round(np.arange(.4, 2.41, .1), 2)
DV = {'sbm': {}, 'mix0.9': dict(explosion_fraction=.9)}


def observed_values(data):
    """A/M sample of one cloud with left censoring of too weak decay.

    Returns (values, floor, censored, excluded). floor: 5th percentile of the measured
    values, also applied to the model. An unmeasured object counts as censored (= floor) if
    its 3-sigma upper limit is below the measured median; otherwise its history is too noisy
    to say anything and it is excluded.
    """
    usable = np.isfinite(data['am'])
    measured = data['am'][usable]
    floor = float(np.percentile(measured, 5))
    upper = np.maximum(data['am_raw'], 0) + 3 * data['am_se']
    low = ~usable & (upper < np.median(measured))
    value = np.r_[np.maximum(measured, floor), np.full(low.sum(), floor)]
    return value, floor, int(low.sum()), int((~usable & ~low).sum())


class Cloud:
    """Observed A/M of one cloud and the same observation operator for model fragments."""

    def __init__(self, data, raw):
        value, self.floor, self.censored, self.excluded = observed_values(data)
        usable = np.isfinite(data['am'])
        self.log = np.log10(value)
        self.sigma = data['sigma'][usable]
        self.data, self.raw = data, raw
        rng = np.random.default_rng(17)
        n = len(raw['a'])
        self.noise = rng.standard_normal(n) * rng.choice(self.sigma, n)
        self.dates = np.random.default_rng(11).choice(data['dates'], n)

    def seen(self, am):
        a1, _ = bd.at_dates(float(self.raw['t0'][0]), self.raw['a'], self.raw['e'], am, self.dates)
        alive = np.isfinite(a1)
        return np.log10(np.maximum(am * 10 ** self.noise, self.floor))[alive], alive

    def transformed(self, law):
        return 10 ** fr.AMLaw(**law).apply(np.log10(self.raw['am']), self.raw['lc'], 'SC')

    def score(self, model, pick=slice(None)):
        obs = self.log[pick]
        return (w1(model, obs) / np.subtract(*np.percentile(obs, [75, 25])),
                float(spread(model) / spread(obs)))

    def noise_level(self, rng):
        iqr = np.subtract(*np.percentile(self.log, [75, 25]))
        return float(np.percentile([w1(rng.choice(self.log, len(self.log)), self.log)
                                    for _ in range(500)], 95) / iqr)


def size_slope(cloud, data, lc_of_id, rng):
    """d log10(A/M) / d log10(Lc): observed minus the SBM seen through the same operator."""
    usable = np.isfinite(data['am'])
    keep = [k for k in np.flatnonzero(usable) if int(data['id'][k]) in lc_of_id]
    if len(keep) < 30:
        return None
    x = np.log10([lc_of_id[int(data['id'][k])] for k in keep])
    y = np.log10(data['am'][keep])
    logs, alive = cloud.seen(cloud.raw['am'])
    mx = np.log10(cloud.raw['lc'][alive])
    sbm = np.polyfit(mx, logs, 1)[0]
    draws = [np.polyfit(x[k], y[k], 1)[0] - sbm for k in rng.integers(0, len(x), (1000, len(x)))]
    return dict(n=len(x), observed=float(np.polyfit(x, y, 1)[0]), sbm=float(sbm),
                difference=float(np.polyfit(x, y, 1)[0] - sbm),
                low=float(np.percentile(draws, 2.5)), high=float(np.percentile(draws, 97.5)))


def fit(clouds, names, slope, rng):
    """Grid search of shift and width; 95 % bootstrap intervals of both."""
    grid, models = [], []
    for shift in SHIFTS:
        for width in WIDTHS:
            law = dict(shift=float(shift), width=float(width), size_slope=slope)
            grid.append(law)
            models.append([clouds[c].seen(clouds[c].transformed(law))[0] for c in names])
    iqr = [np.subtract(*np.percentile(clouds[c].log, [75, 25])) for c in names]

    def best(picks):
        loss = [sum(w1(m[j], clouds[c].log[picks[j]]) / iqr[j] for j, c in enumerate(names))
                for m in models]
        return grid[int(np.argmin(loss))]

    law = best([slice(None)] * len(names))
    draws = [best([rng.integers(0, len(clouds[c].log), len(clouds[c].log)) for c in names])
             for _ in range(100)]
    ci = {k: [float(x) for x in np.percentile([d[k] for d in draws], [2.5, 97.5])]
          for k in ('shift', 'width')}
    return law, ci


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('satcat', 'cache', 'output'):
        parser.add_argument(name, type=Path)
    parser.add_argument('--seeds', type=int, default=3)
    parser.add_argument('--freeze', action='store_true')
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(5)
    observed = cal.observations(args.cache)
    with open(args.satcat, encoding='utf-8-sig') as f:
        lc_of_id = {int(r['NORAD_CAT_ID']): float(fr.characteristic_length_from_area_m(float(r['RCS'])))
                    for r in csv.DictReader(f) if r['RCS'].strip() and float(r['RCS']) > 0}
    reference, _ = cal.model(args.cache, {}, observed, args.seeds, cal.CLOUDS)
    clouds = {c: Cloud(observed[c], reference[c]['raw']) for c in cal.CLOUDS}

    result = dict(status='experimental', size={}, laws={})
    for c in cal.CALIBRATION:
        result['size'][c] = size_slope(clouds[c], observed[c], lc_of_id, rng)
        print('size', c, result['size'][c], flush=True)
    sizes = [result['size'][c] for c in cal.CALIBRATION]
    agree = (all(s and (s['low'] > 0 or s['high'] < 0) for s in sizes)
             and np.sign(sizes[0]['difference']) == np.sign(sizes[1]['difference']))
    slope = float(np.round(np.mean([s['difference'] for s in sizes]), 2)) if agree else 0.
    result['size_slope_used'] = slope

    pooled, pooled_ci = fit(clouds, list(cal.CALIBRATION), slope, rng)
    panel, panel_ci = fit(clouds, ['IRIDIUM 33'], slope, rng)
    cylinder, cylinder_ci = fit(clouds, ['COSMOS 2251'], slope, rng)
    laws = {
        'sbm': None,
        'pooled': ({'all': pooled}, {pid: 'all' for pid in CLASSES}),
        'class': ({'panel': panel, 'cylinder': cylinder}, CLASSES),
    }
    result['laws'] = dict(pooled=dict(law=pooled, ci=pooled_ci), panel=dict(law=panel, ci=panel_ci),
                          cylinder=dict(law=cylinder, ci=cylinder_ci))
    print(json.dumps(result['laws']), flush=True)

    noise = {c: clouds[c].noise_level(rng) for c in cal.CLOUDS}
    noise_e = {c: float(np.percentile(
        [w1(rng.choice(observed[c]['e'], len(observed[c]['e'])), observed[c]['e']) for _ in range(500)], 95)
        / np.subtract(*np.percentile(observed[c]['e'], [75, 25]))) for c in cal.CLOUDS}
    catalogued = {c: float(observed[c]['catalogued']) for c in cal.CLOUDS}
    am_rows, orbit_rows, life_rows, ref, ref_am = [], [], [], {}, {}
    combos = [('V2', 'sbm', 'sbm', 'common')] + [(f'{a}+{d}', a, d, 'per_fragment')
                                                 for a in laws for d in DV]
    combos.sort(key=lambda x: x[0] != 'sbm+sbm')      # the reference first
    momentum = {}
    for name, am_name, dv_name, cap in combos:
        mod, momentum[name] = cal.model(args.cache, DV[dv_name], observed, args.seeds, cal.CLOUDS,
                                        cap, laws[am_name])
        for c in cal.CLOUDS:
            cloud = Cloud(observed[c], mod[c]['raw'])
            logs, alive = cloud.seen(cloud.raw['am'])
            w, r = cloud.score(logs)
            ref_am.setdefault(c, w)
            limit = .75 * ref_am[c] if c in cal.CALIBRATION else ref_am[c] + noise[c]
            a_ok = (w <= limit and (ref_am[c] - w > noise[c] and .75 <= r <= 1.33
                                    if c in cal.CALIBRATION else True))
            am_rows.append(dict(variant=name, cloud=c, W_am=w, R_am=r, noise=noise[c],
                                median_model=10 ** float(np.median(logs)),
                                median_observed=10 ** float(np.median(cloud.log)),
                                censored=cloud.censored, excluded=cloud.excluded, criteria_A=bool(a_ok)))
            # orbits: survivors must be recomputed with the A/M actually generated
            seen = dict(mod[c], da=mod[c]['da'], di=mod[c]['di'])
            row = cal.metrics(observed[c], seen, catalogued[c])
            ref.setdefault(c, row)
            orbit_rows.append(dict(variant=name, cloud=c, **row,
                                   **cal.criteria(row, ref[c], noise_e[c])))
        for atmosphere, options in (('base', {}), ('improved', dict(corotation=True, ap='series'))):
            for c, row in cal.lifetime(mod, args.satcat, args.seeds, options).items():
                life_rows.append(dict(variant=name, atmosphere=atmosphere, cloud=c, **row))
        print(name, flush=True)

    passed = []
    for name, am_name, dv_name, _ in combos:
        a_ok = all(r['criteria_A'] for r in am_rows if r['variant'] == name)
        k_ok = dv_name == 'sbm' or all(
            r['K1'] and r['K2'] and r['K3'] and r['N2'] for r in orbit_rows
            if r['variant'] == name and r['cloud'] in cal.CALIBRATION)
        if am_name != 'sbm' and a_ok and k_ok and momentum[name] < 1e-8:
            passed.append(name)
    result.update(accepted=passed, momentum_error=momentum, noise=noise)
    save(args.output / 'am_distribution.csv', am_rows)
    save(args.output / 'orbits.csv', orbit_rows)
    save(args.output / 'lifetime_2026.csv', life_rows)
    (args.output / 'calibration_am.json').write_text(json.dumps(result, indent=1), encoding='utf-8')
    print('accepted:', passed)
    if args.freeze and passed:
        frozen = cal.ROOT / 'docs/validation_v3/frozen_model.json'
        if frozen.exists():
            raise SystemExit('frozen_model.json already exists; it is not overwritten')
        name = passed[0]
        _, am_name, dv_name, _ = next(x for x in combos if x[0] == name)
        head = subprocess.run(['git', 'rev-parse', 'HEAD'], cwd=cal.ROOT, capture_output=True, text=True)
        frozen.write_text(json.dumps(dict(
            variant=name, am_laws=laws[am_name][0], classes=laws[am_name][1], dv_law=DV[dv_name],
            head=head.stdout.strip(), fragmentation_sha256=hashlib.sha256(
                (cal.ROOT / 'src/collision_physics/fragmentation.py').read_bytes()).hexdigest()), indent=1))
        print('frozen:', name)


if __name__ == '__main__':
    main()
