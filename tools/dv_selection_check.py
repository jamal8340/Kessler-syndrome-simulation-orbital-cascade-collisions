"""Two cheap pre-calibration diagnostics from the cached V3 clouds (nothing is fitted).

1. Can selection and measurement flatten the SBM dv-A/M slope? The estimator is
   applied to synthetic clouds whose true law is known.
2. Sampling noise of the acceptance metrics and their present values.

    python -I -c <wrapper> tools/dv_selection_check.py satcat gcat cache output
"""
import argparse
from pathlib import Path

import numpy as np

import breakup_diagnostics as bd

CLOUDS = ('IRIDIUM 33', 'COSMOS 2251', 'FENGYUN 1C')
EVENTS = {'IRIDIUM 33': '2009-02-10', 'COSMOS 2251': '2009-02-10', 'FENGYUN 1C': '2007-01-11'}


def spread(x):
    return np.subtract(*np.percentile(x, [84, 16]))


def w1(x, y):
    """Wasserstein-1 distance from quantiles."""
    q = np.linspace(.0025, .9975, 400)
    return float(np.mean(np.abs(np.quantile(x, q) - np.quantile(y, q))))


def slope(am, dv, rng):
    """Slope of log10|dv| on log10 A/M with a 95 % bootstrap interval."""
    x, y = np.log10(am), np.log10(np.maximum(np.abs(dv), 1e-6))
    draws = [np.polyfit(x[k], y[k], 1)[0] for k in rng.integers(0, len(x), (300, len(x)))]
    return float(np.polyfit(x, y, 1)[0]), *np.percentile(draws, [2.5, 97.5])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('satcat', 'gcat', 'cache', 'output'):
        parser.add_argument(name, type=Path)
    parser.add_argument('--seeds', type=int, default=5)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(2)
    real, parents = bd.read_real(args.satcat, args.gcat)
    clouds = [bd.cached_generation(args.cache, 'v3', s) for s in range(1, args.seeds + 1)]
    slopes, noise = [], []
    for cloud in CLOUDS:
        t, hp, ha, inc = real[cloud][:4]
        early = t <= bd.second(EVENTS[cloud]) + bd.WINDOW_DAYS * bd.DAY
        parent = parents[bd.CLOUDS[cloud]]
        observed = dict(da=(bd.orbits.R_EQ + (hp + ha) / 2)[early] - parent['a'],
                        di=inc[early] - parent['i'])
        meta = next(x for x in clouds[0][1] if x['cloud'] == cloud)
        f = {k: np.concatenate([c[0][cloud][k] for c in clouds]) for k in clouds[0][0][cloud]}
        dates = np.random.default_rng(11).choice(t[early], len(f['a']))
        a1, e1 = bd.at_dates(meta['t0'], f['a'], f['e'], f['am'], dates)
        alive = np.isfinite(a1)
        true_t = f['dv'][:, 1] * 1000                       # m/s
        from_orbit = (a1 - meta['parent_a']) * meta['speed'] / (2 * meta['parent_a'])
        am_noisy = f['am'] * 10 ** rng.normal(0, .3, len(f['am']))
        for name, am, dv, keep in (
                ('true |dv|', f['am'], np.linalg.norm(f['dv'], axis=1), slice(None)),
                ('true |dv_T|', f['am'], true_t, slice(None)),
                ('true |dv_T|, survivors', f['am'], true_t, alive),
                ('dv_T from first orbit', f['am'], from_orbit, alive),
                ('dv_T from first orbit, A/M noise 0.3 dex', am_noisy, from_orbit, alive)):
            value, low, high = slope(am[keep], dv[keep], rng)
            slopes.append(dict(cloud=cloud, estimator=name, n=len(am[keep]),
                               slope=value, low=low, high=high))
        model = dict(da=a1[alive] - meta['parent_a'], di=f['i'][alive] - meta['parent_i'])
        for key in ('da', 'di'):
            obs = observed[key]
            iqr = np.subtract(*np.percentile(obs, [75, 25]))
            row = dict(cloud=cloud, quantity=key, observed_n=len(obs),
                       w1_over_iqr=w1(model[key], obs) / iqr,
                       spread_ratio=spread(model[key]) / spread(obs))
            for n in (100, 300):
                draws = [rng.choice(obs, n) for _ in range(1000)]
                row[f'noise_w1_p95_n{n}'] = np.percentile([w1(d, obs) / iqr for d in draws], 95)
                low, high = np.percentile([spread(d) / spread(obs) for d in draws], [2.5, 97.5])
                row[f'noise_spread_low_n{n}'], row[f'noise_spread_high_n{n}'] = low, high
            noise.append(row)
    bd.save(args.output / 'selection_slopes.csv', slopes)
    bd.save(args.output / 'metric_noise.csv', noise)
    for row in slopes + noise:
        print(*(f'{v:.3f}' if isinstance(v, float) else v for v in row.values()), sep=' | ')


if __name__ == '__main__':
    main()
