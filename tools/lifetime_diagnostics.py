"""Diagnose debris-lifetime errors of the V2 cohort test. No physics is changed.

Reuses the death times of cohort_orbits.py (the .npz cache) as the baseline and
propagates only the perturbed cases. All sensitivity runs use observed F10.7, so
the error of the solar forecast does not enter them.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import time

import numpy as np

from collision_physics import fragmentation as sbm
from kessler_sim import orbits
from cohort_orbits import CLOUDS, DATES, GRID, YEARS, propagate, read_cohorts, synthetic
from cohort_score import ORIGIN, TRAIN, conditional, counts, fit, save, score

EXTRA = 'COSMOS 1408'
BANDS = (0, 600, 700, 800, 900, 2000)
CONFIGS = {
    'base': {},
    'density_0.5': dict(density_scale=.5), 'density_0.7': dict(density_scale=.7),
    'density_1.4': dict(density_scale=1.4), 'density_2.0': dict(density_scale=2.),
    'reentry_180km': dict(reentry_altitude_km=180.), 'reentry_200km': dict(reentry_altitude_km=200.),
    'orbit_-25km': dict(shift=-25.), 'orbit_-10km': dict(shift=-10.),
    'orbit_+10km': dict(shift=10.), 'orbit_+25km': dict(shift=25.),
}


def prior(theta):
    w = np.exp(-.5 * ((np.log10(GRID) - theta[0]) / theta[1])**2)
    return w / w.sum()


def histogram_prior(am):
    """Weights on GRID with the distribution of the sampled A/M values."""
    x = np.log10(GRID)
    edges = np.r_[-np.inf, (x[1:] + x[:-1]) / 2, np.inf]
    w = np.histogram(np.log10(am), edges)[0].astype(float)
    return w / w.sum()


def orbit_grid(cohort, shift=0., **options):
    t, a, e, _ = cohort
    return propagate(t[:, None], a[:, None] + shift, e[:, None], GRID, False, **options)


def cached_grids(path, cohorts, options):
    """Death times of one configuration; an interrupted run resumes from the file."""
    if path.exists():
        with np.load(path) as data:
            return {c: data[c] for c in cohorts}
    grids = {c: orbit_grid(v, **options) for c, v in cohorts.items()}
    np.savez_compressed(path, **grids)
    return grids


def cloud_times(cloud):
    return DATES[YEARS >= 2022] if cloud == EXTRA else DATES[ORIGIN:]


def evaluate(cohorts, grids, theta, case, variant):
    rows = []
    total_y = total_p = 0
    for c, grid in grids.items():
        times, decay = cloud_times(c), cohorts[c][3]
        y = counts(decay, times)
        p = conditional(grid[decay >= times[0]], times, theta)
        rows.append(dict(case=case, variant=variant, cloud=c, mu=theta[0], sigma=theta[1],
                         **score(y, p)))
        if c != EXTRA:
            total_y, total_p = total_y + y, total_p + p
    rows.append(dict(case=case, variant=variant, cloud='TOTAL', mu=theta[0], sigma=theta[1],
                     **score(total_y, total_p)))
    return rows


def refit(cohorts, grids):
    observed = {c: counts(cohorts[c][3], DATES) for c in TRAIN}
    return fit({c: grids[c] for c in TRAIN}, observed)


def numerics(cohorts, theta):
    """Step and Cd checks on every 4th real object (same subset for all runs)."""
    cases = {
        'step_30d_5km': {}, 'step_10d_5km': dict(step_days=10), 'step_5d_5km': dict(step_days=5),
        'step_30d_1km': dict(max_axis_change_km=1.), 'step_5d_0.5km': dict(step_days=5, max_axis_change_km=.5),
        'cd_3.08': dict(cd=2.2 * 1.4), 'density_1.4': dict(density_scale=1.4),
    }
    sub = {c: v[:, ::4] for c, v in cohorts.items()}
    grids = {name: {c: orbit_grid(v, **opt) for c, v in sub.items()} for name, opt in cases.items()}
    rows = []
    for name, by_cloud in grids.items():
        ref = 'density_1.4' if name == 'cd_3.08' else 'step_5d_0.5km'
        for c, grid in by_cloud.items():
            times, decay = cloud_times(c), sub[c][3]
            keep = decay >= times[0]
            p = conditional(grid[keep], times, theta)
            q = conditional(grids[ref][c][keep], times, theta)
            rows.append(dict(case=name, reference=ref, cloud=c, objects=int(keep.sum()),
                             predicted_end=p[-1], max_diff_objects=float(np.max(abs(p - q))),
                             max_diff_pct=float(100 * np.max(abs(p - q) / np.maximum(q, 1)))))
    return rows


def bands(cohorts, grids, theta):
    """Real orbits: expected versus actual survivors in 2026 by initial perigee altitude."""
    rows = []
    for c, grid in grids.items():
        t, a, e, decay = cohorts[c]
        times = cloud_times(c)
        perigee = a * (1 - e) - orbits.R_EQ
        for lo, hi in zip(BANDS, BANDS[1:]):
            keep = (decay >= times[0]) & (perigee >= lo) & (perigee < hi)
            if keep.any():
                p = conditional(grid[keep], times, theta)
                rows.append(dict(cloud=c, perigee_km=f'{lo}-{hi}', alive_origin=int(keep.sum()),
                                 observed_2026=int(np.sum(decay[keep] >= times[-1])),
                                 predicted_2026=p[-1]))
    return rows


def factorial(cohorts, grids, theta, seeds, workers):
    """{real early orbits, synthetic orbits} x {fitted A/M prior, NASA SBM A/M}.

    One estimator in all cells: y(2020) * E[alive(t)] / E[alive(2020)].
    """
    syn = synthetic(seeds, 'v2')
    times = DATES[ORIGIN:]
    out, state = [], []
    cells = {}
    pool = ThreadPoolExecutor(workers)
    for c in CLOUDS:
        start, a, e, am, _ = syn[c]
        parts = [np.arange(k, len(a), workers) for k in range(workers)]
        syn_grid = np.empty((len(a), len(GRID)))
        for part, deaths in zip(parts, pool.map(
                lambda i: propagate(start[i, None], a[i, None], e[i, None], GRID, False), parts)):
            syn_grid[part] = deaths
        print('synthetic grid', c, flush=True)
        syn_own = propagate(start, a, e, am, False)
        w_fit, w_sbm = prior(theta), histogram_prior(am)
        y = counts(cohorts[c][3], times)
        for name, expected in (
                ('real_orbit+fitted_am', lambda t: ((grids[c] >= t) @ w_fit).sum()),
                ('real_orbit+sbm_am', lambda t: ((grids[c] >= t) @ w_sbm).sum()),
                ('synthetic_orbit+fitted_am', lambda t: ((syn_grid >= t) @ w_fit).sum()),
                ('synthetic_orbit+sbm_am', lambda t: np.sum(syn_own >= t))):
            e_alive = np.array([expected(t) for t in times], float)
            cells.setdefault(name, {})[c] = (y, y[0] * e_alive / e_alive[0])
        real_t, real_a, real_e, real_decay = cohorts[c]
        for source, axis, ecc, amv in (('real_early', real_a, real_e, None), ('synthetic', a, e, am)):
            hp = axis * (1 - ecc) - orbits.R_EQ
            ha = axis * (1 + ecc) - orbits.R_EQ
            state.append(dict(cloud=c, source=source, objects_per_seed=len(axis) / (1 if amv is None else seeds),
                              **{f'perigee_p{q}': np.percentile(hp, q) for q in (10, 50, 90)},
                              **{f'apogee_p{q}': np.percentile(ha, q) for q in (10, 50, 90)},
                              median_am=10**theta[0] if amv is None else np.median(amv)))
    for name, by_cloud in cells.items():
        for c, (y, p) in by_cloud.items():
            out.append(dict(cell=name, cloud=c, **score(y, p)))
        total = [sum(v[i] for v in by_cloud.values()) for i in (0, 1)]
        out.append(dict(cell=name, cloud='TOTAL', **score(*total)))
    return out, state


def transfer_sbm(cohorts, grid, samples=200_000):
    """Cosmos 1408 with the uncalibrated NASA SBM spacecraft A/M, Lc 0.1-2 m."""
    rng = np.random.default_rng(1)
    lc = sbm.sample_lengths(samples, .1, 2., rng)
    w = histogram_prior(10**sbm.sample_nasa_log_am(lc, 'SC', rng))
    times, decay = cloud_times(EXTRA), cohorts[EXTRA][3]
    y = counts(decay, times)
    alive = (grid[None] >= times[:, None, None]).sum(axis=1) @ w
    rows = []
    for name, p in (('per_object', conditional_weights(grid[decay >= times[0]], times, w)),
                    ('population', y[0] * alive / alive[0])):
        rows.append(dict(estimator=name, **score(y, p)))
    return rows


def conditional_weights(deaths, times, w):
    """cohort_score.conditional for an arbitrary prior on GRID."""
    denom = (deaths >= times[0]) @ w
    keep = denom > 0
    if not keep.all():
        raise ValueError('prior does not cover survivors')
    return np.array([np.sum(((deaths >= t) @ w) / denom) for t in times])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('satcat', type=Path)
    parser.add_argument('gcat', type=Path)
    parser.add_argument('cache', type=Path, help='.npz written by cohort_orbits.py')
    parser.add_argument('output', type=Path)
    parser.add_argument('--seeds', type=int, default=3, help='synthetic seeds in the factorial test')
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    cohorts = read_cohorts(args.satcat, args.gcat)
    cohorts.update(read_cohorts(args.satcat, args.gcat, [EXTRA], 50500, 2022))
    with np.load(args.cache) as data:
        base = {c: data[f'{c}_False'] for c in CLOUDS}
        if any(not np.array_equal(data[c], cohorts[c][3]) for c in CLOUDS):
            raise ValueError('cache was built from other catalogues')
    base[EXTRA] = orbit_grid(cohorts[EXTRA])
    theta = refit(cohorts, base)

    def compute(item):
        name, options = item
        began = time.time()
        grids = base if not options else cached_grids(
            args.cache.with_name(f'diag_{name}.npz'), cohorts, options)
        print(name, f'{time.time() - began:.0f}s', flush=True)
        return name, grids

    # The native integrator releases the GIL, so threads share the inputs.
    with ThreadPoolExecutor(args.workers) as pool:
        done = list(pool.map(compute, CONFIGS.items()))
    rows = []
    for name, grids in done:
        rows += evaluate(cohorts, grids, theta, name, 'fixed_am')
        rows += evaluate(cohorts, grids, refit(cohorts, grids), name, 'refit_am')
        save(args.output / 'sensitivity.csv', rows)
    for name, (dmu, fs) in {'am_mu_-0.3': (-.3, 1), 'am_mu_+0.3': (.3, 1),
                            'am_sigma_x0.5': (0, .5), 'am_sigma_x1.5': (0, 1.5)}.items():
        rows += evaluate(cohorts, base, [theta[0] + dmu, theta[1] * fs], name, 'fixed_am')
    save(args.output / 'sensitivity.csv', rows)
    save(args.output / 'transfer_sbm.csv', transfer_sbm(cohorts, base[EXTRA]))
    save(args.output / 'perigee_bands.csv', bands(cohorts, base, theta))
    if not (args.output / 'numerics.csv').exists():
        save(args.output / 'numerics.csv', numerics(cohorts, theta))
    print('numerics done', flush=True)
    if not (args.output / 'initial_state.csv').exists():
        cells, state = factorial(cohorts, base, theta, args.seeds, args.workers)
        save(args.output / 'factorial.csv', cells)
        save(args.output / 'initial_state.csv', state)
    print('all done', flush=True)


if __name__ == '__main__':
    main()
