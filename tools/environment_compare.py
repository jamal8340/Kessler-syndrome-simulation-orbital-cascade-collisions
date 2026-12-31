"""Lifetime before/after co-rotation and Ap, identical orbits and A/M (nothing is refitted).

Two sets: V3 model clouds (cached) and real first-catalogued GCAT orbits with A/M drawn from
the same model cloud. Anchored estimator: observed(2020) * alive(t) / alive(2020); it hides
the fragment deficit, so the unanchored surviving fraction 2020 -> 2026 is listed too.

    python -I -c <wrapper> tools/environment_compare.py satcat gcat cache output
"""
import argparse
from pathlib import Path

import numpy as np

from breakup_diagnostics import cached_generation
from cohort_orbits import CLOUDS, DATES, propagate, read_cohorts
from cohort_score import ORIGIN, counts, save

VARIANTS = {'base': {}, 'corotation': dict(corotation=True), 'ap': dict(ap='series'),
            'both': dict(corotation=True, ap='series')}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('satcat', 'gcat', 'cache', 'output'):
        parser.add_argument(name, type=Path)
    parser.add_argument('--seeds', type=int, default=5)
    args = parser.parse_args()
    cohorts = read_cohorts(args.satcat, args.gcat)
    runs = [cached_generation(args.cache, 'v3', s) for s in range(1, args.seeds + 1)]
    times = DATES[ORIGIN:]
    rows = []
    for variant, options in VARIANTS.items():
        for source in ('model_cloud', 'gcat_orbits'):
            total = np.zeros((2, len(times)))
            for cloud in CLOUDS:
                meta = next(r for r in runs[0][1] if r['cloud'] == cloud)
                pooled = {k: np.concatenate([r[0][cloud][k] for r in runs]) for k in runs[0][0][cloud]}
                start, a, e, decay = cohorts[cloud]
                if source == 'model_cloud':
                    start, a, e = np.full(len(pooled['a']), meta['t0']), pooled['a'], pooled['e']
                    am, inc = pooled['am'], pooled['i']
                else:
                    pick = np.random.default_rng(7).integers(0, len(pooled['am']), (5, len(start)))
                    am, inc = pooled['am'][pick], meta['parent_i']
                    start, a, e = (np.broadcast_to(x, am.shape) for x in (start, a, e))
                alive = counts(propagate(start, a, e, am, False, inc_deg=inc, **options).ravel(), times)
                observed = counts(decay, times)
                model = observed[0] * alive / alive[0]
                total += [observed, model]
                rows.append(dict(variant=variant, source=source, cloud=cloud, observed_2026=observed[-1],
                                 anchored_2026=model[-1], survival_2020_2026=alive[-1] / alive[0],
                                 observed_survival=observed[-1] / observed[0]))
            y, m = total
            rows.append(dict(variant=variant, source=source, cloud='TOTAL', observed_2026=y[-1],
                             anchored_2026=m[-1], survival_2020_2026=m[-1] / m[0],
                             observed_survival=y[-1] / y[0]))
    args.output.mkdir(parents=True, exist_ok=True)
    save(args.output / 'environment_lifetime.csv', rows)
    for r in rows:
        if r['cloud'] == 'TOTAL' or r['source'] == 'model_cloud':
            print(r['variant'], r['source'], r['cloud'], round(float(r['anchored_2026'])),
                  int(r['observed_2026']), round(float(r['survival_2020_2026']), 3),
                  round(float(r['observed_survival']), 3))


if __name__ == '__main__':
    main()
