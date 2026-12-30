"""Fit only to early annual counts. Score future years without yearly resets."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from cohort_orbits import CLOUDS, DATES, YEARS, GRID, SAT, GCAT

ORIGIN = int(np.where(YEARS == 2020)[0][0])
TRAIN = ('IRIDIUM 33', 'COSMOS 2251')


def save(path, rows):
    with path.open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def counts(deaths, times):
    return np.array([np.sum(deaths >= t) for t in times])


def conditional(deaths, times, theta):
    """Sum P(survives to t | alive at origin, early orbit) over the cohort.

    The first time is the conditioning date. Grid prior is common to objects
    before conditioning, then truncated separately for each early orbit.
    """
    mu, sigma = theta
    weights = np.exp(-.5 * ((np.log10(GRID) - mu) / sigma)**2)
    denom = (deaths >= times[0]) @ weights
    if np.any(denom <= 0):
        raise ValueError('grid does not cover survivors')
    return np.array([np.sum(((deaths >= t) @ weights)/denom) for t in times])


def fit(death_grid, observed):
    times = DATES[:ORIGIN+1]
    def residual(theta):
        return np.concatenate([(conditional(death_grid[c], times, theta) -
                                observed[c][:len(times)]) / observed[c][0] for c in TRAIN])
    result = least_squares(residual, [-1., .5], bounds=([-3., .15], [.2, 1.2]))
    if not result.success:
        raise ArithmeticError(result.message)
    return result.x


def score(y, pred):
    err = pred[1:] - y[1:]
    return dict(observed_end=int(y[-1]), predicted_end=float(pred[-1]),
                bias_end=float(err[-1]), mae_stock=float(np.mean(abs(err))),
                wape_stock_pct=float(100*sum(abs(err))/sum(y[1:])),
                mae_losses=float(np.mean(abs(np.diff(y)-np.diff(pred)))),
                wape_losses_pct=float(100*sum(abs(np.diff(y)-np.diff(pred)))/(y[0]-y[-1])))


def evaluate(data, out):
    if not np.array_equal(data['grid'], GRID) or not np.array_equal(data['years'], YEARS):
        raise ValueError('recompute orbit grid')
    out.mkdir(exist_ok=True, parents=True)
    observed = {c: counts(data[c], DATES) for c in CLOUDS}
    grids = {c: data[f'{c}_True'] for c in CLOUDS}
    theta = fit(grids, observed)
    meta = dict(mu_log10_am=float(theta[0]), sigma_log10_am=float(theta[1]),
                median_grid_prior_m2_kg=float(10**theta[0]), train_clouds=TRAIN,
                calibration='Jan 2013 to Jan 2020', test='Jan 2021 to Jan 2026',
                satcat=SAT, gcat=GCAT, seeds=int(data['seeds']), step_days=float(data['step']),
                hashes={k:str(data[k]) for k in ('sat','gcat','solar')})
    (out/'cohorts.json').write_text(json.dumps(meta, indent=2)+'\n')
    obs_rows, rows, scores, seeds = [], [], [], []
    times = DATES[ORIGIN:]
    predictions = {}
    for c in CLOUDS:
        y = observed[c][ORIGIN:]
        train_pred = conditional(grids[c], DATES[:ORIGIN+1], theta)
        for i, year in enumerate(YEARS):
            obs_rows.append(dict(cloud=c, year=year, observed=observed[c][i],
                                 early_fit=train_pred[i] if i <= ORIGIN else ''))
        p = {'constant': np.full(len(times), float(y[0]))}
        for window in (3, 7):
            loss = (observed[c][ORIGIN-window]-y[0])/window
            p[f'line_{window}y'] = np.maximum(0., y[0]-np.arange(len(times))*loss)
        for repeat in (True, False):
            weather = 'cycle' if repeat else 'observed'
            p['orbit_'+weather] = conditional(data[f'{c}_{repeat}'][data[c] >= times[0]],
                                              times, theta)
            for mode in ('original','v2'):
                curves = []
                for seed in range(1, int(data['seeds'])+1):
                    deaths = data[f'{c}_{mode}_{repeat}'][data[f'{c}_{mode}_seed']==seed]
                    alive = counts(deaths, times)
                    if alive[0] == 0:
                        raise ValueError('empty synthetic cohort')
                    curves.append(y[0]*alive/alive[0])
                    seeds.append(dict(cloud=c, mode=mode, sun=weather, seed=seed,
                                      generated_orbiting=len(deaths), **{
                                          f'n_{yr}': val for yr,val in zip(YEARS[ORIGIN:], alive)}))
                p[mode+'_'+weather] = np.mean(curves, axis=0)
        predictions[c] = p
    for c in [*CLOUDS, 'TOTAL']:
        y = (observed[c] if c != 'TOTAL' else sum(observed.values()))[ORIGIN:]
        p = predictions[c] if c != 'TOTAL' else {
            k:sum(predictions[name][k] for name in CLOUDS) for k in predictions[TRAIN[0]]}
        for i,year in enumerate(YEARS[ORIGIN:]):
            rows.append(dict(cloud=c, year=year, observed=y[i], **{k:v[i] for k,v in p.items()}))
        for model, pred in p.items():
            scores.append(dict(cloud=c, model=model, **score(y,pred)))
    save(out/'historical_counts.csv', obs_rows)
    save(out/'annual.csv', rows)
    save(out/'metrics.csv', scores)
    save(out/'synthetic.csv', seeds)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    with np.load(args.input) as data:
        evaluate(data, args.output)
