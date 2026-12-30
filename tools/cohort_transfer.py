"""Add a chronologically later, lower-altitude event without fitting any new parameters."""
import argparse
import json
from pathlib import Path
import numpy as np
from cohort_orbits import DATES, YEARS, GRID, digest, read_cohorts, propagate
from cohort_score import conditional, counts, save, score


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('satcat', type=Path)
    parser.add_argument('gcat', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    out = args.output
    meta = json.loads((out/'cohorts.json').read_text())
    if any(digest(getattr(args,k if k=='gcat' else 'satcat')) != meta['hashes'][k]
           for k in ('sat','gcat')):
        raise ValueError('catalogues changed between experiments')
    theta = [meta['mu_log10_am'], meta['sigma_log10_am']]
    c = 'COSMOS 1408'
    t, a, e, decay = read_cohorts(args.satcat,args.gcat,[c],50500,2022)[c]
    times = DATES[YEARS >= 2022]
    actual = counts(decay, times)
    pred = {'constant': np.full(len(times),float(actual[0]))}
    for repeat, name in [(True, 'orbit_cycle'), (False, 'orbit_observed')]:
        grid = propagate(t[:,None],a[:,None],e[:,None],GRID,repeat,meta['step_days'])
        pred[name] = conditional(grid,times,theta)
    save(out/'transfer.csv', [dict(cloud=c,year=y,observed=actual[i],
         **{k:v[i] for k,v in pred.items()}) for i,y in enumerate(YEARS[YEARS>=2022])])
    save(out/'transfer_metrics.csv', [dict(cloud=c,model=k,**score(actual,v)) for k,v in pred.items()])


if __name__ == '__main__':
    main()
