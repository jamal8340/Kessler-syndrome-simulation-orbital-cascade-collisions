"""Exploratory robustness check after observing the main fit at its dispersion bound."""
import argparse
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares

from cohort_orbits import DATES, CLOUDS
from cohort_score import ORIGIN, conditional, counts, score, save, TRAIN


def compare(data, out):
    years = DATES[:ORIGIN+1]
    obs = {c:counts(data[c], DATES) for c in CLOUDS}
    hist = {c:data[c+'_True'] for c in CLOUDS}
    tests = []
    for c in CLOUDS:
        for fit, sources, upper in [('shared',TRAIN,1.2),('narrower',TRAIN,.7),
                                    ('wider',TRAIN,1.6),('individual',[c],1.2)]:
            def residual(params):
                return np.concatenate([(conditional(hist[name],years,params)-obs[name][:len(years)])
                                       /obs[name][0] for name in sources])
            solution=least_squares(residual,[-1.,.5],bounds=([-3.,.15],[.2,upper]))
            if not solution.success:
                raise RuntimeError(solution.message)
            mu,sigma=solution.x
            for repeat in (True,False):
                grid=data[f'{c}_{repeat}'][data[c]>=DATES[ORIGIN]]
                pred=conditional(grid,DATES[ORIGIN:],solution.x)
                tests.append(dict(cloud=c,fit=fit,mu=mu,sigma=sigma,upper=upper,
                    sun='cycle' if repeat else 'observed',**score(obs[c][ORIGIN:],pred)))
    save(out/'sensitivity.csv',tests)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('out',type=Path)
    args = parser.parse_args()
    with np.load(args.input) as data:
        compare(data,args.out)
