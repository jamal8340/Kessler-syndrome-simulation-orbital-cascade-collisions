"""Full-catalogue paired sampling experiment, without any injected impacts."""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path

from kessler_sim.study import CASES, prepare, run_batch, START, YEAR
from kessler_sim.study_v4 import cases_v4, prepare_v4


def trial(job):
    ticks, seed, years, *mode = job
    v4 = bool(mode and mode[0])
    if v4:      # the checked V4 factory and clock; nothing is patched afterwards
        sim, cfg, _ = prepare_v4(cases_v4(ticks)['B'], seed, fast=True)
    else:       # legacy experiment: remnants scenario with two V2 breakup options
        sim, cfg, _ = prepare(replace(CASES['closed'], ticks=ticks), seed, fast=True)
        sim.config = replace(sim.config, am_model='parental_v2', max_proxy_fraction=.5)
    result = run_batch(sim, cfg, years * YEAR, start_s=START, ticks_per_year=ticks if v4 else None,
                       record_every_days=365.25, progress_every_days=0)
    if not result['completed']:
        raise RuntimeError(result['status'])
    return dict(ticks_per_year=ticks, years=years, seed=seed, **{
        k: result[k] for k in ('initial_alive', 'ticks', 'expected_intensity',
                               'expected_collisions', 'secondary_collisions',
                               'final_alive', 'drag_reentries', 'saturated_pairs')})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--seeds', type=int, default=10)
    parser.add_argument('--years', type=int, default=5)
    parser.add_argument('--ticks', type=int, nargs='+', default=[6, 12, 52])
    parser.add_argument('--workers', type=int, default=2)
    parser.add_argument('--v4', action='store_true',
                        help='V4 base arm (full V3 physics) on the exact annual clock')
    args = parser.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    jobs = [(t, s, args.years, args.v4) for s in range(1, args.seeds+1) for t in args.ticks]
    with args.out.open('x', newline='') as f, ProcessPoolExecutor(args.workers) as pool:
        for i, row in enumerate(pool.map(trial, jobs)):
            if not i:
                writer = csv.DictWriter(f, fieldnames=row)
                writer.writeheader()
            writer.writerow(row)
            f.flush()
