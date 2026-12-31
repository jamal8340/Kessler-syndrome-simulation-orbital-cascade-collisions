"""Reconcile full trajectories with annual counts, check event budgets and quantify seed effects."""
from __future__ import annotations

import argparse
import csv
import gzip
import json
from pathlib import Path
import statistics

from scipy.stats import t as student

from kessler_sim.study import provenance
from kessler_sim.study_provenance import compatible


def audit(paths, inputs=None):
    inputs = inputs or provenance()
    worst_mass = worst_p = largest_energy_ratio = 0.
    total = cat = snapshots = nrun = 0
    capped = 0
    for path in paths:
        with gzip.open(path,'rt',encoding='utf-8') as file:
            run = json.load(file)
        if not compatible(run['study']['sha256'], inputs, impact=run['case']['impact']):
            raise ValueError(f"{path}: input version mismatch")
        nrun += 1
        for e in run['initial_event_details'] + run['events']:
            total += 1
            if e['catastrophic']:
                cat += 1
                # A non-catastrophic survivor's mass is stored on the object table,
                # not in event JSON. Only catastrophic events can be checked here.
                m = e['mass_a_kg']+e['mass_b_kg']
                residual = m-sum(e[k] for k in ('tracked_mass_kg','lost_mass_kg','untracked_mass_kg'))
                worst_mass = max(worst_mass,abs(residual)/m)
            worst_p = max(worst_p, e['cm_momentum_error_kg_kms'])
            if e['cm_energy_before_j'] > 0:
                largest_energy_ratio = max(largest_energy_ratio,e['cm_energy_after_j']/e['cm_energy_before_j'])
            elif e['cm_energy_after_j'] > 1e-10:
                raise ValueError(f'{path}: zero-energy event gained energy')
            capped += int(e['l_min_m'] > run['effective_min_fragment_size_m']+1e-12)

        initial = run['history'][0]
        for h in run['history']:
            snapshots += 1
            net = sum(e['n_fragments']+int(e['survivor_id'] is not None)-2
                      for e in run['events'][:h['collisions']])
            # Initial reentries are already excluded from initial.alive.
            alive = (initial['alive'] + h['launched'] + net - h['disposed']
                     - h['drag_reentries'] + initial['drag_reentries'])
            if not (alive == h['alive'] == sum(h['by_category'].values()) ==
                    sum(h['alt_hist'])+h['alt_above'] and
                    h['fragments_alive']==sum(h['alive_by_generation'])):
                raise ValueError(f"{path}: population mismatch on day {h['days']}: {alive} vs {h['alive']}")
    if not nrun or worst_mass>1e-8 or worst_p>1e-6 or largest_energy_ratio>1+1e-8:
        raise ValueError(f'Budget check failed: {nrun}, {worst_mass}, {worst_p}, {largest_energy_ratio}')
    return dict(runs=nrun,snapshots=snapshots,events_including_initial=total, catastrophic=cat,
                max_relative_mass_residual_catastrophic=worst_mass,
                max_momentum_error_kg_kms=worst_p,max_energy_ratio=largest_energy_ratio,
                cutoff_increased=capped)


def paired(directory):
    with (directory/'paired_vs_closed.csv').open(encoding='utf-8') as f:
        rows = list(csv.DictReader(f))
    out = []
    for case, year in sorted(set((r['case'],int(r['year'])) for r in rows)):
        group = [r for r in rows if r['case']==case and int(r['year'])==year]
        for field in ('leo_10cm','alive','collisions','catastrophic_leo','g2plus','expected_collisions','generated','fragments_alive','drag_new','g3plus'):
            delta = [float(r[field]) for r in group]
            n = len(delta)
            avg = statistics.mean(delta)
            # Exploratory interval for each paired contrast, no multiplicity correction.
            half = (student.ppf(.975,n-1)*statistics.stdev(delta)/n**.5
                    if n>=2 else None)
            out.append(dict(case=case,year=year,metric=field,n=n,mean_delta=avg,sd_delta=statistics.stdev(delta) if n>=2 else None,
                            min_delta=min(delta),max_delta=max(delta),
                            paired_low=avg-half if half is not None else None,
                            paired_high=avg+half if half is not None else None))
    return out


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=Path('results/nine'))
    args = parser.parse_args()
    checks = audit(sorted((args.out/'runs').glob('*.json.gz')))
    with (args.out/'runs.csv').open(encoding='utf-8') as f:
        if len(list(csv.DictReader(f))) != checks['runs']:
            raise ValueError('Rebuild all tables with python -m kessler_sim.study_report first')
    print(checks)
    (args.out/'audit.json').write_text(json.dumps(checks,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    results = paired(args.out)
    if results:
        with (args.out/'differences.csv').open('w',encoding='utf-8',newline='') as f:
            writer = csv.DictWriter(f, fieldnames=list(results[0]), lineterminator='\n')
            writer.writeheader()
            writer.writerows(results)
