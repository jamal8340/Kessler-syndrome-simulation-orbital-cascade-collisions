"""Reconcile full trajectories with annual counts, check event budgets and quantify seed effects."""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
from numbers import Real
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


# Specification 5.5: zero population error and these relative tolerances.
MASS_TOL, MOMENTUM_TOL, ENERGY_REL, ENERGY_ABS_J = 1e-8, 1e-6, 1e-8, 1e-10


def _finite(value):
    """True if no number anywhere inside the record is NaN or infinite."""
    if isinstance(value, dict):
        return all(map(_finite, value.values()))
    if isinstance(value, (list, tuple)):
        return all(map(_finite, value))
    if hasattr(value, 'tolist'):
        return _finite(value.tolist())
    return not isinstance(value, Real) or math.isfinite(value)


def _invalid_values(report):
    """Signs and ranges that no physical record may break (rounding of masses allowed)."""
    v4 = report['v4']
    for e in v4['events']:
        parents = e['mass_a_kg'] + e['mass_b_kg']
        if not (e['mass_a_kg'] > 0 and e['mass_b_kg'] > 0 and e['l_min_m'] > 0):
            return True
        if min(e[k] for k in ('tracked_mass_kg', 'lost_mass_kg', 'untracked_mass_kg', 'survivor_mass_kg',
                              'reentered_mass_kg', 'escaped_mass_kg', 'proxy_retained_mass_kg',
                              'proxy_lost_mass_kg')) < -MASS_TOL * parents:
            return True
        if min(e[k] for k in ('cm_momentum_error_kg_kms', 'cm_energy_before_j', 'cm_energy_after_j',
                              'n_fragments', 'survivor', 'sbm_retained', 'proxy_retained')) < 0:
            return True
    initial_mass = report['history'][0]['alive_mass_kg']
    if not initial_mass > 0:
        return True
    if any(min(h['alive'], h['alive_mass_kg'], h['collisions']) < 0 for h in report['history']):
        return True
    if any(min(m[k] for k in ('launched_mass_kg', 'disposed_mass_kg', 'adr_mass_kg', 'reentry_mass_kg',
                              'adr_removed')) < -MASS_TOL * initial_mass for m in v4['mass_ledger']):
        return True
    if any(not (s['dt'] > 0 and s['alive'] >= 0 and min(s['shell_objects']) >= 0
                and min(s['participants']) >= 0) for s in v4['steps']):
        return True
    return any(x < 0 for y in v4['pairs']['years'] for block in y['stats'] for row in block for x in row)


def audit_v4(report):
    """Budgets of one V4 report, recomputed from its raw records only.

    Returns the worst residuals and the reasons that block a comparison. Fails closed:
    a non-finite number, a missing field or a short record series blocks the report.
    """
    blocked = set()
    result = dict(events=None, snapshots=None, max_relative_event_mass_residual=None,
                  max_momentum_error_kg_kms=None, max_population_error=None,
                  max_relative_live_mass_residual=None)
    try:
        if not _finite(report):
            blocked.add('non-finite value')
        else:
            result.update(_budgets_v4(report, blocked))
    except (KeyError, TypeError, ValueError, IndexError, AttributeError, ArithmeticError):
        blocked.add('incomplete or malformed report')
    return dict(status='blocked' if blocked else 'pass', blocked=sorted(blocked), **result)


def _budgets_v4(report, blocked):
    v4, events, history = report['v4'], report['events'], report['history']
    # Counts and identifiers separately: a repeated record must not hide behind a set.
    first, total = report['initial_events'], report['initial_events'] + len(events)
    if (len(v4['events']) != total
            or sorted(e['event_id'] for e in v4['events']) != list(range(total))):
        blocked.add('missing or duplicated event budget')
    random_ids = list(range(first, total))
    if (sorted(e['event_id'] for e in events) != random_ids
            or sorted(c['event_id'] for c in v4['collisions']) != random_ids):
        blocked.add('event identifiers')
    budgets = {e['event_id']: e for e in v4['events']}
    years = round(report['simulated_years'])
    if not report['completed']:
        blocked.add('incomplete run')
    if len(history) != years + 1 or len(report['object_years_by_year']) != years:
        blocked.add('missing snapshot records')
    if _invalid_values(report):
        blocked.add('invalid physical value')
    worst_mass = worst_p = 0.
    minimum = report['effective_min_fragment_size_m']
    for e in v4['events']:
        parents = e['mass_a_kg'] + e['mass_b_kg']
        parts = [e[k] for k in ('tracked_mass_kg', 'lost_mass_kg', 'untracked_mass_kg', 'survivor_mass_kg')]
        residual = abs(parents - sum(parts)) / parents
        worst_mass = max(worst_mass, residual)
        worst_p = max(worst_p, e['cm_momentum_error_kg_kms'])
        if residual > MASS_TOL:
            blocked.add('mass balance')
        if min(parts) < -MASS_TOL * parents:
            blocked.add('negative mass')
        if abs(e['lost_mass_kg'] - e['reentered_mass_kg'] - e['escaped_mass_kg']) > MASS_TOL * parents:
            blocked.add('loss breakdown')
        if e['cm_momentum_error_kg_kms'] > MOMENTUM_TOL:
            blocked.add('momentum')
        if e['cm_energy_after_j'] > e['cm_energy_before_j'] * (1 + ENERGY_REL) + ENERGY_ABS_J:
            blocked.add('energy gained')
        if e['velocity_cap_violation']:
            blocked.add('velocity limit')
        if e['l_min_m'] > minimum + 1e-12:
            blocked.add('tracking threshold raised')
        if 'fragment_cap_reached' in e['proxy_statuses']:
            blocked.add('fragment slots exhausted')
        if e['sbm_retained'] + e['proxy_retained'] != e['n_fragments']:
            blocked.add('product counts')

    initial, ledger, missions = history[0], v4['mass_ledger'], v4['missions']['years']
    worst_population = 0
    worst_ledger = 0.
    for h, masses, mission in zip(history, ledger, missions):
        done = events[:h['collisions']]
        removed = masses['adr_removed']
        alive = (initial['alive'] + h['launched']
                 + sum(e['n_fragments'] + int(e['survivor_id'] is not None) - 2 for e in done)
                 - h['disposed'] - removed - (h['drag_reentries'] - initial['drag_reentries']))
        worst_population = max(worst_population, abs(alive - h['alive']))
        losses = sum(budgets[e['event_id']]['lost_mass_kg'] + budgets[e['event_id']]['untracked_mass_kg']
                     for e in done)
        mass = (initial['alive_mass_kg'] + masses['launched_mass_kg'] - masses['disposed_mass_kg']
                - masses['adr_mass_kg'] - masses['reentry_mass_kg'] - losses)
        worst_ledger = max(worst_ledger, abs(mass - h['alive_mass_kg']) / initial['alive_mass_kg'])
        if mission['pmd'] + mission['passive_at_eol'] != mission['eligible'] or mission['due'] != (
                mission['eligible'] + mission['failed_before_eol'] + mission['lost_before_eol']):
            blocked.add('mission categories')
    if len(ledger) != len(history) or len(missions) != len(history):
        blocked.add('missing snapshot records')
    if worst_population:
        blocked.add('population balance')
    if worst_ledger > MASS_TOL:
        blocked.add('live mass balance')

    # Every step is recorded once; participants and pair classes agree with the collisions.
    steps = v4['steps']
    if len(steps) != report['ticks'] or [s['step'] for s in steps] != list(range(1, report['ticks'] + 1)):
        blocked.add('step records')
    if sum(sum(s['participants']) for s in steps) != 2 * len(events):
        blocked.add('participant count')
    exposure = [sum(row) for row in report['object_years_by_year']]
    for year, total in enumerate(exposure, 1):
        control = sum(sum(s['shell_objects']) * s['dt'] for s in steps if s['year'] == year) / (365.25 * 86400)
        if abs(control - total) > 1e-10 * max(total, 1.):
            blocked.add('exposure')
    years = v4['pairs']['years']
    for column, key in ((0, 'candidate_pairs'), (7, 'drawn_collisions'), (8, 'conflict_rejections'),
                        (9, 'secondary_collisions'), (6, 'saturated_pairs')):
        if round(sum(row[column] for y in years for row in y['stats'][0])) != report[key]:
            blocked.add(f'pair classes: {key}')
    for column, key in ((2, 'expected_intensity'), (3, 'expected_collisions')):
        total = sum(row[column] for y in years for row in y['stats'][0])
        if abs(total - report[key]) > 1e-10 * abs(report[key]) + 1e-12:
            blocked.add(f'pair classes: {key}')
    if sum(y['sibling_excluded'] for y in years) != report['sibling_excluded_pairs']:
        blocked.add('pair classes: exclusions')

    removed = [x for entry in v4['adr']['log'] for x in entry['targets']]
    targets = [x['id'] for x in removed]
    if len(targets) != len(set(targets)) or len(targets) > 100:
        blocked.add('removal log')
    if not all(x['mass_kg'] > 0 for x in removed):
        blocked.add('invalid physical value')
    return dict(events=len(budgets), snapshots=len(history), max_relative_event_mass_residual=worst_mass,
                max_momentum_error_kg_kms=worst_p, max_population_error=worst_population,
                max_relative_live_mass_residual=worst_ledger)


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
