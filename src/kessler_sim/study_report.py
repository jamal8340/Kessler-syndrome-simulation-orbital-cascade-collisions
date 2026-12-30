"""Aggregate completed horizons without silently dropping censored runs or extrapolating."""
import argparse
import csv
import gzip
import json
from pathlib import Path
from statistics import mean, median, stdev

from .cascade import YEAR
from .study_provenance import compatible

HORIZONS = (1, 10, 25, 50, 100)
NASA = dict(source="https://ntrs.nasa.gov/citations/20140000478",
            definition="Catastrophic collisions in LEO, different projected traffic and epoch",
            low_per_year=1/9, high_per_year=1/5)


def cascade_signal(history, events, stop_year):
    """First *confirmation* of two successive growing decades with destructive descendants.

    Both decade boundaries must follow the end of external injection. Require a G3+
    catastrophic event in the second decade. A diagnostic, never evidence of asymptotic
    growth. Absent future observations remain unknown.
    """
    for y in sorted(history):
        if y < 20 + stop_year or y-10 not in history or y-20 not in history:
            continue
        if not (history[y-20] < history[y-10] < history[y]):
            continue
        if (any(y-20 < t <= y-10 and g >= 2 for t,g in events)
                and any(y-10 < t <= y and g >= 3 for t,g in events)):
            return y
    return None


def offspring(events, horizon, window=20):
    """Count direct children in a fixed follow-up window. Split credit across two parents."""
    cohort = {e['event_id']:e['year'] for e in events if e['year'] <= horizon-window}
    count = sum(1/len(e['parent_event_ids']) for e in events if e['year'] <= horizon
                for p in e['parent_event_ids'] if p in cohort and e['year']-cohort[p] <= window)
    return len(cohort), count/len(cohort) if cohort else None


def extract(r):
    tag = dict(case=r['study']['case_name'],seed=r['seed'])
    final = r['simulated_years']
    times = {}
    for h in r['history']:
        y = (h['t']-r['start_s'])/YEAR
        if abs(y-round(y)) < 1e-8:
            times[int(round(y))] = h
    if set(times) != set(range(int(final+1e-8)+1)):
        raise ValueError(f'Incomplete annual series: {tag}')
    events = [dict(e,year=(e['t']-r['start_s'])/YEAR) for e in r['events']]
    initial = [dict(e,year=0.) for e in r['initial_event_details']]
    cat = [(e['year'], e['generation']) for e in events if e['catastrophic'] and 0 <= e['altitude_km'] <= 2000]
    policy = r['case']['missions']
    last_launch = policy['launch_years'] if policy['launches'] else 0
    signal = cascade_signal({y:h['leo_10cm'] for y,h in times.items()},cat,last_launch)
    run = dict(**tag, status=r['status'], years=final, peak=r['peak_alive_at_tick'],
               final=r['final_alive'], collisions=len(events), initial=len(initial),
               catastrophic_leo=len(cat), g2plus=r['descendant_collisions'], max_generation=r['max_generation'],
               signal_year=signal, saturated=r['saturated_pairs'], conflicts=r['conflict_rejections'],
               intensity=r['expected_intensity'], expected=r['expected_collisions'],
               capped=sum(e['l_min_m']>r['effective_min_fragment_size_m']+1e-12 for e in initial+events),
               seconds=r['elapsed_s'])
    annual, altitude = [], []
    for y,h in sorted(times.items()):
        selected = events[:h['collisions']]
        if len(selected) != sum(e['year'] <= y+1e-10 for e in events):
            raise ValueError("inconsistent collision history")
        ncat = sum(t <= y for t,_ in cat)
        cohort, children = offspring(initial+selected,y)
        row = dict(**tag, year=y, **{k:h[k] for k in (
            'alive','alive_10cm','leo_alive','leo_10cm','alive_mass_kg','controlled','failed',
            'launched','disposed','retired_passive','fragments_alive','collisions','drag_reentries',
            'expected_intensity','expected_collisions','saturated_pairs')},
            catastrophic_leo=ncat, catastrophic_leo_rate=ncat/y if y else None,
            generated=sum(e['n_fragments'] for e in initial+selected),
            generated_secondary=sum(e['n_fragments'] for e in selected),
            drag_new=h['drag_reentries']-times[0]['drag_reentries'],
            g2_rate=sum(e['generation']>=2 for e in selected)/y if y else None,
            g2plus=sum(e['generation']>=2 for e in selected),
            g3plus=sum(e['generation']>=3 for e in selected),
            g2plus_alive=sum(h['alive_by_generation'][2:]),
            initial_descendants=sum(e['descends_from_initial'] for e in selected),
            max_generation=max((e['generation'] for e in initial+selected),default=0),
            cohort_20y=cohort, direct_children_20y=children,
            signal_year=signal if signal and signal<=y else None)
        annual.append(row)
        if y in (0,*HORIZONS):
            edges=r['altitude_bins_km']
            for lo,hi,n,f in zip(edges,edges[1:],h['alt_hist'],h['alt_hist_fragments']):
                altitude.append(dict(**tag,year=y,low_km=lo,high_km=hi,alive=n,products=f))
    # No catalogue identifiers or names in the public tables.
    log = [dict(**tag, **{k:e[k] for k in ('event_id','year','generation','catastrophic','altitude_km',
           'v_rel_kms','l_min_m','n_fragments','separation_km','descends_from_initial','origin')},
           parents='|'.join(map(str,e['parent_event_ids'])),controlled=e.get('controlled_count'))
           for e in initial+events]
    return run,annual,altitude,log


METRICS = ['generated','generated_secondary','drag_new','g2_rate','controlled','alive','alive_mass_kg','alive_10cm','leo_10cm','collisions','catastrophic_leo',
           'catastrophic_leo_rate','g2plus','g3plus','g2plus_alive','max_generation',
           'direct_children_20y','fragments_alive','initial_descendants','drag_reentries',
           'failed','disposed','retired_passive','launched','expected_intensity','expected_collisions']


def summarize(runs,annual):
    table = []
    for name in dict.fromkeys(run['case'] for run in runs):
        group = [r for r in runs if r['case']==name]
        for y in HORIZONS:
            sample = [r for r in annual if r['case']==name and r['year']==y]
            row = dict(case=name,year=y,n=len(sample),requested=len(group),
                       signals=sum(r['signal_year'] is not None for r in sample))
            for metric in METRICS:
                values = [r[metric] for r in sample if r[metric] is not None]
                row[f'{metric}_sd'] = stdev(values) if len(values)>1 else None
                for label,op in [('mean',mean),('min',min),('median',median),('max',max)]:
                    row[f'{metric}_{label}'] = op(values) if values else None
            table.append(row)
    return table


def save_csv(path, rows):
    with path.open('w', encoding='utf-8', newline='') as stream:
        if rows:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)


def write_report(paths, out, scenario=None):
    runs, annual, altitude, events = [], [], [], []
    from .study import provenance, SCENARIO
    current = provenance(scenario or SCENARIO)
    meta, settings, seen = None, {}, set()
    groups = {}
    for path in paths:
        with gzip.open(path,'rt',encoding='utf-8') as file:
            r = json.load(file)
        snapshot = {k:r['study'][k] for k in ('years','fast','sha256','numpy')}
        if r['study']['seed'] != r['seed'] or r['study']['case'] != r['case']:
            raise ValueError(f'configuration mismatch: {path}')
        if not compatible(snapshot['sha256'], current, impact=r['case']['impact']):
            raise ValueError(f'Incompatible study sources: {path}')
        # Same NumPy and horizon required. The known classification correction
        # permits reuse of non-impact runs without falsifying their provenance.
        common = {k: snapshot[k] for k in ('years', 'numpy')}
        if meta is not None and common != meta:
            raise ValueError('cannot mix studies from different NumPy versions or horizons')
        meta = common
        source_key = json.dumps(snapshot['sha256'], sort_keys=True)
        group = groups.setdefault(source_key, dict(**snapshot, cases=[], runs=0))
        if group['fast'] != snapshot['fast']:
            raise ValueError('cannot mix acceleration modes within one source version')
        name = r['study']['case_name']
        if name not in group['cases']:
            group['cases'].append(name)
        group['runs'] += 1
        if (name, r['seed']) in seen or settings.setdefault(name,r['case']) != r['case']:
            raise ValueError('duplicate run or inconsistent settings')
        seen.add((name,r['seed']))
        run, series, bins, log = extract(r)
        runs.append(run)
        annual.extend(series)
        altitude.extend(bins)
        events.extend(log)
    if not runs:
        raise ValueError('no runs')
    summary = summarize(runs,annual)
    base = {(r['year'], r['seed']):r for r in annual if r['case']=='closed'}
    differences = []
    for row in annual:
        ref = base.get((row['year'],row['seed']))
        if ref and row['case']!='closed' and row['year'] in HORIZONS:
            differences.append(dict(case=row['case'],year=row['year'],seed=row['seed'],
                **{k:row[k]-ref[k] if row[k] is not None and ref[k] is not None else None for k in METRICS}))
    for stem, data in [('runs',runs),('annual',annual),('altitude',altitude),
                       ('events',events),('summary',summary),('paired_vs_closed',differences)]:
        save_csv(out/f'{stem}.csv', data)
    modes = {g['fast'] for g in groups.values()}
    (out/'manifest.json').write_text(json.dumps(dict(**meta, sha256=current,
        fast=next(iter(modes)) if len(modes)==1 else None,
        source_groups=list(groups.values()), cases=settings, runs=runs,
        comparison=NASA),allow_nan=False,indent=2)+'\n',encoding='utf-8')
    from .study_view import render
    render(out,runs,annual,altitude,events,settings)
    print(out/'index.html')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    from .study import study_options, study_paths
    study_options(parser)
    args = parser.parse_args()
    scenario, out = study_paths(args)
    write_report(sorted((out/'runs').glob('*.json.gz')), out, scenario)
