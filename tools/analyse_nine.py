"""Reconcile a complete ensemble and produce all nine studies from its immutable runs."""
from __future__ import annotations

import argparse
import csv
from dataclasses import asdict
import gzip
import hashlib
import json
from pathlib import Path
import platform
import sys

import numpy as np
from scipy.stats import t as student

from audit_study import audit, paired
from kessler_sim.measurements import EDGES, FOLLOW, band
from kessler_sim.orbits import R_MEAN
from kessler_sim.scenario import study_physics
from kessler_sim.study import (CASES, DEFAULT_FULL_CATALOGUE, SCENARIO, YEAR, provenance, START,
                               study_options, study_paths)
from kessler_sim.study_report import save_csv, write_report
from kessler_sim.study_provenance import compatible

BLOCKS = [(0,10),(10,25),(25,50),(50,100),(0,100)]


def read(path):
    with path.open(encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f))


def dump(path, obj):
    path.write_text(json.dumps(obj, indent=2, allow_nan=False, ensure_ascii=False)+'\n', encoding='utf-8')


def sha(file):
    return hashlib.sha256(Path(file).read_bytes()).hexdigest()


def describe(values):
    a = np.array([v for v in values if v is not None], float)
    if not len(a):
        return dict(n=0,mean=None,sd=None,min=None,max=None)
    if not np.isfinite(a).all():
        raise ValueError('bad statistic')
    return dict(n=len(a),mean=float(a.mean()),sd=float(a.std(ddof=1)) if len(a)>1 else None,
                min=float(a.min()),max=float(a.max()))


def interval(xs):
    d = describe(xs)
    half = student.ppf(.975,d['n']-1)*d['sd']/d['n']**.5 if d['n']>=2 else None
    return dict(**d,low=d['mean']-half if half is not None else None,
                high=d['mean']+half if half is not None else None)


def shell_rows(tag, exposure, events):
    """Report each collision once at its modelled breakup altitude.

    Denominators include all tracked objects so that counted impacts of smaller
    catalogue objects are matched to the actual population at risk.
    """
    if exposure.shape!=(100,len(EDGES)) or not np.isfinite(exposure).all() or (exposure<0).any():
        raise ValueError('invalid annual exposure')
    for start, stop in BLOCKS:
        weight = exposure[start:stop].sum(axis=0)
        relevant=[e for e in events if start<e['year']<=stop]
        for j,lo in enumerate(EDGES):
            hi = EDGES[j+1] if j+1<len(EDGES) else None
            volume = 4*np.pi/3*((hi+R_MEAN)**3-(lo+R_MEAN)**3) if hi else None
            group = [e for e in relevant if e['band']==j]
            n = len(group)
            if n and weight[j]<=0:
                raise ValueError('collision without exposure')
            fragments = sum(e['total'] for e in group if e['life20_sum'] is not None)
            years = sum(e['life20_sum'] or 0 for e in group)
            yield dict(**tag,start=start,stop=stop,lo=lo,hi=hi,object_years=float(weight[j]),
                       mean_residents=weight[j]/(stop-start),
                       density_billion_km3=1e9*weight[j]/(stop-start)/volume if volume else None,
                       events=n,catastrophic=sum(e['catastrophic'] for e in group),
                       g2plus=sum(e['generation']>=2 for e in group),
                       events_per_100k=1e5*n/weight[j] if weight[j] else None,
                       cohort_n=fragments,cohort_years20=years,rmst20=years/fragments if fragments else None)


def verify_run(r, frozen, seeds):
    case, seed = r['study']['case_name'],r['seed']
    if case not in CASES or r['case']!=asdict(CASES[case]) or seed not in seeds:
        raise ValueError(f'wrong configuration {case} {seed}')
    if not (r['completed'] and r['simulated_years']==100 and len(r['history'])==101
            and r['ticks']==600 and r['start_s']==START and r['epoch_jd']==frozen['epoch_jd']
            and r['follow_years']==FOLLOW and list(EDGES)==r['shell_edges_km']):
        raise ValueError('incomplete or incompatible run')
    h0,h1 = r['history'][0],r['history'][-1]
    if h0['alive']-h0['fragments_alive']!=len(frozen['objects'])-h0['drag_reentries']:
        raise ValueError('initial catalogue mismatch')
    if h1['launched']!=10*CASES[case].missions.launches:
        raise ValueError('deployment accounting')
    if case=='blackout' and (any(h['controlled'] or h['disposed'] or h['retired_passive'] for h in r['history'])
                              or any(e['controlled_count'] for e in r['events'])):
        raise ValueError('control after blackout')
    events = r['initial_event_details']+r['events']
    if len(events)!=len(r['cohorts']) or len(r['initial_event_details'])!=int(CASES[case].impact):
        raise ValueError('inconsistent cohorts')
    if CASES[case].impact and abs(events[0]['altitude_km']-CASES[case].impact_km)>.05:
        raise ValueError('wrong altitude')
    for e,c in zip(events,r['cohorts']):
        if e['event_id']!=c['event'] or c['total']!=e['n_fragments'] or abs(e['l_min_m']-.1)>1.e-10:
            raise ValueError(f"unmatched cohort or changed threshold: {case}/{seed}/{c['event']}")
        first = c['total']
        for k in sorted(map(int,c['remaining'])):
            v=c['remaining'][str(k)]
            if not c['final']<=v<=first:
                raise ValueError('non-monotone cohort')
            first=v
        if c['years_observed']>=FOLLOW:
            survivors=c['remaining'][str(FOLLOW)]
            if (not survivors*FOLLOW-1e-6 <= c['life20_sum'] <= c['total']*FOLLOW+1e-6 or
                survivors+c['lost20']!=c['total']):
                raise ValueError('invalid follow-up')
    return h0,h1


def summarize_shells(rows):
    groups = {}
    for r in rows:
        groups.setdefault((r['case'],r['start'],r['stop'],r['lo'],r['hi']),[]).append(r)
    for (name,start,stop,lo,hi), group in groups.items():
        def total(k):
            return sum(r[k] for r in group)
        weight = total('object_years')
        count = total('events')
        number = total('cohort_n')
        d = dict(case=name,start=start,stop=stop,lo=lo,hi=hi,n=len(group),
                 total_events=count, exposure=weight, pooled_per_100k=1e5*count/weight if weight else None,
                 pooled_rmst20=total('cohort_years20')/number if number else None)
        for k in ('mean_residents','density_billion_km3','events','catastrophic','g2plus','events_per_100k','rmst20'):
            d.update({k+'_'+col:v for col,v in describe(r[k] for r in group).items()})
        yield d


def study_tables(paths, frozen, seeds, out):
    metrics, shells, cohort_rows, seen = [],[],[],set()
    for path in paths:
        with gzip.open(path,'rt',encoding='utf-8') as f:
            r = json.load(f)
        h0,h1 = verify_run(r,frozen,seeds)
        case,seed = r['study']['case_name'], r['seed']
        if (case,seed) in seen:
            raise ValueError('duplicate trajectory')
        seen.add((case,seed))
        tag = dict(case=case,seed=seed)
        all_events = r['initial_event_details']+r['events']
        evs = []
        for e,c in zip(all_events,r['cohorts']):
            year = (e['t']-r['start_s'])/YEAR
            z = dict(**tag,event=c['event'],year=year,altitude=e['altitude_km'],generation=e['generation'],
                     catastrophic=e['catastrophic'],forced=year==0,band=int(band(e['altitude_km'])),
                     total=c['total'],final=c['final'],years_observed=c['years_observed'],
                     life20_sum=c['life20_sum'],lost20=c['lost20'],mean_observed=c['mean_observed'],
                     **{'remaining_'+str(y):c['remaining'].get(str(y)) for y in (1,10,20,25,50,100)})
            cohort_rows.append(z)
            if year>0:
                evs.append(z)
        shells.extend(shell_rows(tag,np.array(r['object_years_by_year']),evs))
        cloud = r['cohorts'][0] if r['initial_events'] else None
        follow = [e for e in evs if e['life20_sum'] is not None]
        n = sum(e['total'] for e in follow)
        d = dict(**tag,initial=h0['leo_10cm'],final=h1['leo_10cm'],delta_100=h1['leo_10cm']-h0['leo_10cm'],
                 delta_25_100=h1['leo_10cm']-r['history'][25]['leo_10cm'],
                 increase_25_100=int(h1['leo_10cm']>r['history'][25]['leo_10cm']),
                 controlled_initial=h0['controlled'],failed_initial=h0['failed'],controlled_end=h1['controlled'],
                 failed_end=h1['failed'],disposed=h1['disposed'],retired=h1['retired_passive'],
                 drag=h1['drag_reentries']-h0['drag_reentries'],launched=h1['launched'],
                 collisions=len(evs),collisions_10=r['history'][10]['collisions'],
                 generated=sum(e['n_fragments'] for e in all_events),secondary_products=sum(e['total'] for e in evs),
                 products_alive=h1['fragments_alive'],g2plus=r['descendant_collisions'],
                 g3plus=sum(e['generation']>=3 for e in evs),max_generation=r['max_generation'],
                 from_initial=r['initial_descendant_collisions'],direct=r['children_of_initial'],
                 rmst20=sum(e['life20_sum'] for e in follow)/n if n else None,
                 initial_cloud=cloud['total'] if cloud else None,cloud_rmst100=cloud['mean_observed'] if cloud else None,
                 cloud_remaining=cloud['final'] if cloud else None,
                 **{'cloud_'+str(y):cloud['remaining'][str(y)] if cloud else None for y in (1,10,25,50,100)})
        for g in (1,2,3):
            t=next((e['year'] for e in evs if e['generation']>=g),None)
            d.update({f't_first_g{g}':t,f'seen_g{g}':int(t is not None),f'wait100_g{g}':100 if t is None else t})
        metrics.append(d)
    if seen!={(case,seed) for case in CASES for seed in seeds}:
        raise ValueError('all 17 cases must have the same complete seed set')
    index={(r['case'],r['seed']):r for r in metrics}
    for seed in seeds:
        normal,loss,none=[index[case,seed] for case in ('closed','blackout','no_avoidance')]
        if not (normal['controlled_initial']==loss['failed_initial']==none['controlled_initial']>0
                and loss['controlled_initial']==none['failed_initial']==normal['failed_initial']==0):
            raise ValueError('loss of control incorrectly applied')
    summary, effects = [],[]
    for name in CASES:
        for key in list(metrics[0])[2:]:
            x = [index[name,s][key] for s in seeds]
            summary.append(dict(case=name,metric=key,**describe(x)))
            if name!='closed':
                y = [index['closed',s][key] for s in seeds]
                delta=[b-a for a,b in zip(y,x) if a is not None and b is not None]
                if delta:
                    effects.append(dict(case=name,reference='closed',metric=key,**interval(delta)))
    by_band = list(summarize_shells(shells))
    for file,items in [('metrics',metrics),('metrics_summary',summary),('cohorts',cohort_rows),('paired_metrics',effects),
                       ('shells',shells),('shells_summary',by_band)]:
        save_csv(out/(file+'.csv'),items)
    return metrics, by_band


def arc_check(frozen, options=None):
    """Compare Nov TLE drag forecasts to Dec GP elements, matching NORAD IDs.

    Use the end catalogue only for matching and for the final semi-major axis.
    No elements or A/M values from December are passed to the predictor.
    """
    from datetime import datetime, timezone
    from sgp4.api import Satrec
    from kessler_sim import Simulation, orbits, DragConfig
    from kessler_sim.catalogue import datetime_to_jd, mean_elements_at
    from kessler_sim.validation import TLE_DIR, PARENTS
    pipeline = Path(__file__).resolve().parents[1]/'src/data_pipeline'
    sys.path.insert(0,str(pipeline))
    from object_parameters import debris_parameters
    from process_TLE_to_json import mean_motion_decay, fitted_area_to_mass
    day = 86400.
    start = datetime_to_jd(datetime(2026,11,12,12,tzinfo=timezone.utc))
    end = frozen['epoch_jd']
    if end<=start:
        return dict(status='catalogue precedes TLE')
    seconds = (end-start)*day
    targets = {int(r['norad_id']):r for r in frozen['objects']}
    result=dict(start_utc='2026-11-12T12:00:00+00:00',end_jd=end,days=end-start,
                pipeline_sha256={f:sha(pipeline/f) for f in ('process_TLE_to_json.py','object_parameters.py')},
                solar='nominal',parents={})
    for pid,label,file in PARENTS:
        tle=(TLE_DIR/file).read_text(encoding='utf-8').splitlines()
        sample=[]
        total=0
        for title,a,b in zip(tle[::3],tle[1::3],tle[2::3]):
            sat=Satrec.twoline2rv(a,b)
            if not title.strip().endswith(' DEB') or sat.satnum==pid:
                continue
            total+=1
            if sat.jdsatepoch+sat.jdsatepochF>start:
                raise ValueError('TLE later than origin')
            first=mean_elements_at(sat,start)
            target=targets.get(sat.satnum)
            if not first or target is None:
                continue
            if datetime_to_jd(datetime.fromisoformat(target['gp_epoch_utc']))<=start:
                raise ValueError('GP evaluation predates origin')
            sample.append(dict(id=sat.satnum,name=title.strip(),elements=first[0],
                               target=target['mean_elements'][0],_decay=mean_motion_decay(sat,start)))
        if not sample:
            raise ValueError('no matched observations')
        fits=fitted_area_to_mass(sample,start)
        if options:       # the same refit to the variant's atmosphere as for the catalogue
            from kessler_sim.full_catalogue import refit_decay_am
            known=np.isfinite(fits)
            rows_=[dict(param_source='decay_fit') for x,k in zip(sample,known) if k]
            el_=np.array([x['elements'] for x,k in zip(sample,known) if k])
            fits[known]=refit_decay_am(rows_,el_,fits[known],start,options)[0]
        params=[debris_parameters(x['id'],x['name'],a) for x,a in zip(sample,fits)]
        sim=Simulation(epoch_jd=start)
        el=orbits.Elements(*np.array([x['elements'] for x in sample]).T)
        sim.table.add([x['id'] for x in sample],label,'debris',[p[3] for p in params],
                      [p[0]/2 for p in params],el,0.,am_m2_per_kg=[p[2] for p in params])
        sim.enable_drag(DragConfig(solar_cycle='nominal',stationkeeping=False,**(options or {})))
        sim.advance_drag(seconds)
        rows=sim.table.alive_rows(seconds)
        model=sim.table.elements_at(seconds,rows).a-el.a[rows]
        target=(np.array([x['target'] for x in sample])-el.a)[rows]
        # Naive continuation of the SGP4 slope available from the earlier TLE alone.
        slope=np.array([x['_decay'][2] if x['_decay'] else 0. for x in sample])
        linear=(-(2/3)*el.a/np.sqrt(orbits.MU/el.a**3)*slope*seconds)[rows]
        linear_error=np.abs(target-linear)
        error=np.abs(target-model)
        naive=np.abs(target)
        result['parents'][label]=dict(debris=total,matched=len(sample),alive_model=len(rows),
             estimated_am=sum(p[-1]=='decay_fit' for p in params),predicted_loss=len(sample)-len(rows),
             median_delta_catalogue_m=1000*float(np.median(target)),median_delta_simulated_m=1000*float(np.median(model)),
             mae_m=1000*float(np.mean(error)),static_mae_m=1000*float(np.mean(naive)),
             medae_m=1000*float(np.median(error)),static_medae_m=1000*float(np.median(naive)),
             linear_mae_m=1000*float(np.mean(linear_error)),
             linear_medae_m=1000*float(np.median(linear_error)),
             better_linear=int(np.sum(error<linear_error)),
             better=int(np.sum(error<naive)))
    return result


def analyse(out, n=10, scenario=SCENARIO):
    paths = sorted((out/'runs').glob('*.json.gz'))
    seeds = list(range(1,n+1))
    sources = provenance(scenario)
    for file,key in [('benchmark','source'), ('historical','engine'),('solar_cloud','engine')]:
        obj=json.loads((out/(file+'.json')).read_text(encoding='utf-8'))
        if not compatible(obj[key], sources, impact=file=='solar_cloud'):
            raise ValueError('different provenance: '+file)
        script = Path(__file__).with_name('validate_nine.py').read_bytes()
        script_hashes = {hashlib.sha256(b).hexdigest() for b in
                         (script, script.replace(b'\r\n', b'\n'))}
        if file!='benchmark' and obj['script_sha256'] not in script_hashes:
            raise ValueError('historical script hash mismatch')
    solar = read(out/'solar_cloud.csv')
    hist = read(out/'historical_seeds.csv')
    for rows,key,levels in ((solar,'solar',{'low','nominal','high'}),(hist,'parent',{'IRIDIUM 33','COSMOS 2251'})):
        if len(rows)!=n*len(levels) or {(int(r['seed']),r[key]) for r in rows}!={(s,x) for s in seeds for x in levels}:
            raise ValueError('different diagnostic seeds')
    if any(len({r['sha256'] for r in solar if int(r['seed'])==s})!=1 for s in seeds):
        raise ValueError('mismatched solar clouds')
    frozen = json.loads(DEFAULT_FULL_CATALOGUE.read_text(encoding='utf-8'))
    obs = frozen['objects']
    if len({r['norad_id'] for r in obs})!=len(obs) or len(obs)!=frozen['report']['counts']['exported']:
        raise ValueError('inconsistent catalogue')
    checks = audit(paths, sources)
    checks['arc_check'] = arc_check(frozen, study_physics(scenario)[1])
    checks['scenario'] = scenario
    metrics, shell = study_tables(paths,frozen,seeds,out)
    write_report(paths,out,scenario)
    save_csv(out/'differences.csv',paired(out))
    base = [a for a in metrics if a['case']=='closed']
    checks.update(blackout_verified=True,seeds=seeds,number_of_cases=len(CASES),
                  blackout_failed=base[0]['controlled_initial'],solar_pairing_verified=True,
                  epoch_utc=frozen['report']['epoch_utc'],gp_epoch_range=[f(q['gp_epoch_utc'] for q in obs) for f in (min,max)],
                  gp_rows=len(obs),gp_unique=True,source_inputs=frozen['report']['inputs'],
                  catalogue_sha256=sources[DEFAULT_FULL_CATALOGUE.name],
                  solar_cloud_runs=len(solar),historical_runs=n,
                  raw_hashes={p.name:sha(p) for p in paths},
                  analysis_python=platform.python_version(),runtime=platform.platform(),
                  scripts={p.name:sha(p) for p in [Path(__file__),Path(__file__).with_name('audit_study.py'),
                           Path(__file__).with_name('report_nine.py'), Path(__file__).with_name('validate_nine.py')]})
    dump(out/'audit.json',checks)
    from report_nine import render
    render(out)
    print(checks['runs'],'complete, including',checks['snapshots'],'population checks')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    study_options(p)
    p.add_argument('--seeds',type=int,default=10)
    a=p.parse_args()
    if a.seeds<2:
        p.error('at least two seeds')
    scenario, out = study_paths(a)
    analyse(out,a.seeds,scenario)
