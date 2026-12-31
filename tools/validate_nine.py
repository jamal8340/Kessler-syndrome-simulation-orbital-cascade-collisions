"""Empirical challenge of the existing model, plus a matched solar-cycle experiment.

Run from the Python project root. Only source snapshots included in the project
are read. No historical counts affect a parameter or a Monte Carlo trajectory.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import tempfile

import numpy as np
from sgp4.api import Satrec

from validate_historical_modes import (TLE_DIR, VALIDATIONS, distances, event_metrics,
                                       load_real_debris, variant_spec)
from validate_historical_survival import surviving_population
from collision_physics.fragmentation import expected_fragment_count
from kessler_sim import Simulation, BreakupConfig, load_scenario
from kessler_sim.catalogue import datetime_to_jd
from kessler_sim.cascade_preview import initial_impact
from kessler_sim.drag import DragConfig, DAY, OBS_FILE
from kessler_sim.scenario import resolve, study_physics
from kessler_sim.study import START, YEAR, DEFAULT_FULL_CATALOGUE, SCENARIO, provenance, study_options, study_paths
from kessler_sim.study_report import save_csv

NAME = 'iridium_cosmos_2009'
PARENTS = VALIDATIONS[NAME]['parents']
EPOCHS = ('2013-01-01', '2016-01-01', '2026-11-12')
ODQN = 'https://www.orbitaldebris.jsc.nasa.gov/quarterly-news/pdfs/'
# First two columns are cumulative catalogued, last two still orbiting by parent.
OBS = {
    '2013': dict(url=ODQN+'odqnv17i1.pdf', page=5, catalogued=[598,1603], orbiting=[479,1342],
                 sha256='138fa7f0bcfe5786df85ff5aa76ea01daa360cb290308671dded9db53e388e50'),
    '2016': dict(url=ODQN+'odqnv20i1-2.pdf', page=6, catalogued=[628,1668], orbiting=[364,1141],
                 sha256='add07a3d6e3beaefd000df8b44b10bb947db323376b5713feb3194c92fd6a644')
}


def sha(f):
    return hashlib.sha256(Path(f).read_bytes()).hexdigest()


def debris_only(path, pid, target):
    """Keep distinct DEB entries. Parent IDs may be associated with large remnants."""
    lines = [s.strip() for s in path.read_text(encoding='utf-8').splitlines() if s.strip()]
    if len(lines)%3:
        raise ValueError('incomplete 3LE record')
    seen, keep, excluded = set(), [], []
    for i in range(0,len(lines),3):
        title, a, b = lines[i:i+3]
        if not (a.startswith('1 ') and b.startswith('2 ') and a[2:7] == b[2:7]):
            raise ValueError('malformed element pair')
        sat = Satrec.twoline2rv(a,b)
        if sat.satnum in seen:
            raise ValueError('duplicate satellite')
        seen.add(sat.satnum)
        if sat.satnum == pid or not title.endswith(' DEB'):
            excluded.append(sat.satnum)
        else:
            keep.extend((title,a,b))
    target.write_text('\n'.join(keep)+'\n', encoding='utf-8')
    cloud = load_real_debris(target)
    return cloud, dict(group_size=len(seen), debris=cloud.count, excluded=excluded,
                       epochs=cloud.epoch, file=path.name, sha256=sha(path))


def stats(xs):
    a = np.asarray(list(xs),float)
    if not len(a) or not np.isfinite(a).all():
        raise ValueError('missing or nonfinite observation')
    return dict(n=len(a), mean=float(a.mean()), sd=float(a.std(ddof=1)) if len(a)>1 else None,
                min=float(a.min()), max=float(a.max()))


def variant_physics(scenario):
    """Breakup overrides and drag options of a study variant; V1 keeps its original settings."""
    breakup, options = study_physics(scenario)
    return ({} if scenario == SCENARIO else breakup), options


def historical(directory, seeds, scenario=SCENARIO):
    breakup, options = variant_physics(scenario)
    source = resolve(NAME)
    spec = json.loads(source.read_text(encoding='utf-8'))
    obs, real, results, log, bins = {}, {}, [], [], []
    edges = np.r_[-np.inf, np.arange(300,1401,50), np.inf]
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        for i,(pid,label,file) in enumerate(PARENTS):
            real[pid], meta = debris_only(TLE_DIR/file, pid, tmp/file)
            obs[pid] = dict(**meta, parent=label,
                            y2013=OBS['2013']['orbiting'][i], y2016=OBS['2016']['orbiting'][i],
                            y2026=real[pid].count)
        for seed in seeds:
            variant = variant_spec(spec, NAME, 'parental_remnants', seed)
            variant.update(breakup)
            test = tmp/'test.json'
            test.write_text(json.dumps(variant),encoding='utf-8')
            sim = load_scenario(test)
            event = sim.events[0]
            m = event_metrics(event)
            if m['invariant_violation'] or abs(event.l_min_m-.10)>1.e-10:
                raise RuntimeError('invalid historical breakup')
            log.append(dict(seed=seed, **m, speed_kms=event.v_rel_kms, altitude_km=event.summary()['altitude_km'],
                            expected_sbm=int(event.n_expected)))
            data = {pid:dict(seed=seed,parent=name,initial=surviving_population(sim,event,pid,event.t).count)
                    for pid,name,_ in PARENTS}
            sim.enable_drag(DragConfig(stationkeeping=False,solar_cycle='observed',max_step_s=10*DAY,
                                       **options), t=event.t)
            for date in EPOCHS:
                epoch = datetime.fromisoformat(date).replace(tzinfo=timezone.utc)
                end = (datetime_to_jd(epoch)-sim.epoch_jd)*DAY
                sim.advance_drag(end)
                for pid in data:
                    pred = surviving_population(sim,event,pid,end)
                    data[pid]['y'+date[:4]] = pred.count
                    if date!=EPOCHS[-1]:
                        continue
                    d = data[pid]
                    if not d['initial']>=d['y2013']>=d['y2016']>=d['y2026']>0:
                        raise ValueError('non-monotone population')
                    d['ratio_13_16'] = d['y2016']/d['y2013']
                    d['ratio_16_26'] = d['y2026']/d['y2016']
                    d['scaled_2026_from_2016'] = obs[pid]['y2016']*d['ratio_16_26']
                    for key in ('perigee_km','apogee_km','inclination_deg','height_km'):
                        def values(p):
                            return ((p.perigee_km+p.apogee_km)/2 if key=='height_km' else getattr(p,key))
                        a,b = values(pred), values(real[pid])
                        dis = distances(a,b)
                        d[key+'_ks'] = dis['ks']
                        d[key+'_w1'] = dis['wasserstein']
                        d[key+'_median'] = float(np.median(a))
                        obs[pid][key+'_median'] = float(np.median(b))
                        if key=='height_km':
                            counts, actual = np.histogram(a,edges)[0],np.histogram(b,edges)[0]
                            for lo,hi,c,r in zip(edges,edges[1:],counts,actual):
                                bins.append(dict(seed=seed,parent=d['parent'],lower_km=lo,upper_km=hi,
                                                 model=int(c),tle=int(r)))
                    results.append(d)
            print('Iridium / Cosmos',seed,[r['y2026'] for r in data.values()],flush=True)
    masses = [obj['mass_kg'] for obj in spec['objects']]
    output = dict(epochs=EPOCHS, n_seeds=len(seeds), case=NAME, mode='parental_remnants',
                  solar='observed, 81 days', solar_sha256=sha(OBS_FILE), max_step_days=10,
                  references=OBS, observations=obs, input_sha256=sha(source), script_sha256=sha(__file__),
                  engine=provenance(scenario), scenario=scenario, parents={}, event={}, mass_kg=masses,
                  sbm_above_10cm=expected_fragment_count(sum(masses),.1))
    for pid,label,_ in PARENTS:
        output['parents'][pid]={k:stats(r[k] for r in results if r['parent']==label)
                                for k in results[0] if k not in ('seed','parent')}
    output['event']={k:stats(r[k] for r in log) for k in log[0] if k!='seed'}
    save_csv(directory/'historical_seeds.csv',results)
    save_csv(directory/'historical_events.csv',log)
    save_csv(directory/'historical_height.csv',bins)
    (directory/'historical.json').write_text(json.dumps(output,indent=2,allow_nan=False)+'\n',
                                               encoding='utf-8')


def matched_cloud(directory, seeds, fast, scenario=SCENARIO):
    """Re-use the exact 800 km impact, no third bodies, changing only solar forcing."""
    jd = json.loads(DEFAULT_FULL_CATALOGUE.read_text(encoding='utf-8'))['epoch_jd']
    rows = []
    breakup, options = variant_physics(scenario)
    settings = dict(am_model='parental', track_residual_remnants=True) | breakup
    for seed in seeds:
        reference = None
        for level in ('low','nominal','high'):
            sim = Simulation(epoch_jd=jd, config=BreakupConfig(max_fragments=60000, **settings))
            ev = initial_impact(sim,t=START,seed=seed,l_min_m=.1)
            key = hashlib.sha256()
            for a in (ev.fragment_ids,ev.fragment_mass_kg,ev.fragment_dv_kms,
                      sim.table.am_m2_per_kg,sim.table.elements.a,sim.table.elements.e):
                key.update(a.tobytes())
            if reference and reference != key.hexdigest():
                raise RuntimeError('unmatched fragments')
            reference = key.hexdigest()
            sim.fast_forward = fast
            sim.enable_drag(DragConfig(solar_cycle=level,stationkeeping=False,**options),t=START)
            sim.advance_drag(START+100*YEAR)
            tb = sim.table
            duration = (tb.t_destroyed[[tb.row(i) for i in ev.fragment_ids]]-START)/YEAR
            rows.append(dict(seed=seed,solar=level,sha256=reference,initial=len(duration),
                rmst100_y=np.minimum(duration,100).mean(),rmst20_y=np.minimum(duration,20).mean(),
                **{'remaining_'+str(y):np.count_nonzero(duration>y) for y in (1,10,25,50,100)}))
        print('800 km',seed,[r['remaining_100'] for r in rows[-3:]],flush=True)
    save_csv(directory/'solar_cloud.csv',rows)
    (directory/'solar_cloud.json').write_text(json.dumps(dict(engine=provenance(scenario),
        script_sha256=sha(__file__), fast=fast, seeds=list(seeds), months=1200, altitude_km=800,
        masses_kg=[9000,1000],v_rel_kms=10, l_min_m=.1, interactions=False,
        summary={s:{k:stats(r[k] for r in rows if r['solar']==s)
                    for k in rows[0] if k not in ('solar','seed','sha256')}
                 for s in ('low','nominal','high')}),indent=2,allow_nan=False)+'\n',encoding='utf-8')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    study_options(p)
    p.add_argument('--seeds',type=int,default=10)
    p.add_argument('--fast',action='store_true',help='accelerate solar forecast only')
    p.add_argument('--part',choices=['historical','solar','both'],default='both')
    a = p.parse_args()
    if a.seeds < 1:
        p.error('seeds must be positive')
    scenario, a.out = study_paths(a)
    a.out.mkdir(exist_ok=True,parents=True)
    seeds = range(1,a.seeds+1)
    if a.part!='solar':
        historical(a.out,seeds,scenario)
    if a.part!='historical':
        matched_cloud(a.out,seeds,a.fast,scenario)
