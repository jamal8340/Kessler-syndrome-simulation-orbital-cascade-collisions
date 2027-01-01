"""Scientific regression tests for the 9 studies; no access to the private GP file needed."""
from dataclasses import replace
from pathlib import Path
import sys

import numpy as np
import pytest

from kessler_sim import orbits, Simulation
from kessler_sim.cascade import CubeConfig, run_batch, YEAR
from kessler_sim.measurements import EDGES, Exposure, band
from kessler_sim.study import CASES, START, prepare, simulate
from kessler_sim.study_report import extract, summarize

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
from analyse_nine import describe, interval, shell_rows, summarize_shells
from validate_nine import debris_only, PARENTS, TLE_DIR
import v3_synthetic as synthetic


def fixture():
    sim = Simulation(epoch_jd=2461405.39900547)
    a = orbits.R_MEAN + np.array([139,500,700,1400,35786,800])
    z = np.zeros(len(a))
    sim.table.add(np.arange(1,7),'X',['active']*5+['debris'],300.,.6,
                  orbits.Elements(a,z,z,z,z,z),0.,am_m2_per_kg=.01,maneuverable=True)
    return sim


def test_blackout_includes_geo_and_omits_subthreshold_satellites(monkeypatch, tmp_path):
    # The report hashes the catalogue file; the private one is absent on a fresh clone.
    synthetic.use(monkeypatch.setattr, synthetic.catalogue(tmp_path / 'catalogue_full.json', n=3))
    monkeypatch.setattr('kessler_sim.study.load_scenario',lambda _:fixture())
    sim,r=simulate(CASES['blackout'],1,1)
    assert r['failures']['satellites']==5
    assert (sim.table.t_failure[:5]==START).all()
    assert np.isinf(sim.table.t_failure[-1])
    for h in r['history']:
        assert h['failed']==4 and h['controlled']==h['disposed']==h['retired_passive']==0
    assert not sim.table.controlled(START).any()
    assert sim.table.elements_at(START+YEAR,[1]).a[0]<sim.table.elements.a[1]
    assert sim.table.elements_at(START+YEAR,[4]).a[0]==sim.table.elements.a[4]
    from kessler_sim.study_replay import build_server
    assert build_server(sim,r,'blackout').metadata['stationkeeping'] is False
    with pytest.raises(ValueError):
        prepare(replace(CASES['closed'],blackout=True),1)


def test_no_avoidance_does_not_change_mission_schedule(monkeypatch):
    monkeypatch.setattr('kessler_sim.study.load_scenario',lambda _:fixture())
    ctrl,_,_=prepare(CASES['closed'],1)
    none,cfg,_=prepare(CASES['no_avoidance'],1)
    assert cfg.single_avoidance==cfg.active_pair_avoidance==0
    for attr in ('t_failure','t_retired','t_created','t_destroyed'):
        np.testing.assert_array_equal(getattr(none.table,attr),getattr(ctrl.table,attr))
    assert none.table.controlled(START,none.table.alive_rows(START)).sum()==4


def test_configuration_matches_protocol():
    assert len(CASES)==17
    for name,p in [('no_avoidance',0),('avoid_50',.5),('avoid_90',.9),('avoid_99',.99),('avoid_999',.999)]:
        assert CASES[name]==replace(CASES['closed'],avoid_one=p,avoid_two=p)
    assert {c.impact_km for c in CASES.values() if c.impact}=={500,800,1000}
    assert {c.minimum for c in CASES.values()}=={.1}
    assert all(c.missions.launch_years==10 for c in CASES.values())
    assert {c.missions.launches for c in CASES.values()}=={0,1500,3000}


def test_instrumentation_conserves_exposure_without_perturbing_draws():
    a,b=fixture(),fixture()
    cfg=CubeConfig(seed=5, step_s=YEAR/6,encounter_radius_km=20.)
    obs=Exposure()
    r=run_batch(a,cfg,YEAR,start_s=START,observer=obs)
    ref=run_batch(b,cfg,YEAR,start_s=START)
    assert {k:v for k,v in r.items() if k!='elapsed_s'}=={k:v for k,v in ref.items() if k!='elapsed_s'}
    obs.finish(a,r)
    assert sum(r['object_years_by_year'][0])==pytest.approx(6)
    assert np.array_equal(band([299,300,499.999,500,700,899,900,1100,1300,2000]),
                          [0,1,1,2,3,3,4,5,6,7])


def test_exposure_is_instantaneous_not_axis():
    obs=Exposure()
    for i,alt in enumerate([450,800]):
        obs((i+.5)*YEAR/2,YEAR/2,np.array([[orbits.R_MEAN+alt,0,0]]))
    r=dict(start_s=0,end_s=YEAR,simulated_years=1)
    obs.finish(fixture(),r)
    np.testing.assert_allclose(r['object_years_by_year'],[[0,.5,0,.5,0,0,0,0]])


def test_rate_and_followup_exclude_incomplete_observations():
    exposure=np.zeros((100,len(EDGES)))
    exposure[:,3]=10
    ev=dict(year=10,band=3,total=2,life20_sum=36,generation=1,catastrophic=False)
    rows=list(shell_rows(dict(case='a',seed=1),exposure,[ev,dict(ev,year=99,life20_sum=None)]))
    rows=[r for r in rows if r['start']==0 and r['stop']==100]
    assert rows[3]['events']==2 and rows[3]['events_per_100k']==200
    assert rows[3]['rmst20']==18 and rows[3]['cohort_n']==2
    assert rows[0]['events_per_100k'] is None
    d=list(summarize_shells([rows[3],dict(rows[3],object_years=3000,events=0,events_per_100k=0)]))[0]
    assert d['pooled_per_100k']==50 and d['events_per_100k_mean']==100


def test_small_sample_and_zero_variance():
    assert describe([None,None])['mean'] is None
    assert interval([1])['low'] is None
    assert interval([1,1])['high']==1
    assert describe([0,2])['sd']==pytest.approx(np.sqrt(2))


@pytest.mark.parametrize('idx,size',[(0,108),(1,580)])
def test_historical_sample_excludes_original_ids(tmp_path,idx,size):
    pid,_,f=PARENTS[idx]
    cloud,d=debris_only(TLE_DIR/f,pid,tmp_path/'sample.tle')
    assert d['excluded']==[pid] and cloud.count==size
    duplicate=tmp_path/'duplicates.tle'
    duplicate.write_bytes((TLE_DIR/f).read_bytes()*2)
    with pytest.raises(ValueError):
        debris_only(duplicate,pid,tmp_path/'sample.tle')


def test_recording_and_moments_for_same_seed_pair(monkeypatch):
    monkeypatch.setattr('kessler_sim.study.load_scenario',lambda _:fixture())
    runs,annual=[],[]
    for seed in (1,2):
        _,r=simulate(CASES['closed'],seed,1)
        r['study']={'case_name':'closed'}
        run,series,_,_=extract(r)
        runs.append(run)
        annual.extend(series)
    row=summarize(runs,annual)[0]
    assert row['generated_mean']==0 and row['collisions_sd']==0 and row['n']==2
    assert row['drag_new_mean']==0


def test_short_arc_uses_later_catalogue_only_as_target():
    from analyse_nine import arc_check
    from sgp4.api import Satrec
    targets=[]
    for _,_,file in PARENTS:
        tle=(TLE_DIR/file).read_text().splitlines()
        sat=Satrec.twoline2rv(tle[4],tle[5])
        targets.append(dict(norad_id=sat.satnum,gp_epoch_utc='2026-12-27T00:00:00+00:00',
                            mean_elements=[7150.]))
    data=dict(epoch_jd=2461405.39900547,objects=targets)
    before=arc_check(data)['parents']
    for entry in targets:
        entry.update(mean_elements=[7200.],am_m2_per_kg=30.)
    after=arc_check(data)['parents']
    for label in before:
        assert before[label]['matched']==1
        assert before[label]['median_delta_simulated_m']==after[label]['median_delta_simulated_m']
        assert after[label]['median_delta_catalogue_m']-before[label]['median_delta_catalogue_m']==pytest.approx(50000)
