from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import pytest

from kessler_sim import orbits, Simulation
from kessler_sim.cascade import (CubeConfig, DAY, YEAR, sample_pairs, run_batch, sphere_pairs,
                                 check_args, build_parser)
from kessler_sim.catalogue import datetime_to_jd
from kessler_sim.drag import DragConfig, observed_table, solar_flux
from kessler_sim import fast_drag
from kessler_sim.failures import failed_by
from kessler_sim.missions import Missions, schedule
from kessler_sim.study import CASES, START, simulate
from kessler_sim.study_report import cascade_signal, offspring, extract, summarize
from kessler_sim.study_replay import build_server


def example(n=12, controlled=True):
    s = Simulation(epoch_jd=2461405.39900547)
    a = orbits.R_MEAN + np.linspace(400., 1300., n)
    q = np.arange(n)*.21
    s.table.add(np.arange(1,n+1), 'TEST', 'active' if controlled else 'debris', 300., .6,
                 orbits.Elements(a,np.linspace(.0001,.02,n),q*.04,q,q*.14,q),0.,
                 am_m2_per_kg=.01, maneuverable=controlled)
    return s


def test_observed_f107_has_calendar_dates_no_wrap_and_no_forecast():
    jd, flux = observed_table()
    assert len(jd)==7667-80 and np.diff(jd).min()==1.
    start = datetime_to_jd(datetime(2006,2,10,tzinfo=timezone.utc))
    assert jd[0] == start
    c = DragConfig(solar_cycle='observed',epoch_jd=start)
    assert solar_flux(c, .5*DAY)==pytest.approx((flux[0]+flux[1])/2)
    assert 60 < flux.min() < 80 < 170 < flux.max()
    with pytest.raises(ValueError): solar_flux(c,-DAY)
    with pytest.raises(ValueError): solar_flux(c,30*YEAR)
    with pytest.raises(ValueError): DragConfig(f107=90,solar_cycle='observed')


@pytest.mark.parametrize('kernel',[None,10.])
def test_one_controlled_object_protects_only_mixed_pairs(kernel):
    def risk(controlled, avoidance):
        cfg=CubeConfig(encounter_radius_km=kernel, single_avoidance=avoidance,active_pair_avoidance=.5)
        return sample_pairs([1,2],np.zeros((2,3)),[[1,2,3],[2,3,4]],[1,1],[-1,-1],
                            cfg,np.random.default_rng(42),intact_active=controlled).expected_intensity
    raw=risk([False,False],1.)
    assert raw>0 and risk([False,True],.9)==pytest.approx(.1*raw)
    assert risk([True,False],1.)==0.
    assert risk([True,True],1.)==pytest.approx(.5*raw)
    with pytest.raises(ValueError): CubeConfig(single_avoidance=1.1)


def test_cli_accepts_remnants_and_single_avoidance():
    cfg,_,_=check_args(build_parser().parse_args(['--scenario','catalogue_full_remnants',
                    '--initial-impact','--single-avoidance','.8']))
    assert cfg.single_avoidance==.8


def test_birth_times_disposal_and_controlled_lifetime():
    s=example()
    new, disposed, ends, abandoned=schedule(s, Missions(launches=2,launch_years=2,annual_failure=0.,
                                                       disposal=1.,lifetime=2.),7,START)
    tb=s.table
    assert len(disposed)==16 and len(abandoned)==0
    assert not tb.alive_mask(START)[new].any()
    assert tb.alive_mask(START+YEAR)[new].sum()==2
    assert tb.alive_mask(START+3*YEAR)[new].sum()==2
    assert not tb.alive_mask(START+4*YEAR).any()
    assert np.all(tb.t_destroyed[disposed]==ends)
    assert np.all(tb.t_created[new]<tb.t_destroyed[new])
    assert len(set(tb.ids))==len(tb)


def test_loss_of_control_is_distinct_from_planned_retirement():
    for fail in [0.,1.]:
        s=example()
        _,dis,_,ab=schedule(s,Missions(disposal=0.,lifetime=.1,annual_failure=fail),1,START)
        assert not len(dis) and len(ab)==12*(1-fail)
        s.enable_drag(t=START)
        t=START+.2*YEAR
        s.advance_drag(t)
        assert failed_by(s.table,t)==int(fail*12)
        assert not s.table.controlled(t).any()
        assert (s.table.elements_at(t).a < s.table.elements.a).all()


def test_common_initial_cohort_is_reproducible_across_launch_rates():
    a,b=example(),example()
    schedule(a,Missions(),2,START)
    schedule(b,Missions(launches=10),2,START)
    for k in ('t_failure','t_retired','t_destroyed'):
        np.testing.assert_array_equal(getattr(a.table,k),getattr(b.table,k)[:12])


def test_generation_alone_or_injections_do_not_trigger_signal():
    history={y:100+y for y in range(35)}
    assert cascade_signal(history,[(5,2),(15,2)],0) is None
    assert cascade_signal(history,[(5,2),(15,3)],0)==20
    assert cascade_signal(history,[(5,2),(15,3)],10) is None
    assert cascade_signal({y:100-y for y in history},[(5,2),(15,3)],0) is None


def test_equal_followup_with_shared_parent_and_right_censoring():
    events=[dict(event_id=i,year=y,parent_event_ids=p)
            for i,(y,p) in enumerate([(0,[]),(2,[]),(18,[0,1]),(21,[0]),(39,[2])])]
    assert offspring(events,10)==(0,None)
    assert offspring(events,23)==(2,.5)
    assert offspring(events,40)==(3,pytest.approx(1/3))


def test_partial_results_never_filled_for_later_horizons(tmp_path,monkeypatch):
    s=example()
    monkeypatch.setattr('kessler_sim.study.load_scenario', lambda name:s)
    _,r=simulate(CASES['closed'],1,1)
    r['study']={'case_name':'closed'}
    run,annual,_,_=extract(r)
    table=summarize([run],annual)
    assert table[0]['n']==1 and table[1]['n']==0 and table[1]['alive_mean'] is None
    server=build_server(s,r,'closed',directory=tmp_path)
    assert server.metadata['study']['checkpoints'][-1]['leo']==annual[-1]['leo_10cm']
    assert server.metadata['study']['ensemble']==[]


@pytest.mark.skipif(not fast_drag.LIBRARY.exists(),reason="optional C++ backend")
@pytest.mark.parametrize('radius',[1.,15.,20.])
def test_native_exact_neighbours_with_duplicate_and_boundary_points(radius):
    rng=np.random.default_rng(4)
    r=rng.uniform(-20,20,(5000,3))*radius
    r[:5]=np.array([[0,0,0],[1,0,0],[0,0,0],[-1,0,0],[0,-1,0]])*radius
    ids=rng.permutation(len(r))
    np.testing.assert_array_equal(fast_drag.sphere_pairs(ids,r,radius),sphere_pairs(ids,r,radius))


@pytest.mark.skipif(not fast_drag.LIBRARY.exists(),reason="optional C++ backend")
@pytest.mark.parametrize('solar',['low','nominal','high'])
def test_native_drag_matches_reference_through_reentry_and_cycle_repeat(solar):
    ref,fast=example(controlled=False),example(controlled=False)
    fast.fast_forward=True
    for s in [ref, fast]:
        s.enable_drag(DragConfig(solar_cycle=solar))
    for t in (DAY, YEAR, 22*YEAR):
        for s in [ref,fast]:
            s.advance_drag(t)
        assert fast.reentries==pytest.approx(ref.reentries,rel=1e-8,abs=.002)
        rows=ref.table.alive_rows(t)
        a,b=[s.table.elements_at(t,rows) for s in [ref,fast]]
        for k in orbits.Elements.FIELDS:
            np.testing.assert_allclose(getattr(a,k),getattr(b,k),rtol=1e-9,atol=1e-7)
    with pytest.raises(ValueError): fast.truncate_after(0)
