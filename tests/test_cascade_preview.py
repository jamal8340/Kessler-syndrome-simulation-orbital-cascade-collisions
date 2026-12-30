import asyncio
import numpy as np
import pytest
from kessler_sim import Simulation
from kessler_sim.breakup import BreakupParams
from kessler_sim.cascade import CubeConfig, DAY, sample_pairs, run_batch
from kessler_sim.cascade_preview import initial_impact, event_lineage, CascadePreviewServer
from kessler_sim.client import BackendConnection


def test_initial_impact_physical_state():
    s = Simulation()
    ev = initial_impact(s, altitude_km=800, speed_kms=10, mass_a_kg=9000, mass_b_kg=1000, max_fragments=40)
    assert ev.separation_km == pytest.approx(0, abs=1e-8)
    assert ev.v_rel_kms == pytest.approx(10)
    assert np.linalg.norm(ev.position_km)-6371 == pytest.approx(800)
    assert ev.catastrophic and ev.mass_a_kg == 9000 and ev.mass_b_kg == 1000
    assert s.table.is_alive(s.table.row(ev.id_a),ev.t-1)
    assert not s.table.is_alive(s.table.row(ev.id_a),ev.t)
    assert len(ev.fragment_ids)>0
    assert not s.table.is_alive(s.table.row(ev.fragment_ids[0]),ev.t-1)
    with pytest.raises(ValueError): initial_impact(s)


@pytest.mark.parametrize('kwargs',[{'altitude_km':100},{'altitude_km':float('nan')},{'mass_a_kg':-1},{'speed_kms':30},{'t':0}])
def test_invalid_impact(kwargs):
    s=Simulation()
    with pytest.raises(ValueError): initial_impact(s,**kwargs)
    assert not len(s.table) and not s.events


def test_ancestry_from_ids_not_names():
    s=Simulation(); ev=initial_impact(s,max_fragments=60)
    f1,f2=ev.fragment_ids[:2]
    t=ev.t+1
    second=s.trigger_breakup(int(f1),int(f2),t, BreakupParams(impact_speed_kms=10,max_fragments=30,seed=7))
    lineage=event_lineage(s,1)
    assert lineage[0]['generation']==1 and not lineage[0]['descends_from_initial']
    assert lineage[1]['generation']==2 and lineage[1]['parent_event_ids']==[0]
    assert lineage[1]['descends_from_initial'] and lineage[1]['origin']=='statistical_cube'


def test_avoidance_sensitivity():
    ids=[1,2,3]; r=np.zeros((3,3)); v=np.array([[0,0,0],[1,0,0],[2,0,0]])
    def sample(avoid, flags):
        return sample_pairs(ids,r,v,[1]*3,[-1]*3,CubeConfig(grid='fixed',active_pair_avoidance=avoid),np.random.default_rng(1),intact_active=flags)
    base=sample(0,[1,1,0]); filtered=sample(1,[1,1,0]); half=sample(.5,[1,1,0])
    assert filtered.candidate_count==base.candidate_count==3
    assert filtered.expected_intensity==pytest.approx(base.expected_intensity*.75)
    assert half.expected_intensity==pytest.approx(base.expected_intensity*.875)
    assert sample(1,[1,0,0]).expected_intensity==base.expected_intensity


def test_cascade_replay_websocket():
    async def run():
        s=Simulation(); ev=initial_impact(s,max_fragments=40)
        s.enable_drag(t=ev.t)
        report=run_batch(s,CubeConfig(seed=1,step_s=DAY),DAY,start_s=ev.t, max_catalogue=1)
        assert not report['completed'] and report['initial_events']==1
        assert report['initial_event_details'][0]['event_id']==0
        # A limit at initial population is a valid partial replay.
        server=await CascadePreviewServer(s,report,port=0,rate_hz=5).start()
        try:
            async with BackendConnection(f'ws://127.0.0.1:{server.port}') as c:
                hello=await c.request('hello')
                assert hello['cascade_preview']['status']=='max_catalogue'
                assert hello['drag_preview']['end_s']==ev.t
                assert hello['drag_preview']['reentry_events'] == [
                    {'id': int(oid), 't_s': float(t)} for oid, t in
                    sorted(s.reentries.items(), key=lambda item: (item[1], item[0]))]
                assert ev.id_a not in [x['id'] for x in hello['drag_preview']['reentry_events']]
                assert ev.id_b not in [x['id'] for x in hello['drag_preview']['reentry_events']]
                assert hello['events'][0]['generation']==1
                before=await c.wait_for_state(lambda x:x['t']==0)
                a=s.table.row(ev.id_a); f=s.table.row(ev.fragment_ids[0])
                assert np.isfinite(before['positions'][a]).all() and np.isnan(before['positions'][f]).all()
                await c.request('seek',t=ev.t)
                after=await c.wait_for_state(lambda x:x['t']==ev.t)
                assert np.isnan(after['positions'][a]).all() and np.isfinite(after['positions'][f]).all()
                assert (await c.request('object_info',id=int(ev.fragment_ids[0]),qa=True))['alive']
                assert (await c.request('trigger_breakup',id_a=1,id_b=2))['type']=='error'
                await c.request('seek',t=0)
                async with BackendConnection(f'ws://127.0.0.1:{server.port}') as again:
                    await again.request('hello'); restored=await again.wait_for_state()
                    np.testing.assert_array_equal(restored['positions'],before['positions'])
            assert len(s.events)==1 and s.drag_time==report['end_s']
        finally:
            await server.close()
    asyncio.run(run())


def test_pause_at_events_and_resume():
    from kessler_sim.cascade_preview import CascadeClock
    c=CascadeClock(100,[10,20,20,30],True)
    c.set_speed(50); c.play()
    assert c.advance(1)==10 and not c.running
    c.play(); assert c.advance(1)==20 and not c.running
    c.play(); assert c.advance(1)==30 and not c.running
    c.play(); assert c.advance(2)==100 and not c.running
    c.seek(0); c.play(); assert c.advance(1)==10
    c.seek(25); c.set_speed(-10); c.play(); assert c.advance(1)==15 and c.running


def test_sampled_event_replay_and_origin():
    from test_cascade import make_sim
    async def run():
        s=make_sim()
        # Artificially large cross sections for a deterministic test hit only.
        s.table.radius_m[:]=10000; s.table.am_m2_per_kg[:]=.001
        s.enable_drag()
        cfg=CubeConfig(cube_km=1,step_s=.001,seed=5,grid='fixed',max_fragments=40)
        report=run_batch(s,cfg,.001,progress_every_days=0)
        assert report['secondary_collisions']==1
        ev,=s.events
        server=await CascadePreviewServer(s,report,port=0,pause_at_events=True).start()
        try:
            async with BackendConnection(f'ws://127.0.0.1:{server.port}') as c:
                hello=await c.request('hello')
                assert hello['cascade_preview']['pause_at_events']
                assert hello['events'][0]['origin']=='statistical_cube'
                assert hello['events'][0]['generation']==1
                initial=await c.wait_for_state(lambda x:x['t']==0)
                assert np.isfinite(initial['positions'][:2]).all()
                assert np.isnan(initial['positions'][2:]).all()
                await c.request('seek',t=ev.t)
                state=await c.wait_for_state(lambda x:x['t']==ev.t)
                assert np.isnan(state['positions'][:2]).all()
                assert np.isfinite(state['positions'][2:]).all()
        finally:
            await server.close()
    asyncio.run(run())


@pytest.mark.parametrize('altitude',[500,800,1000])
@pytest.mark.parametrize('seed',[1,2])
def test_parental_synthetic_impact_uses_both_physical_classes(altitude,seed):
    from kessler_sim.breakup import BreakupConfig
    s=Simulation(config=BreakupConfig(am_model='parental',track_residual_remnants=True,
                                     max_fragments=60000))
    ev=initial_impact(s,altitude_km=altitude,seed=seed,l_min_m=.1)
    assert ev.delta_v_diagnostics['am_parent_types']==['RB','SC']
    assert ev.delta_v_diagnostics['am_model_effective']=='parental'
    assert not s.table.maneuverable[s.table.row(ev.id_a)]
    for parent in (ev.id_a,ev.id_b):
        assert np.count_nonzero(ev.fragment_origin_ids==parent)>10
    assert ev.tracked_mass_kg+ev.lost_mass_kg+ev.untracked_mass_kg==pytest.approx(10000.)
    assert ev.cm_energy_after_j<=ev.cm_energy_before_j*(1+1e-8)
    assert ev.cm_momentum_error_kg_kms<1e-6
