import asyncio
import numpy as np
import pytest
from kessler_sim import orbits
from kessler_sim.earth import earth_rotation_at
from kessler_sim.orbit_qa import diagnostics
from kessler_sim.drag_preview import prepare_preview, DragPreviewServer
from kessler_sim.server import SimulationServer
from kessler_sim.client import BackendConnection
from test_drag import simulation, DAY

@pytest.mark.parametrize('ndot', [0., 1e-11])
def test_normal_forecast_matches_original_propagator(ndot):
    sim = simulation(ndot=ndot, e=.08)
    t = 2*DAY
    qa = diagnostics(sim, 1, t, 3)
    pts = np.array(qa['forecast_points_km'])
    times = np.linspace(t, qa['forecast_end_s'], len(pts))
    expected = [sim.table.states(x, [0])[0][0] for x in times]
    np.testing.assert_allclose(pts, expected, atol=1e-8)
    assert len(qa['initial_orbit_points_km']) == 257
    assert qa['reentry'] is None
    assert qa['forecast_model'] == 'analytic_no_explicit_drag'


def test_drag_forecast_reentry_and_rotation():
    sim = prepare_preview(simulation(e=.08, am=.2), 1.)
    end = sim.reentries[1]
    t = end - 1200
    qa = diagnostics(sim, 1, t, 6)
    assert t < qa['forecast_end_s'] < end
    np.testing.assert_allclose(qa['forecast_points_km'][-1], sim.table.states(qa['forecast_end_s'], [0])[0][0])
    assert qa["forecast_history"][-1][0] == qa["forecast_end_s"]
    assert qa["forecast_history"][-1][1] == pytest.approx(150, abs=.001)
    event = qa['reentry']
    assert event['t_s'] == end
    fixed = np.array(event['earth_fixed_unit'])
    angle = earth_rotation_at(sim, end)
    c, s = np.cos(angle), np.sin(angle)
    inertial = np.array([c*fixed[0]-s*fixed[1], s*fixed[0]+c*fixed[1], fixed[2]])
    state = sim.table.states(np.nextafter(end, -np.inf), [0])[0][0]
    np.testing.assert_allclose(inertial, state/np.linalg.norm(state), atol=1e-12)
    assert event['altitude_km'] == pytest.approx(np.linalg.norm(state)-orbits.R_MEAN)
    times = np.linspace(t, qa['forecast_end_s'], len(qa['forecast_points_km']))
    np.testing.assert_allclose(qa['forecast_points_km'], [sim.table.states(x, [0])[0][0] for x in times], atol=1e-8)
    assert not diagnostics(sim, 1, end)['forecast_points_km']
    assert diagnostics(sim, 1, end)['reentry'] == event


def test_preview_limit_and_validation():
    sim = prepare_preview(simulation(), 1.)
    qa = diagnostics(sim, 2, sim.clock.max_t-10, 6)
    assert qa['forecast_end_s'] == sim.clock.max_t
    assert not diagnostics(sim, 2, sim.clock.max_t)['forecast_points_km']
    for bad in [0, 2, 100000, True, '3', None]:
        with pytest.raises(ValueError): diagnostics(sim, 2, 0, bad)
    with pytest.raises(ValueError): diagnostics(sim, 2, float('nan'))


@pytest.mark.parametrize('preview', [False, True])
def test_wire_both_servers(preview):
    async def run():
        sim = simulation()
        server = await (DragPreviewServer(prepare_preview(sim, 1.), port=0) if preview else SimulationServer(sim, port=0)).start()
        try:
            async with BackendConnection(f'ws://127.0.0.1:{server.port}') as c:
                await c.request('hello')
                assert 'qa' not in await c.request('object_info', id=1, t=0)
                qa = (await c.request('object_info', id=1, t=0, qa=True, qa_orbits=3))['qa']
                assert qa['forecast_orbits'] == 3
                assert len(qa['forecast_points_km']) > 2
                assert len(qa['initial_orbit_points_km']) == 257
                assert (qa['reentry'] is not None) == preview
        finally:
            await server.close()
    asyncio.run(run())


def test_long_history_is_read_only_and_bounded():
    sim = prepare_preview(simulation(), 1.)
    original_t = sim.clock.t
    n = sim.table.orbit_history.segment_count
    qa = diagnostics(sim, 1, 0, 6)
    h = np.array(qa['forecast_history'])
    assert h.shape == (65, 3)
    assert h[0, 1] == pytest.approx(400.)
    assert h[-1, 1] == pytest.approx(150., abs=.001)
    assert h[-1, 0] < sim.reentries[1]
    assert sim.clock.t == original_t and sim.table.orbit_history.segment_count == n
    assert len(qa['forecast_points_km']) <= 385
    for t, peri, apo in h:
        e = sim.table.elements_at(t, [0])
        assert peri == pytest.approx(orbits.perigee_radius(e)[0] - orbits.R_MEAN)
        assert apo == pytest.approx(orbits.apogee_radius(e)[0] - orbits.R_MEAN)


@pytest.mark.parametrize('scenario_name', ['catalogue', 'closest_approach_breakup', 'iridium_cosmos_2009', 'fengyun_1c_2007'])
def test_built_in_scenarios(scenario_name):
    from kessler_sim.scenario import load_scenario
    sim = load_scenario(scenario_name)
    t = (sim.events[-1].t if sim.events else 0.) + 60.
    for preview in (False, True):
        if preview:
            prepare_preview(sim, .01)
        tb = sim.table
        rows = tb.alive_rows(t)
        assert len(rows) > 0
        # Cover an ordinary survivor plus a surviving fragment when present.
        chosen = [int(rows[0])]
        fragments = rows[tb.category[rows] == 'fragment']
        if len(fragments): chosen.append(int(fragments[0]))
        for row in chosen:
            qa = diagnostics(sim, int(tb.ids[row]), t)
            points = np.asarray(qa['forecast_points_km'])
            assert len(points) > 1
            np.testing.assert_allclose(points[0], tb.states(t, [row])[0][0], atol=1e-8)
            assert (qa['forecast_model'] == 'drag_history') == preview
