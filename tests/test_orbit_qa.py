import asyncio
import numpy as np
import pytest
from kessler_sim import orbits, protocol, drag
from kessler_sim.drag_preview import prepare_preview, DragPreviewServer
from kessler_sim.client import BackendConnection
from kessler_sim.orbit_qa import diagnostics
from test_drag import simulation, DAY, YEAR

@pytest.mark.parametrize('ecc', [0., .08, .25])
def test_positions_altitudes_and_segment_boundaries(ecc):
    sim = simulation((400.,), e=ecc)
    prepare_preview(sim, 1.)
    tb = sim.table
    end = min(YEAR, sim.reentries.get(1, YEAR))
    times = list(np.linspace(0, np.nextafter(end, -np.inf), 100))
    track = tb.orbit_history._older.get(1)
    if track:
        for seg in track.data[:track.count]:
            t = seg[drag.END]
            if .001 < t < end-.001:
                before, _ = tb.states(t-.001, [0]); after, _ = tb.states(t+.001, [0])
                assert np.linalg.norm(after-before) < .05
                times.append(t)
    for t in times:
        if not tb.is_alive(0,t): continue
        info = sim.object_info(1,t)
        wire = protocol.unpack_state(protocol.state_message(sim,t))['positions'][0]
        h = np.linalg.norm(wire.astype(float))-orbits.R_MEAN
        assert h == pytest.approx(info['altitude_km'], abs=.002)
        assert info['orbit']['perigee_alt_km']-.002 <= h <= info['orbit']['apogee_alt_km']+.002
        assert h >= 150-.002
    if 1 in sim.reentries:
        t = sim.reentries[1]
        assert np.isfinite(protocol.state_positions(sim,np.nextafter(t,-np.inf))[0]).all()
        assert np.isnan(protocol.state_positions(sim,t)[0]).all()
        assert np.isfinite(protocol.state_positions(sim,0)[0]).all()


def test_diagnostic_ellipse_and_history():
    sim = prepare_preview(simulation((400.,), e=.08),1.)
    t = min(30*DAY, sim.reentries.get(1, YEAR)/2)
    d = diagnostics(sim,1,t)
    points = np.array(d['orbit_points_km']); r=np.linalg.norm(points,axis=1)-orbits.R_MEAN
    o = sim.object_info(1,t)
    np.testing.assert_allclose(points[0],o['position_km'],atol=1e-8)
    np.testing.assert_allclose(points[0],points[-1],atol=1e-8)
    assert r.min() >= o['orbit']['perigee_alt_km']-1e-8
    assert r.max() <= o['orbit']['apogee_alt_km']+1e-8
    assert d['history'][-1][1:] == pytest.approx([o['orbit']['perigee_alt_km'],o['orbit']['apogee_alt_km']])
    assert diagnostics(sim,1,0)['history'][0][1] == pytest.approx(400)
    if 1 in sim.reentries:
        dead=diagnostics(sim,1,sim.reentries[1]); assert not dead['orbit_points_km']
        assert dead['history'][-1][0] < sim.reentries[1]


def test_qa_wire_opt_in():
    async def run():
        sim=prepare_preview(simulation(),1.)
        server=await DragPreviewServer(sim,port=0).start()
        try:
            async with BackendConnection(f'ws://127.0.0.1:{server.port}') as c:
                await c.request('hello')
                assert 'qa' not in await c.request('object_info',id=1,t=0)
                reply=await c.request('object_info',id=1,t=0,qa=True)
                assert reply['qa']['earth_radius_km']==6371
                assert len(reply['qa']['orbit_points_km'])==257
        finally: await server.close()
    asyncio.run(run())
