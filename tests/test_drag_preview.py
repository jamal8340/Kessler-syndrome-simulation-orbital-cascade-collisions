import asyncio

import numpy as np
import pytest

from kessler_sim.client import BackendConnection
from kessler_sim.drag_demo import reference_fragments, YEAR
from kessler_sim.drag_preview import DragPreviewServer, PreviewClock, prepare_preview
from test_stationkeeping import mixed


def test_preview_clock_stops_at_boundaries():
    c = PreviewClock(100.)
    c.set_speed(20.)
    c.play()
    assert c.advance(10.) == 100. and not c.running
    c.play()
    assert not c.running
    c.set_speed(-20.)
    c.play()
    assert c.advance(10.) == 0. and not c.running
    assert c.seek(1000.) == 100.
    with pytest.raises(ValueError):
        c.seek(float('nan'))


def test_preview_wire_reentry_and_rewind():
    async def run():
        sim = prepare_preview(reference_fragments(), 1.)
        server = await DragPreviewServer(sim, port=0).start()
        try:
            async with BackendConnection(f'ws://127.0.0.1:{server.port}') as c:
                hello = await c.request('hello')
                meta = hello['drag_preview']
                assert meta['stationkeeping'] and meta['end_s'] == YEAR
                assert meta['reentry_times_s'] == [sim.reentries[1]]
                assert meta['reentry_events'] == [{'id': 1, 't_s': sim.reentries[1]}]
                initial = await c.wait_for_state(lambda s: s['t'] == 0.)
                assert np.isfinite(initial['positions']).all()
                info = await c.request('object_info', id=1)
                assert info['drag_mode'] == 'passive'
                assert info['initial_perigee_alt_km'] == pytest.approx(400.)
                assert (await c.request('seek', t=2*YEAR))['t'] == YEAR
                last = await c.wait_for_state(lambda s: s['t'] == YEAR)
                assert np.isnan(last['positions'][0]).all()
                assert np.isfinite(last['positions'][1]).all()
                info = await c.request('object_info', id=1)
                assert not info['alive'] and info['drag_reentry_t'] == sim.reentries[1]
                for cmd, fields in [('trigger_breakup', {'id_a':1, 'id_b':2}),
                                    ('load_scenario', {'name':'catalogue'}), ('list_close_approaches', {})]:
                    assert (await c.request(cmd, **fields))['type'] == 'error'
                await c.request('seek', t=0.)
                # Explicitly request current state by reconnecting: do not reuse old frames.
                async with BackendConnection(f'ws://127.0.0.1:{server.port}') as again:
                    await again.request('hello')
                    restored = await again.wait_for_state()
                    np.testing.assert_array_equal(restored['positions'], initial['positions'])
                assert sim.drag_time == YEAR and not sim.events
        finally:
            await server.close()
    asyncio.run(run())


def test_preview_stationkeeping_modes():
    maintained = prepare_preview(mixed(), 1.)
    passive = prepare_preview(mixed(), 1., stationkeeping=False)
    assert 1 in maintained.state(YEAR).ids and 1 not in passive.state(YEAR).ids
    assert maintained.reentries[2] == pytest.approx(passive.reentries[2])
    assert DragPreviewServer(maintained).metadata['stationkeeping']
    assert not DragPreviewServer(passive).metadata['stationkeeping']
