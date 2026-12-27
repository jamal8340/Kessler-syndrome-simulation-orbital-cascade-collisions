"""Loss of control of active satellites (failure-rate axis) and satellites without propulsion."""
import json

import numpy as np
import pytest

from kessler_sim import Simulation, cascade, drag, orbits
from kessler_sim.failures import failed_by, failure_times, schedule_failures

DAY = 86400.
YEAR = 365.25 * DAY


def fleet(maneuverable=True):
    """Active satellites at 400 km and in a high orbit, a debris object and a fragment."""
    sim = Simulation()
    n = 5
    z = np.zeros(n)
    a = orbits.R_MEAN + np.array([400., 400., 2500., 400., 400.])
    sim.table.add(range(1, n + 1), ['sat', 'sat2', 'high', 'debris', 'fragment'],
                  ['active', 'active', 'active', 'debris', 'fragment'], 100., 1.,
                  orbits.Elements(a, z, z + .7, z, z, z, z), 0., am_m2_per_kg=.02,
                  parent_event=[-1, -1, -1, -1, 0],
                  maneuverable=[maneuverable, True, True, False, False])
    return sim


def test_failure_time_distribution():
    rng = np.random.default_rng(1)
    assert np.isinf(failure_times(3, 0., rng)).all()
    assert (failure_times(3, 1., rng, start_s=5.) == 5.).all()
    t = failure_times(200_000, .2, rng, start_s=10.)
    assert t.min() >= 10.
    # annual probability: a fraction p fails within each year
    assert np.mean(t <= 10. + YEAR) == pytest.approx(.2, abs=.005)
    assert np.mean(t <= 10. + 2 * YEAR) == pytest.approx(1 - .8**2, abs=.005)
    for bad in (-.1, 1.1, np.nan):
        with pytest.raises(ValueError):
            failure_times(1, bad, rng)


def test_schedule_only_controlled_satellites_and_reproducible():
    times = []
    for seed in (3, 3, 4):
        sim = fleet()
        sim.table.maneuverable[1] = False          # an active satellite without propulsion
        info = schedule_failures(sim, .5, seed=seed)
        assert info['satellites'] == 2 and sim.failure_config is info
        times.append(sim.table.t_failure.copy())
    t = times[0]
    assert np.isfinite(t[[0, 2]]).all() and np.isinf(t[[1, 3, 4]]).all()
    np.testing.assert_array_equal(times[0], times[1])
    assert not np.array_equal(times[0], times[2])


def test_schedule_before_drag_only():
    sim = fleet()
    sim.enable_drag()
    with pytest.raises(ValueError):
        schedule_failures(sim, .1, seed=1)


def test_station_keeping_ends_at_failure():
    sim = fleet()
    schedule_failures(sim, 0., seed=1)
    sim.table.t_failure[0] = 30 * DAY
    sim.enable_drag()
    sim.advance_drag(YEAR)
    tb = sim.table
    assert tb.controlled(29 * DAY)[0] and not tb.controlled(30 * DAY)[0]
    a = [tb.elements_at(t, [0]).a[0] for t in (0., 29 * DAY, 30 * DAY, 60 * DAY)]
    assert a[0] == a[1] == a[2] and a[3] < a[2]          # constant until the failure, then decays
    assert tb.elements_at(YEAR, [1]).a[0] == a[0]        # the other satellite keeps its orbit
    assert failed_by(tb, 29 * DAY) == 0 and failed_by(tb, 30 * DAY) == 1
    # the satellite re-enters like passive debris that started 30 days later
    assert 1 in sim.reentries and sim.reentries[1] > sim.reentries[4] + 29 * DAY


def test_global_failure_makes_every_satellite_passive():
    sim = fleet()
    schedule_failures(sim, 1., seed=1)
    sim.enable_drag()
    sim.advance_drag(YEAR)
    assert not sim.table.controlled(0.).any()
    assert {1, 2, 4, 5} <= set(sim.reentries)
    assert sim.reentries[1] == pytest.approx(sim.reentries[4])  # same orbit and A/M as the debris
    # a failed satellite above the drag model keeps its orbit
    assert sim.table.elements_at(YEAR, [2]).a[0] == sim.table.elements.a[2]


def test_satellite_without_propulsion_is_passive():
    sim = fleet(maneuverable=False)
    sim.enable_drag()
    sim.advance_drag(YEAR)
    assert sim.reentries[1] == pytest.approx(sim.reentries[4])
    assert 2 not in sim.reentries
    info = sim.object_info(2, 0.)
    assert info['controlled'] and info['maneuverable'] and info['failure_t'] is None


def test_avoidance_applies_only_to_controlled_satellites(monkeypatch):
    sim = fleet()
    schedule_failures(sim, 0., seed=1)
    sim.table.t_failure[0] = .5 * DAY
    sim.enable_drag()
    seen = []
    real = cascade.sample_pairs

    def spy(ids, *args, intact_active=None, **kwargs):
        seen.append(dict(zip(np.asarray(ids).tolist(), np.asarray(intact_active).tolist())))
        return real(ids, *args, intact_active=intact_active, **kwargs)

    monkeypatch.setattr(cascade, 'sample_pairs', spy)
    sampler = cascade.CascadeSampler(sim, cascade.CubeConfig(step_s=.25 * DAY, sampling='endpoint'))
    for k in range(1, 4):
        sampler.step(k * .25 * DAY)
    assert seen[0] == {1: True, 2: True, 3: True, 4: False, 5: False}
    assert seen[1][1] is False and seen[2][1] is False and seen[2][2] is True


def test_cli_failure_rate(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(Simulation, 'from_catalogue', classmethod(lambda cls: fleet()))
    output = tmp_path / 'report.json'
    args = ['--years', '.1', '--progress-every-days', '0', '--output', str(output)]
    assert cascade.main(args + ['--failure-rate', '1']) == 0
    r = json.loads(output.read_text())
    assert r['failures']['satellites'] == 3 and r['failures']['annual_probability'] == 1
    assert r['controlled_initial'] == 0 and r['failed_by_end'] == 3
    assert r['history'][0]['controlled'] == 0
    assert len(r['history'][0]['alt_hist']) == len(r['altitude_bins_km']) - 1
    assert sum(r['history'][0]['alt_hist']) + r['history'][0]['alt_above'] == r['history'][0]['alive']
    assert cascade.main(args + ['--failure-rate', '0']) == 0
    r = json.loads(output.read_text())
    assert r['controlled_initial'] == r['controlled_final'] == 3 and r['failed_by_end'] == 0
    capsys.readouterr()
    with pytest.raises(SystemExit):
        cascade.main(args + ['--failure-rate', '1.5'])
