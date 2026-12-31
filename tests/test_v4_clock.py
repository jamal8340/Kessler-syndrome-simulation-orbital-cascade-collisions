"""V4 annual clock (specification 4.2)."""
import numpy as np
import pytest

from kessler_sim import Simulation, orbits
from kessler_sim.cascade import CubeConfig, YEAR, run_batch, sample_pairs, sample_time, year_tick
from kessler_sim.measurements import Exposure

START = 600.


def population(n=3, created=None, destroyed=None):
    sim = Simulation()
    if n:
        el = orbits.Elements(*np.array([[7000. + 100 * k, 0., 1., 0., 0., k, 0.] for k in range(n)]).T)
        rows = sim.table.add(list(range(1, n + 1)), [f'o{k}' for k in range(n)], 'debris', 1., .1, el, 0.,
                             t_created=-np.inf if created is None else created)
        if destroyed is not None:
            sim.table.destroy(rows, destroyed)
    return sim


def run(sim, k, years, **kwargs):
    samples = []
    observer = Exposure()

    def watch(t, dt, r, year=None):
        samples.append((t, dt, year))
        observer(t, dt, r, year=year)

    report = run_batch(sim, CubeConfig(step_s=YEAR / k, encounter_radius_km=20.), years * YEAR,
                       start_s=START, progress_every_days=0, observer=watch, ticks_per_year=k, **kwargs)
    observer.finish(sim, report)
    return report, samples


def exposure_years(report):
    return np.array(report['object_years_by_year']).sum(axis=1)


@pytest.mark.parametrize('k', [6, 12, 24, 48, 52, 96, 365])
@pytest.mark.parametrize('years', [2, 100])
@pytest.mark.parametrize('n', [0, 3])
def test_exact_ticks_years_and_weights(k, years, n):
    report, samples = run(population(n), k, years)
    assert report['completed'] and report['ticks'] == years * k == len(samples)
    assert report['simulated_years'] == years and report['end_s'] == START + years * YEAR
    assert [h['t'] for h in report['history']] == [START + y * YEAR for y in range(years + 1)]
    weights = np.zeros(years)
    for i, (at, dt, year) in enumerate(samples):
        y, j = divmod(i, k)
        assert year == y and dt > 0
        assert year_tick(START, y, j, k) < at <= year_tick(START, y, j + 1, k)
        weights[year] += dt / YEAR
    np.testing.assert_allclose(weights, 1., rtol=0, atol=1e-12)
    np.testing.assert_allclose(exposure_years(report), n, rtol=0, atol=1e-11)


def test_birth_in_mid_year_and_mission_end_on_the_boundary():
    born, _ = run(population(1, created=START + .5 * YEAR), 12, 2)
    np.testing.assert_allclose(exposure_years(born), [.5, 1.], atol=1e-12)
    ended, _ = run(population(1, destroyed=START + YEAR), 12, 2)
    np.testing.assert_allclose(exposure_years(ended), [1., 0.], atol=1e-12)
    assert [h['alive'] for h in ended['history']] == [1, 0, 0]


def test_sibling_cooldown_ends_at_exactly_one_day():
    cfg = CubeConfig(step_s=YEAR / 6, encounter_radius_km=20.)
    for age, pairs in ((86400. - 1e-6, 0), (86400., 1)):
        sample = sample_pairs([1, 2], [[7000., 0, 0]] * 2, [[0, 7., 0], [0, 0, 7.]], [1, 1], [0, 0], cfg,
                              np.random.default_rng(1), ages_s=[age, age])
        assert sample.candidate_count == pairs


def test_random_sample_time_integrates_a_short_life():
    u = np.random.default_rng(1).random(100_000)
    t0, t1 = START + 10 * YEAR, START + 10 * YEAR + YEAR / 6
    alive = np.array([sample_time(t0, t1, x) < t0 + .25 * (t1 - t0) for x in u])
    assert abs(alive.mean() - .25) < .01


def test_year_end_hook_and_limits_include_the_last_tick():
    calls = []
    report, _ = run(population(2), 6, 3, on_year_end=lambda sim, y, t: calls.append((y, t)))
    assert calls == [(y, START + y * YEAR) for y in (1, 2, 3)]
    calls.clear()
    sim = population(3, created=START + 1.9 * YEAR)    # over the limit only in the last tick
    report, _ = run(sim, 6, 2, max_objects=3, on_year_end=lambda *a: calls.append(a[1]))
    assert report['status'] == 'max_objects' and not report['completed']
    assert calls == [1] and report['ticks'] == 12 and len(report['history']) == 3


def test_invalid_clock_arguments():
    sim = population(0)
    for kwargs, years, step in ((dict(ticks_per_year=0), 1, YEAR), (dict(ticks_per_year=6), 1.5, YEAR / 6),
                                (dict(ticks_per_year=6), 1, YEAR / 12)):
        with pytest.raises(ValueError):
            run_batch(sim, CubeConfig(step_s=step), years * YEAR, progress_every_days=0, **kwargs)
    with pytest.raises(ValueError):
        run_batch(sim, CubeConfig(step_s=YEAR), YEAR, on_year_end=lambda *a: None)
