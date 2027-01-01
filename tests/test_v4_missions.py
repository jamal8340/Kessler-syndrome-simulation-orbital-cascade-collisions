"""Post-mission disposal and launch records (specification 5.2)."""
import numpy as np
import pytest

from kessler_sim import Simulation, orbits
from kessler_sim.failures import YEAR
from kessler_sim.measurements import mission_outcomes
from kessler_sim.missions import Missions, schedule

START = 600.


def fleet(n=200):
    sim = Simulation()
    el = orbits.Elements(np.full(n, orbits.R_MEAN + 700.), np.zeros(n), np.full(n, 1.), np.zeros(n),
                         np.zeros(n), np.zeros(n))
    sim.table.add(np.arange(1, n + 1), [f'S{k}' for k in range(n)], 'active', 200., 1., el, t_ref=0.,
                  source_class='active_payload', source_kind='catalogue')
    return sim


def run(policy, seed=1, n=200, sim=None):
    sim = sim or fleet(n)
    schedule(sim, policy, seed, START)
    return sim


def last(sim, years=30):
    return mission_outcomes(sim, [START + years * YEAR])['years'][-1]


def consistent(row):
    assert row['pmd'] + row['passive_at_eol'] == row['eligible']
    assert row['due'] == row['eligible'] + row['failed_before_eol'] + row['lost_before_eol']


@pytest.mark.parametrize('disposal,failure', [(0., 0.), (1., 0.), (0., 1.), (1., 1.)])
def test_extreme_probabilities(disposal, failure):
    row = last(run(Missions(disposal=disposal, annual_failure=failure)))
    consistent(row)
    assert row['due'] == 200
    if failure == 1.:
        assert row['failed_before_eol'] == 200 and row['eligible'] == 0 and row['pmd_per_eligible'] is None
    else:
        assert row['pmd'] == (200 if disposal else 0)
        assert row['passive_at_eol'] == (0 if disposal else 200)


def test_collision_before_end_of_life_is_not_a_success():
    sim = run(Missions(disposal=1., annual_failure=0.))
    plan = sim.mission_plan
    sim.table.destroy([0], START + .5 * (plan['planned_end'][0] - START))
    sim.table.destroy([1], plan['planned_end'][1])            # exactly at end of life: eligible
    row = last(sim)
    consistent(row)
    assert (row['lost_before_eol'], row['pmd']) == (1, 199)
    assert mission_outcomes(sim, [START])['years'][0]['due'] == 0


def test_launches_after_the_start_and_identical_incumbent_plans():
    base = run(Missions())
    launches = run(Missions(launches=20, launch_years=10))
    worse = run(Missions(disposal=.5))
    for key in ('id', 'start', 'planned_end', 'failure', 'u_disposal'):
        a, b, c = (s.mission_plan[key][s.mission_plan['cohort'] == -1] for s in (base, launches, worse))
        np.testing.assert_array_equal(a, b)
        np.testing.assert_array_equal(a, c)
    out = mission_outcomes(launches, [START + YEAR, START + 30 * YEAR])
    assert out['launch_cohort_sizes'] == [20] * 10 and out['incumbents'] == 200
    assert out['years'][0]['started'] == 220
    np.testing.assert_allclose((launches.mission_plan['start'][200:] - START) / YEAR,
                               np.repeat(np.arange(10) + .5, 20))
    success = lambda s: {int(i) for i in s.mission_plan['id']
                         if s.table.t_destroyed[s.table.row(i)] < np.inf}
    assert success(worse) < success(base)


def test_success_share_of_seven_year_missions():
    sim = run(Missions(launches=100_000, launch_years=1), n=1)
    plan = sim.mission_plan
    launched = plan['cohort'] == 0
    success = launched & (plan['failure'] >= plan['planned_end']) & (plan['u_disposal'] < .9)
    share = success.sum() / launched.sum()
    assert abs(share - (1 - .01) ** 7 * .9) < .005


def test_passive_time_runs_to_destruction_or_observation():
    sim = run(Missions(disposal=0., annual_failure=0.), n=2)
    ends = sim.mission_plan['planned_end']
    sim.table.destroy([0], ends[0] + YEAR)
    row = mission_outcomes(sim, [ends.max() + 3 * YEAR])['years'][-1]
    assert row['passive_object_years'] == pytest.approx(1. + (ends.max() + 3 * YEAR - ends[1]) / YEAR)
    assert row['passive_destroyed_in_collision'] == 1 and row['passive_reentered'] == 0
