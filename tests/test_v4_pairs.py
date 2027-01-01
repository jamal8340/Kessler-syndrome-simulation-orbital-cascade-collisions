"""Pair classes, avoidance and the passive observer (specification 5.1)."""
import json

import numpy as np
import pytest

from v4_data import dense  # noqa: F401  (fixture)
from kessler_sim import Simulation, cascade, orbits
from kessler_sim.cascade import CubeConfig, sample_pairs
from kessler_sim.measurements import PairExposure, coordination_flag, is_catastrophic
from kessler_sim.study_v4 import cases_v4, simulate_v4
from collision_physics import fragmentation as fr



def population(names, categories, radius=1.):
    sim = Simulation()
    n = len(names)
    el = orbits.Elements(np.full(n, orbits.R_MEAN + 800.), np.zeros(n), np.linspace(.9, 1.4, n),
                         np.zeros(n), np.zeros(n), np.zeros(n))
    sim.table.add(np.arange(1, n + 1), names, categories, np.full(n, 500.), np.full(n, radius), el, t_ref=0.)
    return sim


def observe(sim, cfg, r, v, parents=None, seed=1):
    """One sample through the production pair code with and without the observer."""
    tb = sim.table
    rows = np.arange(len(tb))
    watch = PairExposure()
    watch.begin(sim, rows, 0., cfg.step_s, 0, r, v, cfg)
    args = (tb.ids, r, v, tb.radius_m, tb.parent_event if parents is None else parents, cfg)
    kwargs = dict(dt_s=cfg.step_s, ages_s=np.full(len(tb), 1e9), intact_active=tb.controlled(0., rows))
    plain = sample_pairs(*args, np.random.default_rng(seed), **kwargs)
    seen = sample_pairs(*args, np.random.default_rng(seed), observe=watch.pairs, **kwargs)
    np.testing.assert_array_equal(plain.pairs, seen.pairs)
    assert (plain.expected_collisions, plain.expected_intensity, plain.pair_intensities) == (
        seen.expected_collisions, seen.expected_intensity, seen.pair_intensities)
    watch.end(sim, seen)
    return watch, seen


def together(n, speed=10.):
    """n objects in one place with distinct velocities."""
    r = np.tile([orbits.R_MEAN + 800., 1., 1.], (n, 1))
    angle = np.linspace(0, np.pi, n)
    v = speed * np.column_stack((np.zeros(n), np.cos(angle), np.sin(angle)))
    return r, v


def totals(watch, column):
    return watch.years[1]['stats'][0, :, column]


def test_truth_table_of_classes():
    names = ['STARLINK-1', 'STARLINK-2', 'ONEWEB-1', 'PLAIN SAT', 'STARLINK DEB', 'SYNTHETIC-9']
    sim = population(names, ['active'] * 4 + ['debris', 'active'])
    r, v = together(6)
    watch = PairExposure()
    cfg = CubeConfig(step_s=1000.)
    watch.begin(sim, np.arange(6), 0., 1000., 0, r, v, cfg)
    pick = lambda i, j: int(watch._classify(i, j)[0])
    assert pick(0, 1) == 2          # same non-empty tag
    assert pick(0, 2) == 3          # different tags
    assert pick(0, 3) == 4          # one tag empty
    assert pick(0, 5) == 4          # a synthetic launch inherits no tag
    assert pick(0, 4) == 1          # fragment: one controlled
    assert pick(4, 4) == 0
    sim.table.t_failure[1] = -1.    # current control decides
    watch.begin(sim, np.arange(6), 0., 1000., 0, r, v, cfg)
    assert pick(0, 1) == 1


def test_weaker_single_avoidance_scales_mixed_pairs_only():
    sim = population(['STARLINK-1', 'STARLINK-2', 'X DEB', 'Y DEB'], ['active', 'active', 'debris', 'debris'])
    r, v = together(4)
    results = []
    for q1 in (.9, .5):
        cfg = CubeConfig(step_s=1000., encounter_radius_km=20., single_avoidance=q1,
                         active_pair_avoidance=.999, probability='poisson')
        results.append(totals(observe(sim, cfg, r, v)[0], 2))
    np.testing.assert_allclose(results[1][1], 5 * results[0][1], rtol=1e-12)
    np.testing.assert_array_equal(results[1][[0, 2, 3, 4]], results[0][[0, 2, 3, 4]])


@pytest.mark.parametrize('kernel,n', [('sphere', 20), ('cube', 32), ('cube', 33)])
def test_class_sums_reproduce_the_totals_in_every_path(kernel, n):
    categories = ['active' if k % 3 else 'debris' for k in range(n)]
    sim = population([f'STARLINK-{k}' for k in range(n)], categories, radius=300.)
    r, v = together(n)
    cfg = CubeConfig(step_s=3000., single_avoidance=.9, active_pair_avoidance=.5, probability='poisson',
                     cube_km=30., grid='fixed', encounter_radius_km=20. if kernel == 'sphere' else None)
    watch, sample = observe(sim, cfg, r, v)
    stats = watch.years[1]['stats'][0]
    assert stats[:, 0].sum() == sample.candidate_count == n * (n - 1) // 2
    assert stats[:, 7].sum() == sample.drawn_count and stats[:, 9].sum() == len(sample.pairs)
    assert stats[:, 8].sum() == sample.drawn_count - len(sample.pairs)
    assert stats[:, 6].sum() == sample.saturated_count
    assert stats[:, 2].sum() == pytest.approx(sample.expected_intensity, rel=1e-10, abs=1e-12)
    assert stats[:, 3].sum() == pytest.approx(sample.expected_collisions, rel=1e-10, abs=1e-12)
    assert stats[:, 4].max() >= max(sample.pair_intensities, default=0.)
    assert len(watch.collisions) == len(sample.pairs) > 0


def test_coordination_alternatives_and_missing_coverage():
    sim = population(['STARLINK-1', 'STARLINK-2'], ['active', 'active'], radius=50.)
    r, v = together(2)
    cfg = CubeConfig(step_s=1000., encounter_radius_km=20., active_pair_avoidance=.999, probability='poisson')
    watch, _ = observe(sim, cfg, r, v)
    delta = watch.years[1]['delta_p'][0]
    assert delta[1] == 0. and watch.years[1]['delta_lambda'][0][1] == 0.      # q_same = q2
    assert delta[0] > 0 > delta[2]
    assert delta[2] == pytest.approx(-totals(watch, 3)[2])                    # q_same = 1
    assert watch.report()['coordination_coverage'] == 'covered'
    plain = population(['A', 'B'], ['active', 'active'])
    assert observe(plain, cfg, r, v)[0].report()['coordination_coverage'] == 'no_coverage'
    assert coordination_flag([[0., 0., 4.]])['material'] and coordination_flag([[0., 0., 1.]], [-4.])['material']
    assert not coordination_flag([[2., 0., -2.]], [1.])['material']
    assert not coordination_flag([[3., -3., 0.]])['material']          # the limit itself is not above it
    for bad in (dict(delta_p_per_seed=[[np.nan, 0., 0.]]), dict(delta_p_per_seed=[[np.inf, 0., 0.]]),
                dict(delta_p_per_seed=[]), dict(delta_p_per_seed=[[0.]], a_minus_b_per_seed=[np.nan]),
                dict(delta_p_per_seed=[[0.]], a_minus_b_per_seed=[-np.inf]),
                dict(delta_p_per_seed=[[0.]], limit=np.nan)):
        with pytest.raises(ValueError, match='finite'):
            coordination_flag(**bad)


def test_catastrophic_rule_is_the_one_of_the_breakup():
    speed = np.sqrt(2 * 40. * 1000. * 1000. / 1.) / 1000.     # exactly 40 J/g for masses 1 and 1000
    for factor in (1 - 1e-9, 1., 1 + 1e-9):
        v = speed * factor
        for masses in ((1., 1000.), (1000., 1.)):
            assert bool(is_catastrophic(*masses, v)) == fr.collision_energetics(*masses, v)[2]


@pytest.mark.parametrize('k', [6, 24])
def test_observer_leaves_the_trajectory_unchanged_and_balances(dense, k):
    from kessler_sim import study
    from kessler_sim.study import V3
    from kessler_sim.study_v4 import prepare_v4
    arm = cases_v4(k)['B']
    _, observed = simulate_v4(arm, 1, 2)
    _, plain = study.simulate(arm.case, 1, 2, False, V3, prepared=prepare_v4(arm, 1), year_grid=True)
    assert len(observed['events']) > 0
    for key in ('events', 'history', 'expected_intensity', 'expected_collisions', 'conflict_rejections'):
        assert json.dumps(observed[key]) == json.dumps(plain[key]), key
