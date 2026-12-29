"""F10.2: enforce the global CM envelope without unnecessary bulk braking."""
import json

import numpy as np
import pytest

from kessler_sim.breakup import _cloud_velocities, _kinetic_j
from kessler_sim.scenario import load_scenario, resolve


def example():
    parent_mass = np.array([10., 20.])
    parent_v = np.array([[7., 2., 0.], [-2., 2., 0.]])
    cm = np.average(parent_v, axis=0, weights=parent_mass)
    masses = np.array([.1, .2, .3, .4])
    owner = np.array([0, 0, 1, 1])
    kicks = np.array([[20., 2., 0.], [-10., -1., 0.], [1., 0., 0.], [-.75, 0., 0.]])
    energy = _kinetic_j(parent_mass, parent_v - cm)
    return masses, kicks, owner, parent_mass, parent_v, cm, energy


def check_invariants(args, velocity, centres, cap):
    m, _, owner, pm, pv, cm, budget = args
    remaining = pm - np.bincount(owner, weights=m, minlength=2)
    relative, bulk = velocity - cm, centres - cm
    assert np.linalg.norm(relative, axis=1).max(initial=0.) <= cap + 1e-12
    assert np.linalg.norm(bulk, axis=1).max() <= cap + 1e-12
    momentum = m @ relative + remaining @ bulk
    np.testing.assert_allclose(momentum, 0., atol=1e-10)
    assert _kinetic_j(m, relative) + _kinetic_j(remaining, bulk) <= budget * (1 + 1e-12)


def test_local_cap_preserves_centres_and_is_maximal():
    args = example()
    m, _, owner, _, _, cm, _ = args
    v0, c0, bulk0 = _cloud_velocities(*args)
    cap = 9.
    v, c, bulk, scale = _cloud_velocities(*args, cap, True)
    assert 0 < scale < 1
    assert bulk == bulk0
    np.testing.assert_array_equal(c, c0)
    np.testing.assert_allclose(v - c[owner], scale * (v0 - c0[owner]), atol=1e-12)
    for side in range(2):
        sel = owner == side
        np.testing.assert_allclose(m[sel] @ (v[sel] - c[side]), 0., atol=1e-12)
    assert np.linalg.norm(v - cm, axis=1).max() == pytest.approx(cap, abs=1e-10)
    check_invariants(args, v, c, cap)


def test_tight_cap_uses_conservative_fallback():
    args = example()
    v0, c0, _ = _cloud_velocities(*args)
    cm = args[5]
    cap = .1
    v, c, _, scale = _cloud_velocities(*args, cap, True)
    assert 0 < scale < 1
    np.testing.assert_allclose(v - cm, scale * (v0 - cm), atol=1e-12)
    np.testing.assert_allclose(c - cm, scale * (c0 - cm), atol=1e-12)
    check_invariants(args, v, c, cap)


def test_inactive_cap_does_not_change_velocities():
    args = example()
    v0, c0, bulk0 = _cloud_velocities(*args)
    v, c, bulk, scale = _cloud_velocities(*args, 100., True)
    assert scale == 1 and bulk == bulk0
    np.testing.assert_array_equal(v, v0)
    np.testing.assert_array_equal(c, c0)


def test_empty_clouds_can_still_enforce_tight_cap():
    args = (np.empty(0), np.empty((0, 3)), np.empty(0, dtype=int), *example()[3:])
    v, c, _, scale = _cloud_velocities(*args, .1, True)
    assert v.shape == (0, 3) and scale < 1
    check_invariants(args, v, c, .1)


@pytest.mark.parametrize('name', ['fengyun_1c_2007', 'iridium_cosmos_2009'])
@pytest.mark.parametrize('remnants', [False, True])
def test_historical_cloud_regression(name, remnants, tmp_path):
    # Fixed sensitivity inputs, not fitted observational thresholds.
    spec = json.loads(resolve(name).read_text(encoding='utf-8'))
    spec.update(am_model='parental', track_residual_remnants=remnants)
    for obj in spec['objects']:
        obj['am_parent_type'] = 'RB' if obj['id'] == 900001 else 'SC'
    counts = []
    for seed in range(12):
        spec['seed'] = seed
        path = tmp_path / 'case.json'
        path.write_text(json.dumps(spec), encoding='utf-8')
        event = load_scenario(path).events[0]
        d = event.delta_v_diagnostics
        assert event.catastrophic
        assert d['cloud_cm_frame_cap_policy'] == 'local_kicks_first'
        assert not d['hypervelocity_cap_violation']
        assert event.cm_momentum_error_kg_kms < 1e-8
        assert event.cm_energy_after_j <= event.cm_energy_before_j * (1 + 1e-12)
        assert event.tracked_mass_kg + event.lost_mass_kg + event.untracked_mass_kg == pytest.approx(event.mass_a_kg + event.mass_b_kg)
        counts.append(event.n_fragments)
    # Broad regression guards distinguish catastrophic bulk braking from the
    # corrected solver. They are NOT claims about observed catalogue counts.
    assert np.mean(counts) > (400 if name.startswith('fengyun') else 800)
