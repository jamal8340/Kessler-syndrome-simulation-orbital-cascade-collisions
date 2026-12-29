"""Verification tests for NASA Cube Method, NASA Standard Breakup Model,
synthetic two-body collision end-to-end flow, and Iridium 33 x Cosmos 2251.
"""
from __future__ import annotations

import numpy as np
import pytest

from collision_physics import fragmentation as fr
from kessler_sim import Simulation, load_scenario, orbits
from kessler_sim.breakup import BreakupConfig, apply_breakup
from kessler_sim.cascade import (
    CubeConfig,
    CascadeSampler,
    DAY,
    collision_intensity,
    collision_probability,
    sample_pairs,
)
from kessler_sim.state import ObjectTable


# ---------------------------------------------------------------------------
# 1. NASA Cube Method verification
# ---------------------------------------------------------------------------

def test_cube_analytical_formula_and_units():
    """Verify P = pi * (r1 + r2)^2 * v_rel * dt / L^3 against hand calculation."""
    r1_m, r2_m = 2.0, 3.0            # sum = 5 m = 0.005 km
    v_rel_kms = 10.0                 # km/s
    dt_s = 3600.0                    # 1 hour
    cube_km = 10.0                   # L^3 = 1000 km^3

    sigma_km2 = np.pi * ((r1_m + r2_m) / 1000.0) ** 2
    expected_lambda = sigma_km2 * v_rel_kms * dt_s / (cube_km ** 3)

    lam = collision_intensity(v_rel_kms, r1_m, r2_m, dt_s, cube_km)
    p_lin = collision_probability(v_rel_kms, r1_m, r2_m, dt_s, cube_km, model="linear")
    p_poi = collision_probability(v_rel_kms, r1_m, r2_m, dt_s, cube_km, model="poisson")

    assert lam == pytest.approx(expected_lambda, rel=1e-12)
    assert p_lin == pytest.approx(expected_lambda, rel=1e-12)
    # For small lambda (~2.83e-3), Poisson and linear agree within ~0.2%
    assert abs(p_poi - p_lin) / p_lin < 0.002


def test_cube_scaling_proportionality():
    """Verify exact scaling with cross-section, velocity, dt, and 1/L^3."""
    base = collision_intensity(10.0, 1.5, 1.5, 3600.0, 10.0)

    # 2x cross-section -> radii scaled by sqrt(2) -> 2x intensity
    double_sigma = collision_intensity(10.0, 1.5 * np.sqrt(2), 1.5 * np.sqrt(2), 3600.0, 10.0)
    assert double_sigma == pytest.approx(2.0 * base, rel=1e-12)

    # 2x radii -> 4x cross-section (checks radius, not diameter confusion)
    double_radius = collision_intensity(10.0, 3.0, 3.0, 3600.0, 10.0)
    assert double_radius == pytest.approx(4.0 * base, rel=1e-12)

    # 2x relative velocity -> 2x intensity
    double_vel = collision_intensity(20.0, 1.5, 1.5, 3600.0, 10.0)
    assert double_vel == pytest.approx(2.0 * base, rel=1e-12)

    # 2x time step -> 2x intensity
    double_dt = collision_intensity(10.0, 1.5, 1.5, 7200.0, 10.0)
    assert double_dt == pytest.approx(2.0 * base, rel=1e-12)

    # 2x cube side L -> 1/8 intensity (volume scales as L^3)
    double_cube = collision_intensity(10.0, 1.5, 1.5, 3600.0, 20.0)
    assert double_cube == pytest.approx(base / 8.0, rel=1e-12)


@pytest.mark.parametrize("n_objects", [2, 3, 5, 10])
def test_cube_no_double_counting_of_pairs(n_objects):
    """N objects in one cube must yield exactly N*(N-1)/2 unordered candidate pairs."""
    ids = np.arange(1, n_objects + 1)
    r = np.zeros((n_objects, 3)) + 1.0   # all inside cell (0, 0, 0)
    v = np.zeros((n_objects, 3))
    v[:, 0] = np.arange(n_objects, dtype=float)
    radii = np.full(n_objects, 1.0)
    parents = np.full(n_objects, -1)

    cfg = CubeConfig(cube_km=10.0, step_s=DAY, grid="fixed")
    sample = sample_pairs(ids, r, v, radii, parents, cfg, np.random.default_rng(42))
    assert sample.candidate_count == n_objects * (n_objects - 1) // 2


def test_cube_active_pair_avoidance_behavior():
    """Avoidance scales only intact active-active pairs, leaving active-debris and debris-debris intact."""
    # Object 1: active, Object 2: active, Object 3: debris (all in one cube)
    ids = np.array([1, 2, 3])
    r = np.array([[1.0, 1.0, 1.0], [1.1, 1.0, 1.0], [1.2, 1.0, 1.0]])
    v = np.array([[0.0, 0.0, 0.0], [10.0, 0.0, 0.0], [0.0, 10.0, 0.0]])
    radii = np.array([1.0, 1.0, 1.0])
    parents = np.array([-1, -1, -1])
    intact_active = np.array([True, True, False])

    lam_12 = float(collision_intensity(10.0, 1.0, 1.0, DAY, 10.0))
    lam_13 = float(collision_intensity(10.0, 1.0, 1.0, DAY, 10.0))
    lam_23 = float(collision_intensity(np.hypot(10.0, 10.0), 1.0, 1.0, DAY, 10.0))

    # Avoidance disabled (0.0)
    cfg_off = CubeConfig(cube_km=10.0, step_s=DAY, grid="fixed", active_pair_avoidance=0.0)
    s_off = sample_pairs(ids, r, v, radii, parents, cfg_off, np.random.default_rng(1), intact_active=intact_active)
    assert s_off.expected_intensity == pytest.approx(lam_12 + lam_13 + lam_23, rel=1e-12)

    # Avoidance = 0.9 -> active-active reduced by 90%, active-debris untouched
    cfg_90 = CubeConfig(cube_km=10.0, step_s=DAY, grid="fixed", active_pair_avoidance=0.9)
    s_90 = sample_pairs(ids, r, v, radii, parents, cfg_90, np.random.default_rng(1), intact_active=intact_active)
    assert s_90.expected_intensity == pytest.approx(0.1 * lam_12 + lam_13 + lam_23, rel=1e-12)

    # Avoidance = 1.0 -> active-active eliminated, active-debris still present
    cfg_100 = CubeConfig(cube_km=10.0, step_s=DAY, grid="fixed", active_pair_avoidance=1.0)
    s_100 = sample_pairs(ids, r, v, radii, parents, cfg_100, np.random.default_rng(1), intact_active=intact_active)
    assert s_100.expected_intensity == pytest.approx(lam_13 + lam_23, rel=1e-12)


# ---------------------------------------------------------------------------
# 2. NASA Standard Breakup Model verification
# ---------------------------------------------------------------------------

def test_sbm_catastrophic_threshold_boundary():
    """Verify exact 40 J/g catastrophic threshold boundary."""
    # Target 1000 kg (1e6 g). For EMR = 40 J/g, need E = 4e7 J.
    # With v_rel = 10 km/s (1e4 m/s), 0.5 * m_p * 1e8 = 4e7 => m_p = 0.8 kg.
    _, emr_below, cat_below = fr.collision_energetics(1000.0, 0.799, 10.0)
    _, emr_exact, cat_exact = fr.collision_energetics(1000.0, 0.800, 10.0)
    _, emr_above, cat_above = fr.collision_energetics(1000.0, 0.801, 10.0)

    assert emr_below < 40.0 and not cat_below
    assert emr_exact == pytest.approx(40.0) and cat_exact
    assert emr_above > 40.0 and cat_above


@pytest.mark.parametrize("seed", range(20))
def test_sbm_physical_invariants_across_seeds(seed):
    """Across many seeds: no NaN/Inf, positive masses, mass budget & momentum conserved, reasonable dv."""
    a = fr.Body(900.0, 1.5, (7.0, 0.0, 0.0))
    b = fr.Body(560.0, 1.2, (-3.0, 8.9, 0.0))
    res = fr.simulate_collision(a, b, l_min_m=0.1, seed=seed)

    assert res.catastrophic
    assert res.n_fragments > 0
    assert np.all(np.isfinite(res.mass_kg)) and np.all(res.mass_kg > 0)
    assert np.all(np.isfinite(res.lc_m)) and np.all(res.lc_m >= 0.1 - 1e-12)
    assert np.all(np.isfinite(res.am_m2_per_kg)) and np.all(res.am_m2_per_kg > 0)
    assert np.all(np.isfinite(res.velocity_kms))

    # Mass budget and conservation
    assert res.mass_kg.sum() <= res.mass_budget_kg + 1e-9
    assert res.mass_kg.sum() + res.remnant_mass_kg == pytest.approx(1460.0, rel=1e-9)

    # The hypervelocity envelope is active for this 13.4 km/s impact.
    dv_mag = np.linalg.norm(res.velocity_kms - res.v_cm_kms, axis=1)
    v_rel = np.linalg.norm(np.subtract(a.velocity_kms, b.velocity_kms))
    expected_cap = fr.HYPERVELOCITY_DV_CAP_FACTOR * v_rel
    assert res.dv_cap_kms == pytest.approx(expected_cap)
    assert np.max(dv_mag) <= expected_cap + 1e-12
    assert np.median(dv_mag) < 0.5
    assert np.percentile(dv_mag, 95) < 2.0


def test_sbm_hypervelocity_delta_v_cap_is_conditional_and_reproducible():
    """The cap activates only when the sampled SBM tail actually exceeds it."""
    a = fr.Body(900.0, 1.5, (7.0, 0.0, 0.0))
    b = fr.Body(560.0, 1.2, (-3.0, 8.9, 0.0))
    res = fr.simulate_collision(a, b, l_min_m=0.1, seed=8)
    repeat = fr.simulate_collision(a, b, l_min_m=0.1, seed=8)

    v_rel = float(np.linalg.norm(np.subtract(a.velocity_kms, b.velocity_kms)))
    expected_cap = fr.HYPERVELOCITY_DV_CAP_FACTOR * v_rel
    dv = res.velocity_kms - res.v_cm_kms
    dv_mag = np.linalg.norm(dv, axis=1)

    assert res.catastrophic
    assert res.dv_cap_kms == pytest.approx(expected_cap)
    # A fixed seed does not have to trigger clipping after the mass-law changes.
    # The diagnostic must accurately report whether clipping was necessary.
    assert res.dv_cap_applied == (res.dv_max_before_cap_kms > expected_cap)
    assert res.dv_max_after_cap_kms <= expected_cap + 1e-12
    assert np.max(dv_mag) <= expected_cap + 1e-12
    assert np.allclose(np.sum(res.mass_kg[:, None] * dv, axis=0), 0.0, atol=1e-9)
    assert res.dv_kinetic_fraction <= 1.0 + 1e-12
    assert np.array_equal(res.mass_kg, repeat.mass_kg)
    assert np.array_equal(res.velocity_kms, repeat.velocity_kms)


# ---------------------------------------------------------------------------
# 3. Synthetic end-to-end two-object collision scenario
# ---------------------------------------------------------------------------

def _make_synthetic_two_object_sim() -> Simulation:
    """Two 500 kg satellites on crossing circular 800 km orbits, colliding at t = 0."""
    tb = ObjectTable()
    r = np.array([[7171.0, 0.0, 0.0], [7171.0, 0.0, 0.0]])
    v_circ = np.sqrt(orbits.MU / 7171.0)
    v = np.array([[0.0, v_circ, 0.0], [0.0, 0.0, v_circ]])  # 90-deg crossing -> v_rel ~ 10.54 km/s
    el, bound = orbits.state_to_elements(r, v)
    assert bound.all()
    tb.add([101, 102], ["SYNTH-A", "SYNTH-B"], "active", 500.0, 1.5, el, 0.0)
    return Simulation(tb)


def test_synthetic_end_to_end_collision_and_determinism():
    """End-to-end synthetic collision via CascadeSampler: determinism, mass balance, valid orbits, seek."""
    snapshots = []
    for _ in range(2):
        sim = _make_synthetic_two_object_sim()
        # Enlarge radii solely to guarantee P = 1 in a tiny 1 ms step
        sim.table.radius_m[:] = 10_000.0
        sim.enable_drag()
        cfg = CubeConfig(cube_km=1.0, step_s=0.001, seed=123, sampling="endpoint", grid="fixed")
        sampler = CascadeSampler(sim, cfg)
        sample, events = sampler.step(0.001)

        assert len(events) == 1
        ev = events[0]
        assert ev.catastrophic
        assert ev.n_fragments > 0

        # Total mass accounting: tracked + untracked + lost (reentered/escaped) == 1000 kg
        total_mass = ev.tracked_mass_kg + ev.untracked_mass_kg + ev.lost_mass_kg
        assert total_mass == pytest.approx(1000.0, rel=1e-6)

        # Parents destroyed at ev.t; seeking before ev.t restores them
        assert not sim.table.is_alive(sim.table.row(101), ev.t)
        assert not sim.table.is_alive(sim.table.row(102), ev.t)
        assert sim.table.is_alive(sim.table.row(101), 0.0)
        assert sim.table.is_alive(sim.table.row(102), 0.0)

        # Every surviving fragment must be on a bound orbit with perigee > 150 km
        frag_rows = [sim.table.row(fid) for fid in ev.fragment_ids]
        frag_el = sim.table.elements_at(ev.t, frag_rows)
        perigee_alt_km = orbits.perigee_radius(frag_el) - orbits.R_MEAN
        assert np.all(frag_el.e < 1.0)
        assert np.all(perigee_alt_km > 150.0)

        snapshots.append((ev.fragment_ids.tolist(), ev.fragment_mass_kg.tolist(), ev.fragment_dv_kms.tolist()))

    assert snapshots[0] == snapshots[1]


# ---------------------------------------------------------------------------
# 4. Iridium 33 x Cosmos 2251 literature & physical sanity check
# ---------------------------------------------------------------------------

def test_iridium_cosmos_literature_parameters():
    """Verify Iridium 33 x Cosmos 2251 scenario matches NASA historical parameters."""
    sim = load_scenario("iridium_cosmos_2009")
    ev = sim.events[0]

    # Altitude ~789 km, relative speed ~11.7 km/s, masses 560 kg and 900 kg
    alt_km = float(np.linalg.norm(ev.position_km) - orbits.R_MEAN)
    assert alt_km == pytest.approx(789.0, abs=5.0)
    assert ev.v_rel_kms == pytest.approx(11.7, abs=0.2)
    assert {ev.mass_a_kg, ev.mass_b_kg} == {560.0, 900.0}
    assert ev.catastrophic
    assert ev.emr_jg > 40_000.0   # ~42,600 J/g, three orders of magnitude above 40 J/g threshold

    # Both parents produce debris clouds and total fragments >= 10 cm is on the right order of magnitude
    assert 500 <= ev.n_fragments <= 2500
    n_iridium = int(np.sum(ev.fragment_origin_ids == 24946))
    n_cosmos = int(np.sum(ev.fragment_origin_ids == 22675))
    assert n_iridium > 200 and n_cosmos > 200
