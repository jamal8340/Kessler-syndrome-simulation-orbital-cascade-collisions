"""Energy/momentum before orbit filtering in the two-cloud extension of SBM."""
import numpy as np
import pytest

from kessler_sim.breakup import _assign_to_parents, _cloud_velocities, fr
from test_sim_engine import make_sim, T_HIT
from kessler_sim import BreakupParams, load_scenario


def test_parent_mass_assignment_cannot_create_negative_reservoir():
    masses = np.array([11., 6., 4., 1.])
    owner, remaining = _assign_to_parents(masses, 10., 8.)
    assert owner[0] == -1
    assert np.all(remaining >= 0)
    for side, initial in enumerate((10., 8.)):
        assert masses[owner == side].sum() + remaining[side] == pytest.approx(initial)
    assert remaining.sum() + masses[owner >= 0].sum() == pytest.approx(18.)


@pytest.mark.parametrize('seed', range(12))
def test_clouds_energy_and_momentum_including_reservoir(seed):
    rng = np.random.default_rng(seed)
    parent_mass = np.array([900., 560.])
    parent_v = np.array([[7., 0., 0.], [-3., 8.9, 0.]])
    cm = np.average(parent_v, weights=parent_mass, axis=0)
    before = 0.5e6 * np.sum(parent_mass[:, None] * (parent_v - cm)**2)
    masses = rng.uniform(.01, 2., 200)
    owner, remaining = _assign_to_parents(masses, *parent_mass)
    keep = owner >= 0
    masses, owner = masses[keep], owner[keep]
    # Deliberately extreme kicks in half of the cases exercise the secondary cap.
    kicks = rng.normal(size=(len(masses), 3)) * (0.2 if seed % 2 else 100.)
    v, centres, scale = _cloud_velocities(masses, kicks, owner, parent_mass, parent_v, cm, before)
    energy = 0.5e6 * (np.sum(masses[:, None] * (v-cm)**2)
                      + np.sum(remaining[:, None] * (centres-cm)**2))
    momentum = np.sum(masses[:, None]*v, axis=0) + np.sum(remaining[:, None]*centres, axis=0)
    assert energy <= before * (1 + 1e-12)
    assert np.allclose(momentum, parent_mass @ parent_v, atol=1e-8, rtol=1e-12)
    assert 0 <= scale <= 1
    assert np.allclose(centres-cm, scale*(parent_v-cm))


def test_event_audit_matches_actual_orbits_when_nothing_filtered():
    sim = make_sim(reentry_altitude_km=-6000.)
    ev = sim.trigger_breakup(1, 2, T_HIT, BreakupParams(l_min_m=.3))
    assert ev.escaped_count == ev.reentered_count == 0
    rows = [sim.table.row(i) for i in ev.fragment_ids]
    _, v = sim.table.states(ev.t, rows)
    m = ev.fragment_mass_kg
    reservoir_m = np.asarray(ev.untracked_parent_mass_kg)
    reservoir_v = ev.untracked_parent_velocity_kms
    energy = .5e6 * (np.sum(m[:, None]*(v-ev.v_cm_kms)**2)
                     + np.sum(reservoir_m[:, None]*(reservoir_v-ev.v_cm_kms)**2))
    assert energy == pytest.approx(ev.cm_energy_after_j, rel=1e-9)
    assert energy <= ev.cm_energy_before_j * (1 + 1e-9)
    assert ev.cm_momentum_error_kg_kms < 1e-8
    assert sum(reservoir_m) + m.sum() == pytest.approx(ev.mass_a_kg+ev.mass_b_kg)


@pytest.mark.parametrize('scenario', ['iridium_cosmos_2009', 'fengyun_1c_2007'])
def test_historical_event_audits_include_removed_fragments(scenario):
    ev = load_scenario(scenario).events[0]
    assert ev.catastrophic
    assert ev.reentered_count + ev.escaped_count > 0
    assert ev.cm_energy_after_j <= ev.cm_energy_before_j * (1+1e-12)
    assert ev.cm_momentum_error_kg_kms < 1e-8
    assert ev.tracked_mass_kg + ev.untracked_mass_kg + ev.lost_mass_kg == pytest.approx(ev.mass_a_kg + ev.mass_b_kg)


def test_empty_catastrophic_clouds_keep_mass_and_energy_accounted():
    sim = make_sim()
    ev = sim.trigger_breakup(1, 2, T_HIT, BreakupParams(l_min_m=10.))
    assert ev.catastrophic and ev.n_fragments == 0
    assert ev.untracked_mass_kg == pytest.approx(ev.mass_a_kg+ev.mass_b_kg)
    assert ev.cm_energy_after_j <= ev.cm_energy_before_j * (1+1e-12)
    assert ev.cm_momentum_error_kg_kms < 1e-8


def test_noncatastrophic_event_energy_includes_remnant():
    from test_sim_engine import crossing_elements
    sim = make_sim([(1, 'BIG', 'active', 1000., 1.5, crossing_elements(86., False)),
                    (2, 'BOLT', 'debris', .02, .05, crossing_elements(74., True))])
    ev = sim.trigger_breakup(1, 2, T_HIT)
    assert not ev.catastrophic and ev.survivor_id is not None
    assert ev.cloud_bulk_scale is None
    assert ev.cm_energy_after_j <= ev.cm_energy_before_j * (1+1e-12)
    assert ev.cm_momentum_error_kg_kms < 1e-8

def test_delta_v_diagnostics_account_for_all_fragment_stages():
    sim = make_sim(reentry_altitude_km=-6000.)
    ev = sim.trigger_breakup(1, 2, T_HIT, BreakupParams(l_min_m=.3, seed=17))
    diag = ev.summary()["delta_v_diagnostics"]

    assert diag["sampled_fragments"] == diag["assigned_fragments"] + diag["assignment_untracked_count"]
    assert diag["assigned_fragments"] == diag["retained_in_orbit"] + diag["reentered"] + diag["escaped"]
    assert diag["retained_in_orbit"] == ev.n_fragments
    assert diag["evaluated_fragments"] == diag["assigned_fragments"]
    assert diag["fragment_delta_v_reference"] == "parent velocity"

    speeds = diag["kick_speed_mps"]
    assert speeds["count"] == diag["assigned_fragments"]
    assert 0 < speeds["p50_mps"] <= speeds["p90_mps"] <= speeds["p95_mps"] <= speeds["p99_mps"] <= speeds["max_mps"]
    assert speeds["mass_weighted_rms_mps"] > 0
    assert 0 <= diag["kick_energy_fraction_of_cm"] <= 1 + 1e-12
    assert 0 <= diag["kick_direction_resultant"] <= 1 + 1e-12
    assert np.isfinite(diag["sbm_standardized_log10_residual"]["mean"])
    assert np.isfinite(diag["sbm_standardized_log10_residual"]["std"])


def test_delta_v_diagnostics_separate_orbit_filter_losses():
    sim = make_sim(reentry_altitude_km=600.)
    ev = sim.trigger_breakup(1, 2, T_HIT)
    diag = ev.summary()["delta_v_diagnostics"]
    assert diag["assigned_fragments"] == ev.n_fragments + ev.reentered_count + ev.escaped_count
    assert diag["retained_in_orbit"] == ev.n_fragments


def test_noncatastrophic_delta_v_diagnostics_use_cm_reference():
    from test_sim_engine import crossing_elements
    sim = make_sim([(1, 'BIG', 'active', 1000., 1.5, crossing_elements(86., False)),
                    (2, 'BOLT', 'debris', .02, .05, crossing_elements(74., True))])
    ev = sim.trigger_breakup(1, 2, T_HIT, BreakupParams(seed=31))
    diag = ev.summary()["delta_v_diagnostics"]
    assert not ev.catastrophic
    assert diag["fragment_delta_v_reference"] == "centre-of-mass velocity"
    assert diag["hypervelocity_cap_reference"] == "pre-impact two-parent centre-of-mass velocity"
    assert diag["final_max_delta_v_kms"] >= 0.0
    assert diag["final_max_parent_relative_delta_v_kms"] is None
    assert diag["sampled_fragments"] == diag["assigned_fragments"]


def test_cloud_cm_frame_delta_v_cap_preserves_energy_and_momentum():
    rng = np.random.default_rng(123)
    parent_mass = np.array([900.0, 560.0])
    parent_v = np.array([[7.0, 0.0, 0.0], [-3.0, 8.9, 0.0]])
    cm = np.average(parent_v, axis=0, weights=parent_mass)
    energy_before = 0.5e6 * np.sum(parent_mass[:, None] * (parent_v - cm) ** 2)
    masses = rng.uniform(0.01, 2.0, 200)
    owner, remaining = _assign_to_parents(masses, *parent_mass)
    accepted = owner >= 0
    masses, owner = masses[accepted], owner[accepted]
    kicks = rng.normal(size=(len(masses), 3)) * 100.0
    cap = 0.5

    velocity, centres, _, cap_scale = _cloud_velocities(
        masses, kicks, owner, parent_mass, parent_v, cm, energy_before,
        max_cm_delta_v_kms=cap, return_cap_scale=True)
    actual_cm_delta_v = velocity - cm
    reservoir_cm_delta_v = centres - cm
    energy_after = 0.5e6 * (
        np.sum(masses[:, None] * (velocity - cm) ** 2)
        + np.sum(remaining[:, None] * (centres - cm) ** 2))
    momentum_after = (np.sum(masses[:, None] * velocity, axis=0)
                      + np.sum(remaining[:, None] * centres, axis=0))

    assert cap_scale < 1.0
    assert np.linalg.norm(actual_cm_delta_v, axis=1).max() <= cap + 1e-12
    assert np.linalg.norm(reservoir_cm_delta_v, axis=1).max() <= cap + 1e-12
    assert energy_after <= energy_before * (1.0 + 1e-12)
    assert np.allclose(momentum_after, parent_mass @ parent_v, atol=1e-8, rtol=1e-12)


def test_catastrophic_event_caps_final_fragment_delta_v_in_global_cm_frame(monkeypatch):
    def extreme_kicks(chi, rng):
        kicks = np.zeros((len(chi), 3))
        kicks[::2, 0] = 20.0
        kicks[1::2, 0] = -20.0
        return kicks

    monkeypatch.setattr(fr, "sample_delta_v_kms", extreme_kicks)
    sim = make_sim()
    ev = sim.trigger_breakup(
        1, 2, T_HIT,
        BreakupParams(impact_speed_kms=1.0, hypervelocity_threshold_kms=0.5, seed=8))
    assert ev.catastrophic

    diag = ev.summary()["delta_v_diagnostics"]
    cap_kms = 1.3 * ev.v_rel_kms
    assert diag["hypervelocity_cap_kms"] == pytest.approx(cap_kms)
    assert diag["hypervelocity_cap_applied"]
    assert diag["hypervelocity_cap_reference"] == "pre-impact two-parent centre-of-mass velocity"
    assert diag["final_max_delta_v_kms"] <= cap_kms + 1e-12
    assert diag["cm_frame_hypervelocity_cap_violation"] is False
    assert diag["hypervelocity_cap_violation"] is False
    assert diag["cm_frame_hypervelocity_cap_max_speed_kms"] <= cap_kms + 1e-12
    assert diag["final_max_cm_frame_state_speed_kms"] <= cap_kms + 1e-12
    assert ev.cm_energy_after_j <= ev.cm_energy_before_j * (1.0 + 1e-12)
    assert ev.cm_momentum_error_kg_kms < 1e-8


@pytest.mark.parametrize("impact_speed", [3.999999, 4.0])
def test_hypervelocity_cap_audit_is_not_applicable_at_or_below_threshold(
    monkeypatch, impact_speed
):
    def extreme_kicks(chi, rng):
        kicks = np.zeros((len(chi), 3))
        kicks[::2, 0] = 20.0
        kicks[1::2, 0] = -20.0
        return kicks

    monkeypatch.setattr(fr, "sample_delta_v_kms", extreme_kicks)
    sim = make_sim()
    ev = sim.trigger_breakup(
        1, 2, T_HIT,
        BreakupParams(impact_speed_kms=impact_speed,
                      hypervelocity_threshold_kms=4.0, seed=8),
    )
    diag = ev.summary()["delta_v_diagnostics"]

    assert ev.v_rel_kms == pytest.approx(impact_speed)
    assert diag["hypervelocity_cap_kms"] is None
    assert not diag["hypervelocity_cap_applicable"]
    assert diag["hypervelocity_cap_status"] == "not_applicable_below_threshold"
    assert not diag["hypervelocity_cap_applied"]
    assert not diag["hypervelocity_cap_violation"]
    assert diag["hypervelocity_cap_margin_kms"] is None


def test_hypervelocity_cap_audit_reports_not_needed_when_envelope_is_not_reached(
    monkeypatch,
):
    def zero_kicks(chi, rng):
        return np.zeros((len(chi), 3))

    monkeypatch.setattr(fr, "sample_delta_v_kms", zero_kicks)
    sim = make_sim()
    ev = sim.trigger_breakup(
        1, 2, T_HIT,
        BreakupParams(impact_speed_kms=10.0,
                      hypervelocity_threshold_kms=4.0, seed=8),
    )
    diag = ev.summary()["delta_v_diagnostics"]

    assert diag["hypervelocity_cap_applicable"]
    assert diag["hypervelocity_cap_status"] == "not_needed"
    assert not diag["hypervelocity_cap_applied"]
    assert not diag["hypervelocity_cap_violation"]
    assert diag["hypervelocity_cap_margin_kms"] >= -1e-12


def test_hypervelocity_cap_audit_reports_disabled_when_threshold_is_none():
    sim = make_sim(hypervelocity_threshold_kms=None)
    ev = sim.trigger_breakup(
        1, 2, T_HIT, BreakupParams(impact_speed_kms=10.0, seed=8)
    )
    diag = ev.summary()["delta_v_diagnostics"]

    assert diag["hypervelocity_threshold_kms"] is None
    assert diag["hypervelocity_cap_kms"] is None
    assert not diag["hypervelocity_cap_applicable"]
    assert diag["hypervelocity_cap_status"] == "disabled"
    assert not diag["hypervelocity_cap_applied"]
    assert not diag["hypervelocity_cap_violation"]
    assert diag["hypervelocity_cap_margin_kms"] is None


def test_seed_8_cloud_reconstruction_reapplies_global_cm_cap():
    sim = make_sim(reentry_altitude_km=-6000.0)
    ev = sim.trigger_breakup(
        1, 2, T_HIT,
        BreakupParams(impact_speed_kms=8.0, hypervelocity_threshold_kms=4.0, seed=8),
    )
    diag = ev.summary()["delta_v_diagnostics"]
    cap_kms = 1.3 * ev.v_rel_kms

    assert ev.catastrophic
    assert diag["cm_frame_hypervelocity_cap_violation"] is False
    assert diag["hypervelocity_cap_violation"] is False
    assert diag["cm_frame_hypervelocity_cap_max_speed_kms"] <= cap_kms + 1e-12
    assert diag["final_max_cm_frame_state_speed_kms"] <= cap_kms + 1e-12
    assert diag["final_max_delta_v_kms"] <= cap_kms + 1e-12
    assert ev.cm_energy_after_j <= ev.cm_energy_before_j * (1.0 + 1e-12)
    assert ev.cm_momentum_error_kg_kms < 1e-8
