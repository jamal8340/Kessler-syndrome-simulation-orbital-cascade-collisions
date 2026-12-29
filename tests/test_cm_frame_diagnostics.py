import numpy as np
import pytest

from kessler_sim.breakup import _cm_frame_diagnostics, _direction_tensor_diagnostics


def test_cm_frame_diagnostics_subtracts_preimpact_system_cm_velocity():
    v_cm = np.array([7.0, -2.0, 1.0])
    fragment_velocity = v_cm + np.array([
        [0.1, 0.0, 0.0],
        [-0.1, 0.0, 0.0],
    ])
    masses = np.array([2.0, 2.0])

    result = _cm_frame_diagnostics(
        fragment_velocity, v_cm, masses, energy_cm_j=1_000_000.0, cap_kms=0.2
    )

    assert result["cm_frame_fragment_speed_mps"]["p50_mps"] == pytest.approx(100.0)
    assert result["cm_frame_fragment_speed_mps"]["max_mps"] == pytest.approx(100.0)
    assert result["cm_frame_fragment_direction_resultant"] == pytest.approx(0.0)
    assert result["cm_frame_tracked_fragment_momentum_norm_kg_kms"] == pytest.approx(0.0)
    assert result["cm_frame_hypervelocity_cap_violation"] is False
    assert result["cm_frame_hypervelocity_cap_margin_kms"] == pytest.approx(0.1)


def test_cm_frame_cap_reports_violation_without_mutating_input():
    v_cm = np.array([4.0, 0.0, 0.0])
    fragment_velocity = v_cm + np.array([
        [2.0, 0.0, 0.0],
        [-2.0, 0.0, 0.0],
    ])
    original = fragment_velocity.copy()

    result = _cm_frame_diagnostics(
        fragment_velocity, v_cm, np.array([1.0, 1.0]),
        energy_cm_j=10_000_000.0, cap_kms=1.0
    )

    assert result["cm_frame_hypervelocity_cap_violation"] is True
    assert result["cm_frame_hypervelocity_cap_margin_kms"] == pytest.approx(-1.0)
    np.testing.assert_array_equal(fragment_velocity, original)


def test_cm_frame_diagnostics_handles_empty_fragment_set():
    result = _cm_frame_diagnostics(
        np.empty((0, 3)), np.array([7.0, 0.0, 0.0]),
        np.empty(0), energy_cm_j=100.0, cap_kms=1.0
    )

    assert result["cm_frame_fragment_speed_mps"]["count"] == 0
    assert result["cm_frame_fragment_speed_mps"]["max_mps"] is None
    assert result["cm_frame_fragment_direction_resultant"] is None
    assert result["cm_frame_tracked_fragment_momentum_norm_kg_kms"] == 0.0
    assert result["cm_frame_hypervelocity_cap_violation"] is False


def test_cm_frame_cap_check_includes_untracked_reservoir():
    v_cm = np.array([3.0, -1.0, 0.5])
    fragment_velocity = v_cm + np.array([[0.2, 0.0, 0.0]])
    reservoir_velocity = v_cm + np.array([[1.1, 0.0, 0.0], [-0.4, 0.0, 0.0]])
    result = _cm_frame_diagnostics(
        fragment_velocity, v_cm, np.array([2.0]), energy_cm_j=100.0, cap_kms=1.0,
        reservoir_velocity_kms=reservoir_velocity, reservoir_mass_kg=np.array([3.0, 4.0]),
    )

    assert result["cm_frame_hypervelocity_cap_max_speed_kms"] == pytest.approx(1.1)
    assert result["cm_frame_hypervelocity_cap_violation"] is True
    assert result["cm_frame_hypervelocity_cap_margin_kms"] == pytest.approx(-0.1)
    assert result["cm_frame_reservoir_speed_mps"]["max_mps"] == pytest.approx(1100.0)


def test_direction_tensor_identifies_an_isotropic_sample():
    rng = np.random.default_rng(2026)
    sample = rng.normal(size=(20000, 3))
    result = _direction_tensor_diagnostics(sample)

    assert result["count"] == 20000
    assert result["eigenvalues"] == pytest.approx([1 / 3] * 3, abs=0.015)
    assert result["anisotropy_frobenius"] < 0.02


def test_direction_tensor_detects_a_bipolar_axis():
    sample = np.tile(np.array([[1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]]), (100, 1))
    result = _direction_tensor_diagnostics(sample)

    assert result["eigenvalues"] == pytest.approx([0.0, 0.0, 1.0], abs=1e-12)
    assert result["anisotropy_frobenius"] == pytest.approx(np.sqrt(2 / 3))
