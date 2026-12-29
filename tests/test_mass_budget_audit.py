import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import audit_mass_budget as audit


def test_audit_replays_current_mass_selection_and_closes_residual():
    row = audit._one_seed(audit.CASES[0], seed=8, l_min_m=0.1)

    assert row["n_candidates"] == round(row["n_expected"])
    assert row["retained_count"] + row["dropped_count"] == row["n_candidates"]
    assert row["retained_mass_kg"] <= row["budget_kg"] + 1e-10
    assert row["mass_closure_error_kg"] == pytest.approx(0.0, abs=1e-10)


def test_audit_is_deterministic_for_fixed_seed():
    first = audit._one_seed(audit.CASES[0], seed=42, l_min_m=0.1)
    second = audit._one_seed(audit.CASES[0], seed=42, l_min_m=0.1)

    assert first == second


def test_audit_exposes_over_budget_sampling_for_reference_case():
    report = audit.audit_case(audit.CASES[0], seeds=20, seed_start=0, l_min_m=0.1)
    summary = report["current_algorithm_summary"]

    assert summary["fraction_seeds_raw_mass_over_budget"] > 0.0
    assert summary["dropped_count"]["mean"] > 0.0
    assert summary["dropped_candidate_mass_kg"]["mean"] > 0.0
