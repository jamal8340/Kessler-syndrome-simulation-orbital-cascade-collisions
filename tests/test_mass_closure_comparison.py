import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'tools'))
import compare_mass_closure as audit


def test_finite_bin_count():
    assert audit.bin_count(1460., .1, 1.) == round(
        audit.fr.expected_fragment_count(1460., .1) - audit.fr.expected_fragment_count(1460., 1.))
    assert audit.bin_count(1460., 1., 1.) == 0


def test_reproducibility_and_baseline():
    row = audit.one_seed(audit.CASES[0], 8)
    assert row == audit.one_seed(audit.CASES[0], 8)
    a, b = audit.bodies(audit.CASES[0])
    res = audit.fr.simulate_collision(a, b, seed=8, l_min_m=.1)
    assert row['current']['tracked_count'] == res.n_fragments
    assert row['current']['tracked_mass_kg'] == pytest.approx(res.mass_kg.sum())
    assert row['current']['mass_closure_error_kg'] < 1e-9
    assert not row['current']['cap_violation']
    assert row['current']['momentum_error_kg_kms'] < 1e-8
    assert row['current']['energy_fraction'] <= 1 + 1e-12


def test_sensitivity_bookkeeping():
    row = audit.one_seed(audit.CASES[0], 8)
    total = sum(audit.CASES[0][1:3])
    for s in row['sensitivity']:
        assert s['remaining_mass_kg'] == pytest.approx(
            total * (1 - s['reserve_fraction']) - row['truncated']['mass_0_1_to_1m_kg'])
        if s['positive_mass_for_large']:
            assert s['sampled_large_mass_kg'] / s['required_am_multiplier'] == pytest.approx(s['remaining_mass_kg'])
        else:
            assert s['required_am_multiplier'] is None
            assert not s['trial_fits_budget']


@pytest.mark.parametrize('case', audit.CASES[3:])
def test_noncat_separates_bookkeeping_without_claiming_physical_split(case):
    row = audit.one_seed(case, 8)
    assert not row['catastrophic']
    assert 'sensitivity' not in row
    assert sum(row['noncat_bookkeeping'].values()) == pytest.approx(row['current']['aggregate_residual_kg'])
    assert row['current']['mass_closure_error_kg'] < 1e-9
