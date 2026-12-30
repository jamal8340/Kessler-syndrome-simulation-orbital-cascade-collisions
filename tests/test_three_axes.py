import sys
from pathlib import Path
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'tools'))
from validate_three_axes import uniform_cube, historical


def test_uniform_cube_intensity_matches_independent_reference():
    report = uniform_cube(repeats=500)
    assert len(report) == 3
    for row in report:
        assert row['saturated'] == 0
        assert abs(row['relative_error']) < .08
        assert row['standard_error'] > 0
        assert row['measured_mean'] == pytest.approx(row['analytic_intensity'], rel=.08)


def test_historical_counts_monotonic_and_invariants():
    report = historical(2, [.1])
    assert len(report) == 2
    for row in report:
        assert row['invariant_violations'] == 0
        assert row['effective_l_min_m']['mean'] == pytest.approx(.1)
        for seed in row['per_seed']:
            for p in seed['parents'].values():
                assert 0 <= p['count_2026'] <= p['count_2016'] <= p['initial']
        for p in row['parents'].values():
            assert p['observed_catalogue_ratio'] == pytest.approx(p['observed_2026']/p['observed_2016'])
