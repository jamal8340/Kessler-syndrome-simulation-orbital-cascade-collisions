"""Fixtures of the P2 tests (imported explicitly; synthetic data only)."""
from pathlib import Path
import sys

import pytest

from kessler_sim import drag, fast_drag

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'tools'))
import v3_synthetic as synthetic  # noqa: E402
import v4_fixtures  # noqa: E402


@pytest.fixture()
def dense(tmp_path, monkeypatch):
    path = v4_fixtures.dense_catalogue(tmp_path / 'catalogue_full.json')
    synthetic.use(monkeypatch.setattr, path)
    synthetic.atmosphere(tmp_path / 'atmosphere', monkeypatch.setattr)
    yield path
    monkeypatch.undo()
    for table in (drag.solar_cycle_table, drag.forecast_ap_table, drag.ap_density_table):
        table.cache_clear()
    fast_drag.parameters.cache_clear()


def native():
    try:
        fast_drag._load()
    except (RuntimeError, OSError):
        return False
    return True
