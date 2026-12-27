"""Family model estimates and the expanded GP importer hook."""
import math
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src" / "data_pipeline"))
from rocket_parameters import ROCKET_MODELS, rocket_parameters


def test_rocket_families_not_interchangeable():
    assert rocket_parameters("SL-12 R/B(2)")["mass_kg"] == 2440
    assert rocket_parameters("  sl-12   r/b(aux motor) ")["mass_kg"] == 56
    assert rocket_parameters("ELECTRON KICK STAGE R/B")["mass_kg"] == 40
    assert rocket_parameters("SL-8 R/B")["mass_kg"] == 1435
    assert rocket_parameters("SL-12 R/B(1)") is None
    assert rocket_parameters("DELTA 1 R/B") is None
    assert rocket_parameters("SL-8 DEB") is None
    assert rocket_parameters("SL-80 R/B") is None
    assert rocket_parameters("SL-16 R/B") is None  # preserve existing F7 model


@pytest.mark.parametrize("name", sorted(ROCKET_MODELS))
def test_geometry_and_passivity(name):
    model = ROCKET_MODELS[name]
    p = rocket_parameters(name)
    expected_area = math.pi * model.diameter_m * (model.length_m + model.diameter_m / 2) / 4
    assert p["category"] == "rocket_body" and p["maneuverable"] is False
    assert p["mass_kg"] > 0 and p["radius_m"] > 0 and p["am_m2_per_kg"] > 0
    assert p["area_m2"] == pytest.approx(expected_area, abs=.00005)
    assert p["radius_m"] == pytest.approx(math.sqrt(expected_area / math.pi), abs=.00005)
    assert p["am_m2_per_kg"] == pytest.approx(expected_area / model.mass_kg, abs=.0000005)
    assert p["physical_reference"]
    assert ("proxy" in p["param_source"]) == model.proxy


def test_fitted_am_is_not_geometry_or_mass():
    before = rocket_parameters("SL-8 R/B")
    after = rocket_parameters("SL-8 R/B", .012345)
    for key in ("mass_kg", "radius_m", "area_m2", "geometric_am_m2_per_kg"):
        assert before[key] == after[key]
    assert after["am_m2_per_kg"] == .012345
    assert after["param_source"].endswith("+decay_fit")
    assert rocket_parameters("SL-8 R/B", float("nan")) == before
