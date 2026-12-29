"""Physical parameters of catalogue objects (src/data_pipeline/object_parameters.py)."""

import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src" / "data_pipeline"))
import object_parameters as op  # noqa: E402
import process_TLE_to_json as pipeline  # noqa: E402

from kessler_sim import catalogue, drag, orbits  # noqa: E402

DATASET = ROOT / "data" / "processed" / "satellites_state.json"
SUMMARY = ROOT / "data" / "metadata" / "simulation_summary.json"


# --- geometry and classification ----------------------------------------------------

def test_tumbling_area_formulas():
    assert op.tumbling_area(plates_m2=10.0) == pytest.approx(5.0)            # plate: half
    assert op.tumbling_area(box_m=(1.0, 1.0, 1.0)) == pytest.approx(1.5)     # cube: surface / 4
    # long thin cylinder: ~ pi d L / 4
    assert op.tumbling_area(cylinder_m=(100.0, 0.01)) == pytest.approx(math.pi * 0.01 * 100 / 4, rel=1e-3)


@pytest.mark.parametrize("line1, expected", [
    ("1 25544U 98067A   26316.5 ", (1998, 67)),
    ("1 56539U 23056AB  26316.5 ", (2023, 56)),
    ("1 69796U 26001A   26316.5 ", (2026, 1)),
    ("1 99999U          26316.5 ", None),
])
def test_cospar_launch(line1, expected):
    assert op.cospar_launch(line1) == expected


@pytest.mark.parametrize("launch, batch, expected", [
    ((2019, 74), 11, "starlink_v1_0"),
    ((2021, 44), 46, "starlink_v1_0"),
    ((2021, 59), 3, "starlink_v1_5"),
    ((2022, 10), 45, "starlink_v1_5"),
    ((2023, 13), 53, "starlink_v1_5"),
    ((2023, 26), 21, "starlink_v2_mini"),
    ((2024, 5), 20, "starlink_v2_mini"),
    ((2026, 2), 29, "starlink_v2_mini_opt"),
])
def test_starlink_generation(launch, batch, expected):
    assert op.starlink_type(launch, batch) == expected


@pytest.mark.parametrize("name, group, expected", [
    ("ONEWEB-0012", "active", "oneweb"),
    ("KUIPER-00147", "active", "kuiper"),
    ("QIANFAN-17", "active", "qianfan"),
    ("HULIANWANG DIGUI-05", "active", "guowang"),
    ("IRIDIUM 106", "active", "iridium_next"),
    ("FLOCK 4Y-12", "active", "cubesat_flock"),
    ("LEMUR-2-JOEL", "active", "cubesat_lemur"),
    ("HST", "active", "hst"),
    ("SENTINEL-2A", "active", "payload_unknown"),
    ("SL-16 R/B", "active", "rocket_body_sl16"),
    ("ZHUQUE-2E R/B", "active", "rocket_body_unknown"),
    ("FENGYUN 1C DEB", "fengyun-1c-debris", "debris"),
    ("COSMOS 2251", "cosmos-2251-debris", "debris"),
])
def test_classify(name, group, expected):
    assert op.classify(name, group, (2024, 1), 20) == expected


def test_type_table_is_physical():
    for t in op.TYPES.values():
        assert t.mass_kg > 0 and t.area_m2 > 0
        assert 1e-4 < t.area_m2 / t.mass_kg < 0.5, t.key
        assert t.category in ("active", "rocket_body")
        assert t.source


# --- object parameters ----------------------------------------------------------------

def test_intact_object_parameters():
    p = op.object_parameters("STARLINK-30000", "active", 60000, (2024, 5), 20)
    t = op.TYPES["starlink_v2_mini"]
    assert p["object_type"] == "starlink_v2_mini" and p["category"] == "active"
    assert p["mass_kg"] == t.mass_kg
    assert p["radius_m"] == pytest.approx(math.sqrt(t.area_m2 / math.pi), abs=1e-4)
    assert p["am_m2_per_kg"] == pytest.approx(t.area_m2 / t.mass_kg, rel=1e-4)
    assert p["maneuverable"] is True
    # a maneuvering satellite keeps its physical A/M even when a decay fit exists
    assert op.object_parameters("STARLINK-30000", "active", 60000, (2024, 5), 20,
                                am_fit=0.01)["am_m2_per_kg"] == p["am_m2_per_kg"]


def test_passive_object_uses_decay_fit_in_range():
    assert op.object_parameters("FLOCK 4Y-1", "active", 1, am_fit=0.009)["am_m2_per_kg"] == 0.009
    p = op.object_parameters("FLOCK 4Y-1", "active", 1, am_fit=5.0)       # out of range
    assert p["am_m2_per_kg"] == pytest.approx(op.TYPES["cubesat_flock"].area_m2 / 5.0, rel=1e-4)
    assert p["maneuverable"] is False


def test_station_primary_and_unknown_default():
    assert op.object_parameters("ISS (ZARYA)", "active", 25544)["object_type"] == "station_iss"
    p = op.object_parameters("SOME SAT", "active", 12345)
    assert (p["object_type"], p["mass_kg"], p["radius_m"], p["param_source"]) == \
        ("payload_unknown", 500.0, 1.5, "default")


def test_debris_area_uses_nasa_piecewise_area_law():
    lc, area, _, _, _ = op.debris_parameters(30001, "FENGYUN 1C DEB", 0.05)
    assert area == pytest.approx(op.sbm.average_cross_section_area_m2(lc), rel=1e-13)


def test_debris_parameters_deterministic_and_in_range():
    a = op.object_parameters("FENGYUN 1C DEB", "fengyun-1c-debris", 30001, am_fit=0.05)
    assert a == op.object_parameters("FENGYUN 1C DEB", "fengyun-1c-debris", 30001, am_fit=0.05)
    assert a["am_m2_per_kg"] == 0.05 and a["param_source"] == "sbm_size+decay_fit"
    lcs = []
    for norad in range(30000, 32000):
        p = op.object_parameters("X DEB", "fengyun-1c-debris", norad, am_fit=0.05)
        lc = 2 * p["radius_m"]
        assert op.DEBRIS_L_MIN_M - 1e-4 <= lc <= op.DEBRIS_L_MAX_M + 1e-4
        assert p["mass_kg"] == pytest.approx(p["area_m2"] / p["am_m2_per_kg"], rel=1e-3)
        lcs.append(lc)
    # SBM power law with exponent 1.71: median Lc = Lmin * 2^(1/1.71) for an untruncated law
    assert np.median(lcs) == pytest.approx(0.10 * 2 ** (1 / 1.71), rel=0.06)
    # no usable fit -> A/M from the SBM distribution (catalogue-size fragments: ~0.01-1 m^2/kg)
    p = op.object_parameters("X DEB", "fengyun-1c-debris", 30001, am_fit=None)
    assert p["param_source"] == "sbm_size+sbm_distribution" and 1e-3 < p["am_m2_per_kg"] < 3


def test_cloud_mass_cap():
    cloud = [dict(source_group="iridium-33-debris", category="debris", mass_kg=10.0, area_m2=0.5,
                  am_m2_per_kg=0.05, radius_m=0.48, param_source="sbm_size+decay_fit") for _ in range(100)]
    factors = op.cap_cloud_masses(cloud)
    assert factors["iridium-33-debris"] == pytest.approx(0.56)
    assert sum(o["mass_kg"] for o in cloud) == pytest.approx(560.0, rel=1e-3)
    assert all(o["am_m2_per_kg"] == 0.05 for o in cloud)
    assert all(o["area_m2"] == pytest.approx(o["mass_kg"] * 0.05, rel=1e-3) for o in cloud)
    for o in cloud:
        lc = 2.0 * o["radius_m"]
        assert o["area_m2"] == pytest.approx(op.sbm.average_cross_section_area_m2(lc), rel=2e-4)
    assert op.cap_cloud_masses(cloud) == {}      # already within the budget


def test_station_complex_members():
    def obj(i, x, vx):
        return {"norad_id": i, "position": {"x": x, "y": 0.0, "z": 0.0},
                "velocity": {"vx": vx, "vy": 7.66, "vz": 0.0}}
    objs = [obj(25544, 6790.0, 0.0), obj(1, 6790.05, 0.0001), obj(2, 6800.0, 0.0), obj(3, 6790.0, 0.5)]
    assert op.station_complex_members(objs) == {25544: [1]}


def test_fitted_area_to_mass_inverts_the_drag_model():
    epoch_jd = 2461357.45    # 2026-11-12
    am_true = np.array([0.003, 0.02, 0.1])
    a = orbits.R_MEAN + np.array([420.0, 550.0, 800.0])
    e = np.array([0.0005, 0.001, 0.01])
    atmosphere = pipeline.fit_atmosphere(epoch_jd)
    assert atmosphere.solar_cycle == "nominal" and 110 < drag.solar_flux(atmosphere, 0.0) < 125
    dadt, _ = drag.decay_rates(a, e, am_true, atmosphere, t=0.0)
    n = np.sqrt(orbits.MU / a ** 3)
    ndot = -1.5 * n / a * dadt
    objs = [{"_decay": (ak, ek, nk)} for ak, ek, nk in zip(a, e, ndot)] + [{"_decay": None}]
    fit = pipeline.fitted_area_to_mass(objs, epoch_jd)
    np.testing.assert_allclose(fit[:3], am_true, rtol=1e-9)
    assert np.isnan(fit[3])


# --- the shared dataset -----------------------------------------------------------------

@pytest.fixture(scope="module")
def dataset():
    return json.loads(DATASET.read_text(encoding="utf-8"))


def test_dataset_has_physical_parameters(dataset):
    for o in dataset:
        assert o["mass_kg"] > 0 and o["radius_m"] > 0 and o["area_m2"] > 0
        assert 1e-4 < o["am_m2_per_kg"] <= 1.0
        assert o["object_type"] in op.TYPES or o["object_type"] in ("debris", "debris_remnant")
        assert isinstance(o["maneuverable"], bool)


def test_dataset_debris_clouds_within_parent_mass(dataset):
    for group, parent_mass in op.DEBRIS_PARENT_MASS_KG.items():
        total = sum(o["mass_kg"] for o in dataset if o["source_group"] == group)
        assert total <= parent_mass * 1.001, group


def test_dataset_station_modules_merged(dataset):
    names = [o["name"] for o in dataset]
    assert "ISS (ZARYA)" in names and "CSS (TIANHE)" in names
    assert not any(n.startswith(("ISS (UNITY)", "ISS (ZVEZDA)", "CSS (WENTIAN)")) for n in names)
    summary = json.loads(SUMMARY.read_text(encoding="utf-8"))
    assert summary["total_objects"] == len(dataset)
    assert summary["record_reconciliation"]["merged_into_station_complex"] == \
        sum(len(v) for v in summary["station_complexes"].values())


def test_dataset_starlink_generations(dataset):
    types = {o["object_type"] for o in dataset if o["name"].startswith("STARLINK")}
    assert {"starlink_v1_5", "starlink_v2_mini", "starlink_v2_mini_opt"} <= types
    assert types <= {"starlink_v1_0", "starlink_v1_5", "starlink_v2_mini", "starlink_v2_mini_opt"}


def test_catalogue_loads_area_to_mass():
    table, _, _ = catalogue.load_catalogue(limit=300)
    assert np.all(np.isfinite(table.am_m2_per_kg))
    used = drag.area_to_mass(table.am_m2_per_kg, table.radius_m, table.mass_kg)
    np.testing.assert_allclose(used, table.am_m2_per_kg)
