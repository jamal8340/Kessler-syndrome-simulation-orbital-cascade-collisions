"""Point 3: validation of the orbit propagation (J2, J2^2, J4) and of the drag atmosphere.

Reference data: SGP4 for the real catalogue, NRLMSIS 2.1 (tabulated in drag.py) and the
NASA MSFC solar-cycle prediction. Numbers and sources: docs/ORBIT_VALIDATION.md.
"""
import numpy as np
import pytest

from kessler_sim import DragConfig, Simulation, catalogue, drag, orbits
from kessler_sim.drag_demo import reference_fragments

DAY = 86400.0
YEAR = 365.25 * DAY
DATASET_EPOCH_JD = 2461357.451435185      # 2026-11-12 22:50:04 UTC


@pytest.fixture(scope="module")
def catalogue_vs_sgp4():
    """Our model and SGP4 30 days after the epoch, for LEO objects above 600 km."""
    table, epoch_jd, _ = catalogue.load_catalogue()
    tles = catalogue.read_tle_records(catalogue.DEFAULT_TLE_DIR)
    el = table.elements
    perigee = orbits.perigee_radius(el) - orbits.R_MEAN
    rows = np.flatnonzero((perigee > 600) & (perigee < 2000) & (el.e < 0.1))
    rows = np.sort(np.random.default_rng(3).choice(rows, size=min(400, len(rows)), replace=False))
    sub = el.take(rows)
    t = 30 * DAY
    r_ours, _ = orbits.elements_to_state(sub, t)
    raan_dot = orbits.secular_rates(sub)[0]
    p = sub.a * (1 - sub.e ** 2)
    raan_dot_j2 = -1.5 * orbits.J2 * (orbits.R_EQ / p) ** 2 * np.sqrt(orbits.MU / sub.a ** 3) * np.cos(sub.i)
    jd = epoch_jd + t / DAY
    whole = np.floor(jd - 0.5) + 0.5
    dist, draan, draan_j2 = [], [], []
    for k, row in enumerate(rows):
        sat = tles[int(table.ids[row])]
        err, r, _ = sat.sgp4(whole, jd - whole)
        assert err == 0
        dist.append(np.linalg.norm(r_ours[k] - r))
        wrap = lambda x: np.degrees((x + np.pi) % (2 * np.pi) - np.pi)
        draan.append(wrap(sat.Om - (sub.raan[k] + raan_dot[k] * t)))
        draan_j2.append(wrap(sat.Om - (sub.raan[k] + raan_dot_j2[k] * t)))
    return np.array(dist), np.abs(draan), np.abs(draan_j2)


def test_position_matches_sgp4_after_30_days(catalogue_vs_sgp4):
    dist, _, _ = catalogue_vs_sgp4
    assert len(dist) >= 300
    # ~10 km is the short-period J2 motion that a mean-element model leaves out
    assert np.median(dist) < 20.0
    assert np.percentile(dist, 95) < 40.0


def test_higher_order_terms_fix_the_nodal_drift(catalogue_vs_sgp4):
    _, draan, draan_j2 = catalogue_vs_sgp4
    assert np.median(draan) < 0.005               # degrees after 30 days
    assert np.median(draan_j2) > 5 * np.median(draan)


def test_sun_synchronous_rate_with_higher_order_terms():
    el = orbits.Elements(np.array([orbits.R_EQ + 800.0]), np.array([0.001]), np.radians([98.6]),
                         np.zeros(1), np.zeros(1), np.zeros(1))
    raan_dot = orbits.secular_rates(el)[0][0]
    assert np.degrees(raan_dot) * DAY == pytest.approx(360 / 365.2422, rel=0.01)


# --- atmosphere ---------------------------------------------------------------------------

def test_msis_table_nodes_monotonic_and_clipped():
    h = drag._HEIGHT
    for row, f107 in zip(drag._MSIS_DENSITY, drag._F107):
        np.testing.assert_allclose(drag.atmospheric_density(h, f107), row, rtol=1e-12)
    assert np.all(np.diff(drag._MSIS_DENSITY, axis=0) > 0)       # denser at higher activity
    assert np.all(np.diff(drag._MSIS_DENSITY, axis=1) < 0)       # thinner with height
    fine = np.linspace(150, 2000, 2000)
    for f107 in (70, 85, 116, 180, 250):
        rho = drag.atmospheric_density(fine, f107)
        assert np.all(rho > 0) and np.all(np.diff(rho) < 0)
    assert drag.atmospheric_density(500, 40) == drag.atmospheric_density(500, 70)
    assert drag.atmospheric_density(500, 400) == drag.atmospheric_density(500, 250)
    mid = drag.atmospheric_density(500, 125)
    assert drag.atmospheric_density(500, 100) < mid < drag.atmospheric_density(500, 150)


def test_static_table_corresponds_to_moderate_activity():
    ratio = drag._DENSITY / drag._MSIS_DENSITY[list(drag._F107).index(150)]
    assert np.all((0.6 < ratio) & (ratio < 1.25))
    # but solar activity changes the density far more than that, up to ~30x at 500-600 km
    swing = drag.atmospheric_density(np.array([400, 500, 600, 800]), 250) / \
        drag.atmospheric_density(np.array([400, 500, 600, 800]), 70)
    assert np.all(swing > 10) and swing.max() > 25


def test_default_atmosphere_is_unchanged_static_table():
    cfg = DragConfig()
    assert drag.solar_flux(cfg, 1e8) is None
    np.testing.assert_allclose(drag.atmospheric_density(drag._HEIGHT), drag._DENSITY, rtol=1e-12)
    a = orbits.R_MEAN + np.array([350.0, 500.0, 800.0])
    np.testing.assert_array_equal(drag.decay_rates(a, 0.001, 0.01, cfg)[0],
                                  drag.decay_rates(a, 0.001, 0.01, cfg, t=5 * YEAR)[0])


def test_decay_scales_with_solar_activity():
    a = orbits.R_MEAN + 500.0
    low = drag.decay_rates(a, 0.0, 0.01, DragConfig(f107=70))[0]
    high = drag.decay_rates(a, 0.0, 0.01, DragConfig(f107=250))[0]
    assert high / low == pytest.approx(drag.atmospheric_density(500, 250) / drag.atmospheric_density(500, 70), rel=1e-9)


# --- NASA MSFC solar cycle ----------------------------------------------------------------

def test_solar_cycle_table_from_nasa_prediction():
    years, curves = drag.solar_cycle_table()
    assert len(years) == 185 and years[0] == pytest.approx(2026.417) and years[-1] == pytest.approx(2041.7503)
    assert np.allclose(np.diff(years), 1 / 12, atol=1e-3)
    assert np.all(curves["low"] <= curves["nominal"]) and np.all(curves["nominal"] <= curves["high"])
    assert curves["nominal"].max() == pytest.approx(150.3)          # cycle 26 maximum, late 2034
    assert years[np.argmax(curves["nominal"])] == pytest.approx(2034.8337)


def test_solar_flux_follows_the_prediction_and_repeats_the_last_cycle():
    nominal = DragConfig(solar_cycle="nominal", epoch_jd=DATASET_EPOCH_JD)
    # 13-month smoothed prediction for Nov/Dec 2026: 116.6 / 114.8 sfu (observed 16 Nov: 123)
    assert 114.0 < drag.solar_flux(nominal, 0.0) < 117.0
    t = np.linspace(0, 50 * YEAR, 2000)
    f = {level: drag.solar_flux(DragConfig(solar_cycle=level, epoch_jd=DATASET_EPOCH_JD), t)
         for level in drag.SOLAR_CYCLES}
    assert np.all(f["low"] <= f["nominal"]) and np.all(f["nominal"] <= f["high"])
    assert 66 < f["low"].min() and f["high"].max() < 240
    years, _ = drag.solar_cycle_table()
    end = (years[-1] - drag.decimal_year(DATASET_EPOCH_JD)) * YEAR
    period = (years[-1] - 2030.8337) * YEAR      # minimum (Nov 2030) to the end of the file
    later = end + np.array([0.1, 2.0, 5.0, 9.0]) * YEAR
    np.testing.assert_allclose(drag.solar_flux(nominal, later), drag.solar_flux(nominal, later + period), atol=1e-9)
    # Before the file: the same cycle repeated backwards puts February 2009 (Iridium 33 x
    # Cosmos 2251) at the solar minimum, as observed (F10.7 ~70 sfu)
    assert drag.solar_flux(DragConfig(solar_cycle="nominal", epoch_jd=2454873.2), 0.0) < 75


def test_solar_options_are_validated():
    with pytest.raises(ValueError):
        DragConfig(f107=60)
    with pytest.raises(ValueError):
        DragConfig(solar_cycle="maximum")
    with pytest.raises(ValueError):
        DragConfig(f107=150, solar_cycle="nominal")
    with pytest.raises(ValueError):
        DragConfig(epoch_jd=np.nan)
    with pytest.raises(ValueError):
        drag.solar_flux(DragConfig(solar_cycle="nominal"), 0.0)       # epoch unknown
    with pytest.raises(ValueError):
        drag.solar_flux(DragConfig(solar_cycle="nominal", epoch_jd=DATASET_EPOCH_JD))   # time unknown


def test_enable_drag_anchors_the_cycle_at_the_simulation_epoch():
    sim = Simulation(epoch_jd=DATASET_EPOCH_JD)
    sim.enable_drag(DragConfig(solar_cycle="high"))
    assert sim.drag_config.epoch_jd == DATASET_EPOCH_JD and sim.drag_config.solar_cycle == "high"
    with pytest.raises(ValueError):
        Simulation(epoch_jd=DATASET_EPOCH_JD).enable_drag(DragConfig(solar_cycle="high", epoch_jd=2451545.0))


def _lifetime_400km_days(**options):
    sim = reference_fragments()          # A/M = 0.02 m^2/kg at 400 and 800 km, dataset epoch
    assert sim.epoch_jd == pytest.approx(DATASET_EPOCH_JD)
    sim.enable_drag(DragConfig(**options), t=0.0)
    sim.advance_drag(3 * YEAR)
    return sim.reentries[1] / DAY


def test_lifetime_follows_solar_activity():
    lifetime = {name: _lifetime_400km_days(**opts) for name, opts in {
        "static": {}, "F70": dict(f107=70), "F250": dict(f107=250),
        "low": dict(solar_cycle="low"), "nominal": dict(solar_cycle="nominal"),
        "high": dict(solar_cycle="high")}.items()}
    assert lifetime["static"] == pytest.approx(70, abs=2)       # documented reference value
    assert lifetime["F250"] < lifetime["high"] < lifetime["nominal"] < lifetime["low"] < lifetime["F70"]
    assert lifetime["F70"] / lifetime["F250"] > 5


def test_known_objects_decay_like_their_geometry():
    """Observed decay of objects with known mass and area, in NRLMSIS at the epoch's F10.7."""
    table, epoch_jd, _ = catalogue.load_catalogue()
    el = table.elements
    observed = -(2.0 / 3.0) * el.a / np.sqrt(orbits.MU / el.a ** 3) * el.ndot
    cfg = DragConfig(solar_cycle="nominal", epoch_jd=epoch_jd)
    unit = drag.decay_rates(el.a, np.clip(el.e, 0, 0.99), np.ones(len(table)), cfg, t=0.0)[0]
    known = {25544: 1500 / 420000, 20580: 68.9 / 11110}        # ISS, Hubble: area / mass
    for norad, am in known.items():
        row = table.row(norad)
        assert observed[row] / unit[row] == pytest.approx(am, rel=0.15)
