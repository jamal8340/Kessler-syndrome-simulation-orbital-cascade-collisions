"""Opt-in co-rotating atmosphere and geomagnetic Ap; Python and C++ must agree."""
import numpy as np
import pytest

from kessler_sim import drag, fast_drag, orbits
from kessler_sim.drag import DragConfig

EPOCH = 2461400.5


def decay(cfg, inc_deg, a=6878., e=.01):
    da, de = drag.decay_rates(a, e, .1, cfg, 0., np.radians(inc_deg))
    return float(da), float(de)


def test_corotation_matches_the_known_factor():
    still = DragConfig(f107=150.)
    moving = DragConfig(f107=150., corotation=True)
    base, _ = decay(still, 0., e=0.)
    v = np.sqrt(orbits.MU / 6878.)
    factor = (1 - drag.OMEGA_EARTH * 6878. / v) ** 2      # circular equatorial orbit
    assert decay(moving, 0., e=0.)[0] / base == pytest.approx(factor, rel=2e-3)
    assert decay(moving, 180., e=0.)[0] < base            # retrograde decays faster
    assert decay(moving, 0., e=0.)[1] == 0.


def test_corotation_eccentricity_rate_matches_direct_averaging():
    """de/dt against a brute-force average of the Gauss equations in three dimensions."""
    a, e, inc = 7000., .05, np.radians(30.)
    cfg = DragConfig(f107=150., corotation=True)
    big_e = np.linspace(0, 2 * np.pi, 721)[:-1]
    totals = np.zeros(2)
    weights = 0.
    for argp in np.linspace(0, 2 * np.pi, 73)[:-1]:
        nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(big_e / 2), np.sqrt(1 - e) * np.cos(big_e / 2))
        r = a * (1 - e * np.cos(big_e))
        h = np.sqrt(orbits.MU * a * (1 - e * e))
        u = nu + argp
        radial = np.stack([np.cos(u), np.sin(u) * np.cos(inc), np.sin(u) * np.sin(inc)], 1)
        along = np.stack([-np.sin(u), np.cos(u) * np.cos(inc), np.cos(u) * np.sin(inc)], 1)
        v = (orbits.MU / h * e * np.sin(nu))[:, None] * radial + (h / r)[:, None] * along
        position = r[:, None] * radial
        relative = v - np.cross([0, 0, drag.OMEGA_EARTH], position)
        rho = drag.atmospheric_density(r - orbits.R_MEAN, 150.)
        force = -(cfg.cd * .1 * rho * np.linalg.norm(relative, axis=1) * 1000 / 2)[:, None] * relative
        da = 2 * a * a / orbits.MU * np.sum(v * force, axis=1)
        momentum = np.cross(position, v)
        dh = np.sum(np.cross(position, force) * momentum, axis=1) / h
        de = (h * h * da / (orbits.MU * a * a) - 2 * h * dh / (orbits.MU * a)) / (2 * e)
        w = 1 - e * np.cos(big_e)
        totals += [np.sum(da * w), np.sum(de * w)]
        weights += w.sum()
    expected = totals / weights
    got = np.array(drag.decay_rates(a, e, .1, cfg, 0., inc)).ravel()
    np.testing.assert_allclose(got, expected, rtol=2e-3)


def test_ap_table_and_activity():
    heights = np.array([200., 400., 800., 1100.])
    old = drag.atmospheric_density(heights, 150.)
    near = drag.atmospheric_density(heights, 150., 17.)     # the Ap paired with 150 sfu
    np.testing.assert_allclose(near, old, rtol=.03)
    assert np.all(drag.atmospheric_density(heights[:2], 150., 50.) > near[:2])
    cfg = DragConfig(solar_cycle="observed", epoch_jd=2455000.5, ap="series")
    assert 0 < drag.geomagnetic_index(cfg, 0.) < 80


@pytest.mark.parametrize("bad", [dict(ap=10.), dict(f107=150., ap="series"),
                                 dict(f107=150., ap=-1.)])
def test_invalid_ap(bad):
    with pytest.raises(ValueError):
        DragConfig(**bad)


def test_inclination_is_required():
    with pytest.raises(ValueError):
        drag.decay_rates(7000., .01, .1, DragConfig(f107=150., corotation=True))


@pytest.mark.parametrize("options", [dict(), dict(corotation=True), dict(ap="series"),
                                     dict(corotation=True, ap="series"), dict(ap=30.)])
def test_native_matches_python(options):
    if not fast_drag.LIBRARY.exists():
        pytest.skip("native library not built")
    cfg = DragConfig(solar_cycle="nominal", epoch_jd=EPOCH, max_step_s=30 * drag.DAY, **options)
    n = 40
    rng = np.random.default_rng(3)
    el = orbits.Elements(rng.uniform(6700, 7400, n), rng.uniform(0, .02, n),
                         rng.uniform(0, np.pi, n), np.zeros(n), np.zeros(n), np.zeros(n))
    am = rng.uniform(.02, 1., n)
    until = 3 * 365.25 * drag.DAY
    native = drag.plan_segments(el, 0., am, cfg)
    reference = native.copy()
    deaths = np.full(n, np.inf)
    assert fast_drag.run(n, native, am, until, deaths, *fast_drag.parameters(cfg),
                         fast_drag.forecast_extension(cfg)) == 0
    for k in range(n):
        row = reference[k:k + 1]
        while row[0, drag.END] <= until:
            t = row[0, drag.END]
            now = drag.segment_elements(row, np.array([t]))
            if now.a[0] * (1 - now.e[0]) <= orbits.R_MEAN + cfg.reentry_altitude_km + 1e-8:
                assert deaths[k] == pytest.approx(t, rel=1e-9)
                break
            row = drag.plan_segments(now, t, am[k:k + 1], cfg)
        else:
            assert np.isinf(deaths[k])
            np.testing.assert_allclose(native[k, [drag.A, drag.E]], row[0, [drag.A, drag.E]],
                                       rtol=1e-9, atol=1e-12)
