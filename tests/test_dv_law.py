"""The optional, not validated delta-v law and its calibration helpers."""
import json
from pathlib import Path
import sys

import numpy as np
import pytest

from collision_physics import fragmentation as fr
from kessler_sim import load_scenario
from kessler_sim.scenario import resolve

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'tools'))
import calibrate_dv as cal  # noqa: E402
import tle_analysis as tle  # noqa: E402

CHI = np.linspace(-2., 0., 5000)


def speeds(law, seed=1):
    return np.linalg.norm(fr.sample_delta_v_kms(CHI, np.random.default_rng(seed), law), axis=1)


def test_default_law_is_the_sbm():
    np.testing.assert_allclose(speeds(fr.DeltaVLaw()), speeds(None), rtol=1e-12)


def test_parameters_act_as_documented():
    x = CHI
    flat = np.log10(speeds(fr.DeltaVLaw(slope=0., pivot=-1.)) * 1000)
    assert np.polyfit(x, flat, 1)[0] == pytest.approx(0., abs=.02)
    shifted = speeds(fr.DeltaVLaw(level_shift=-.3))
    np.testing.assert_allclose(shifted / speeds(None), 10 ** -.3, rtol=1e-12)
    explosion = np.log10(speeds(fr.DeltaVLaw(explosion_fraction=1.)) * 1000)
    assert np.polyfit(x, explosion, 1)[0] == pytest.approx(.2, abs=.02)


@pytest.mark.parametrize('bad', [dict(slope=-1.), dict(explosion_fraction=2.),
                                 dict(level_shift=np.nan)])
def test_invalid_law(bad):
    with pytest.raises(ValueError):
        fr.DeltaVLaw(**bad)


def test_scenario_option_keeps_the_balances(tmp_path):
    spec = json.loads(resolve('iridium_cosmos_2009').read_text())
    spec.update(dv_law=dict(slope=.3, explosion_fraction=.5))
    path = tmp_path / 'x.json'
    path.write_text(json.dumps(spec))
    ev = load_scenario(path).events[0]
    base = load_scenario('iridium_cosmos_2009').events[0]
    assert ev.n_fragments > 0 and ev.cm_momentum_error_kg_kms < 1e-8
    assert ev.cm_energy_after_j <= ev.cm_energy_before_j * (1 + 1e-10)
    assert ev.delta_v_diagnostics['dv_law_experimental']['slope'] == .3
    assert 'dv_law_experimental' not in base.delta_v_diagnostics


def test_criteria():
    ref = dict(W_da=2., W_di=1., W_e=.3, N=.8)
    good = dict(W_da=.5, W_di=.4, R_da=1., R_di=1.1, W_e=.3, N=.8)
    assert all(cal.criteria(good, ref, .1).values())
    bad = dict(good, W_da=1.9, R_di=2., W_e=.9, N=.3)
    assert not any(cal.criteria(bad, ref, .1).values())


def test_ballistic_fit_recovers_area_to_mass_and_event_axis():
    from kessler_sim import drag
    jd_event = 2455000.5
    jd = jd_event + np.arange(20., 320., 2.)
    cfg = drag.DragConfig(solar_cycle='observed', epoch_jd=jd_event)
    a, previous, t_previous = [], 6900., 0.
    for t in (jd - jd_event) * drag.DAY:
        rate, _ = drag.decay_rates(previous, .001, .2, cfg, t_previous)
        previous += float(rate) * (t - t_previous)
        a.append(previous)
        t_previous = t
    table = np.column_stack((jd, a, np.full(len(jd), .001), np.full(len(jd), 74.)))
    fit = tle.fit_ballistic(table, jd_event, {}, np.random.default_rng(1))
    assert fit['usable'] and fit['am'] == pytest.approx(.2, rel=.03)
    assert fit['a_event'] == pytest.approx(6900., abs=.3)
    assert not tle.fit_ballistic(table[:5], jd_event, {}, np.random.default_rng(1))['usable']


def test_slope_correction_for_noise():
    rng = np.random.default_rng(2)
    x = rng.normal(-1, .4, 4000)
    dv = 10 ** (.6 * x + 2 + rng.normal(0, .1, 4000))
    noisy = x + rng.normal(0, .2, 4000)
    fit = tle.slope_fit(10 ** noisy, dv, np.full(4000, .2), rng)
    assert fit['slope'] < .55 and fit['corrected'] == pytest.approx(.6, abs=.03)
