"""The optional, not validated A/M law and its calibration helpers."""
import json
from pathlib import Path
import sys

import numpy as np
import pytest

from collision_physics import fragmentation as fr
from kessler_sim import load_scenario
from kessler_sim.scenario import resolve

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'tools'))
import calibrate_am as am  # noqa: E402

LC = np.geomspace(.1, 1., 2000)


def sample():
    return fr.sample_nasa_log_am(LC, 'SC', np.random.default_rng(4))


def test_law_moves_the_nasa_distribution():
    chi = sample()
    assert fr.AMLaw().apply(chi, LC, 'SC') is chi
    np.testing.assert_allclose(fr.AMLaw(shift=.2).apply(chi, LC, 'SC') - chi, .2)
    weights, mu, _ = fr.nasa_am_components(LC, 'SC')
    mean = np.sum(weights * mu, axis=-1)
    np.testing.assert_allclose(fr.AMLaw(width=2.).apply(chi, LC, 'SC') - mean, 2 * (chi - mean))
    slope = fr.AMLaw(size_slope=-.5).apply(chi, LC, 'SC') - chi
    np.testing.assert_allclose(slope, -.5 * np.log10(LC / fr.AM_PIVOT_M))


@pytest.mark.parametrize('bad', [dict(shift=2.), dict(width=0.), dict(size_slope=np.nan)])
def test_invalid_law(bad):
    with pytest.raises(ValueError):
        fr.AMLaw(**bad)


def run(tmp_path, **changes):
    spec = json.loads(resolve('iridium_cosmos_2009').read_text())
    spec.update(am_model='parental_v2', max_proxy_fraction=.5, track_residual_remnants=True)
    for obj in spec['objects']:
        obj['am_parent_type'] = 'SC'
    for key, value in changes.items():
        if key == 'classes':
            for obj in spec['objects']:
                obj['am_class'] = value[obj['id']]
        else:
            spec[key] = value
    path = tmp_path / 'x.json'
    path.write_text(json.dumps(spec))
    return load_scenario(path)


def test_scenario_law_changes_only_its_class_and_keeps_the_balances(tmp_path):
    base = run(tmp_path).events[0]
    sim = run(tmp_path, classes={24946: 'panel', 22675: 'cylinder'},
              am_laws=dict(panel=dict(shift=.3), cylinder=dict()))
    ev = sim.events[0]

    def medians(model, event):
        rows = np.array([model.table.row(i) for i in event.fragment_ids])
        values = np.log10(model.table.am_m2_per_kg[rows])
        return [np.median(values[event.fragment_origin_ids == p]) for p in (24946, 22675)]

    before, after = medians(run(tmp_path), base), medians(sim, ev)
    assert after[0] - before[0] > .2 and after[1] == pytest.approx(before[1], abs=.05)
    total = ev.tracked_mass_kg + ev.untracked_mass_kg + ev.lost_mass_kg
    assert total == pytest.approx(ev.mass_a_kg + ev.mass_b_kg, abs=1e-6)
    assert ev.cm_momentum_error_kg_kms < 1e-8
    assert ev.cm_energy_after_j <= ev.cm_energy_before_j * (1 + 1e-10)
    assert 'am_laws_experimental' in ev.delta_v_diagnostics
    assert 'am_laws_experimental' not in base.delta_v_diagnostics


def test_missing_class_law_is_rejected(tmp_path):
    with pytest.raises(ValueError):
        run(tmp_path, classes={24946: 'panel', 22675: 'cylinder'}, am_laws=dict(panel={}))


def test_censoring_of_weak_decay():
    data = dict(am=np.array([.1, .2, .3, np.nan, np.nan]), am_raw=np.array([.1, .2, .3, .001, .5]),
                am_se=np.array([.01, .01, .01, .01, 1.]))
    value, floor, censored, excluded = am.observed_values(data)
    assert (censored, excluded, len(value)) == (1, 1, 4)
    assert value.min() == pytest.approx(floor)
