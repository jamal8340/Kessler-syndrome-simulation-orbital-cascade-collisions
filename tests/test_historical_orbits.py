"""Experimental historical scenarios built from published parent orbits."""
import json
from pathlib import Path
import sys

import numpy as np
import pytest
from sgp4.api import Satrec, WGS72, jday
from sgp4.exporter import export_tle

from kessler_sim import load_scenario, orbits
from kessler_sim.scenario import resolve

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'tools'))
import historical_orbits as ho  # noqa: E402


@pytest.mark.parametrize('northbound', [True, False])
@pytest.mark.parametrize('phase', [0., 90., 180., 270.])
def test_elements_keep_the_published_orbit_and_meeting_point(northbound, phase):
    lat, lon = np.radians(72.5), 1.2
    el = ho.elements(22675, lat, lon, northbound, phase)
    assert el['a_km'] * (1 - el['e']) - orbits.R_EQ == pytest.approx(781.)
    assert el['a_km'] * (1 + el['e']) - orbits.R_EQ == pytest.approx(806.)
    r, v = ho.state(el, 600.)
    assert np.arcsin(r[2] / np.linalg.norm(r)) == pytest.approx(lat, abs=1e-6)
    assert np.arctan2(r[1], r[0]) == pytest.approx(lon, abs=1e-6)
    assert (v[2] > 0) == northbound


def assert_objects_match(stored, built, path='objects'):
    """Structure, classes, IDs and times exactly; computed elements and vectors to 1e-10
    in their stored units (libm differs between platforms)."""
    assert type(stored) is type(built), path
    if isinstance(stored, dict):
        assert stored.keys() == built.keys(), path
        for key in stored:
            assert_objects_match(stored[key], built[key], f'{path}.{key}')
    elif isinstance(stored, list):
        assert len(stored) == len(built), path
        for k, pair in enumerate(zip(stored, built)):
            assert_objects_match(*pair, f'{path}[{k}]')
    elif isinstance(stored, float) and not path.endswith('_s'):
        assert stored == pytest.approx(built, rel=0, abs=1e-10), path
    else:
        assert stored == built, path


@pytest.mark.parametrize('name', list(ho.EVENTS))
def test_committed_files_match_the_builder_and_run(name):
    spec = ho.specification(name)
    stored = json.loads(resolve(spec['name']).read_text(encoding='utf-8'))
    assert_objects_match(stored['objects'], json.loads(json.dumps(spec['objects'])))
    assert stored['velocity_cap'] == 'per_fragment' and 'EXPERIMENTAL' in stored['description']
    ev = load_scenario(spec['name']).events[0]
    assert ev.catastrophic and ev.n_fragments > 300
    assert ev.cm_momentum_error_kg_kms < 1e-8
    assert ev.cm_energy_after_j <= ev.cm_energy_before_j * (1 + 1e-10)


def test_idealised_scenarios_are_untouched():
    for name in ho.SCENARIOS:
        spec = json.loads(resolve(name).read_text(encoding='utf-8'))
        assert 'velocity_cap' not in spec
        assert all(o['elements']['e'] == 0 for o in spec['objects'] if 'elements' in o)


def tle(number, raan, when):
    jd, fr = jday(*when)
    sat = Satrec()
    sat.sgp4init(WGS72, 'i', number, jd + fr - 2433281.5, 0., 0., 0., .001, 0.,
                 np.radians(86.4), 0., 14.34 * 2 * np.pi / 1440, raan)
    return export_tle(sat)


def test_historical_tle_reader(tmp_path, capsys):
    early, late = (2009, 2, 9, 12, 0, 0.), (2009, 2, 11, 12, 0, 0.)
    path = tmp_path / 'x.tle'
    path.write_text('\n'.join([*tle(24946, 0., early), *tle(22675, 1.5, early),
                               *tle(24946, 0., late)]))
    states = ho.tle_states(path, ho.EVENTS['iridium_cosmos_2009'])
    assert set(states) == {24946, 22675}
    assert states[24946]['age_days'] > 0          # the later set is not used
    ho.check_tle(path, ho.EVENTS['iridium_cosmos_2009'], window_s=1.)
    assert 'closest approach' in capsys.readouterr().out
