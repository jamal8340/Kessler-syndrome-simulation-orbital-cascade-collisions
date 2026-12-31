"""V3: the breakup speed limit acts on single fragments, not on the whole cloud."""
import argparse
import json

import numpy as np
import pytest

from collision_physics import fragmentation as fr
from kessler_sim import load_scenario
from kessler_sim.breakup import BreakupConfig, BreakupParams
from kessler_sim.scenario import resolve
from kessler_sim.study import study_options, study_paths


def check_limit(kicks, masses, centre, cap, original):
    assert np.linalg.norm(centre + kicks, axis=1).max() <= cap * (1 + 1e-12)
    momentum = np.linalg.norm(masses @ kicks)
    assert momentum <= 1e-11 * masses.sum() * cap
    assert masses @ np.sum(kicks**2, axis=1) <= (masses @ np.sum(original**2, axis=1)) * (1 + 1e-12)


def centred(kicks, masses):
    return kicks - masses @ kicks / masses.sum()


def test_nothing_above_limit_leaves_kicks_untouched():
    rng = np.random.default_rng(0)
    masses = rng.uniform(.1, 5, 50)
    kicks = centred(rng.normal(0, .1, (50, 3)), masses)
    limited, count = fr.limit_kicks(kicks, masses, [1., 0., 0.], 10.)
    assert count == 0
    np.testing.assert_array_equal(limited, kicks)


def test_one_outlier_does_not_slow_the_others():
    rng = np.random.default_rng(1)
    masses = rng.uniform(.5, 2, 300)
    masses[7] = .01
    kicks = rng.normal(0, .1, (300, 3))
    kicks[7] = (37., 0., 0.)
    kicks = centred(kicks, masses)
    centre = np.array([4.7, 0., 0.])
    limited, count = fr.limit_kicks(kicks, masses, centre, 10.5)
    check_limit(limited, masses, centre, 10.5, kicks)
    assert count == 1
    others = np.delete(np.arange(300), 7)
    # only the momentum taken from the outlier is shared out, far below a typical kick
    assert np.abs(limited[others] - kicks[others]).max() < .002


@pytest.mark.parametrize('seed', range(20))
def test_unequal_masses_and_many_outliers(seed):
    rng = np.random.default_rng(seed)
    n = int(rng.integers(2, 60))
    masses = 10.**rng.uniform(-3, 3, n)
    centre = rng.normal(size=3)
    centre *= rng.uniform(0, .95) * 8 / np.linalg.norm(centre)
    kicks = centred(rng.standard_cauchy((n, 3)) * 3, masses)
    limited, _ = fr.limit_kicks(kicks, masses, centre, 8.)
    check_limit(limited, masses, centre, 8., kicks)


def test_dominant_mass_above_the_limit_converges():
    masses = np.array([1000., 1., 1.])
    kicks = centred(np.array([[30., 0, 0], [-20., 5, 0], [0, -25., 3]]), masses)
    limited, _ = fr.limit_kicks(kicks, masses, [0, 0, 0], .5)
    check_limit(limited, masses, np.zeros(3), .5, kicks)


def test_infeasible_centre_is_rejected():
    with pytest.raises(ValueError):
        fr.limit_kicks([[1., 0, 0], [-1., 0, 0]], [1., 1.], [20., 0, 0], 10.)


def fengyun(tmp_path, cap, types=('SC', 'RB'), seed=1):
    spec = json.loads(resolve('fengyun_1c_2007').read_text())
    spec.update(seed=seed, am_model='parental_v2', max_proxy_fraction=.5,
                track_residual_remnants=True, velocity_cap=cap)
    for obj, kind in zip(spec['objects'], types):
        obj['am_parent_type'] = kind
    path = tmp_path / 's.json'
    path.write_text(json.dumps(spec))
    return load_scenario(path)


def kick_speeds(event):
    return event.delta_v_diagnostics['kick_speed_mps']


def test_regression_one_extreme_kick(tmp_path, monkeypatch):
    sample = fr.sample_delta_v_kms

    def quiet(chi, rng):
        kicks = sample(chi, rng)
        return kicks * np.minimum(1., .5 / np.linalg.norm(kicks, axis=1))[:, None]

    # perpendicular to the relative velocity: outside the envelope for either parent
    monkeypatch.setattr(fr, 'sample_delta_v_kms', quiet)
    centres = fengyun(tmp_path, 'per_fragment').events[0].untracked_parent_velocity_kms
    across = np.cross(centres[0] - centres[1], [0., 0., 1.])
    across /= np.linalg.norm(across)

    def with_outlier(chi, rng):
        kicks = quiet(chi, rng)
        kicks[0] = 37. * across            # lightest fragment
        return kicks

    medians, scales = {}, {}
    for cap in ('common', 'per_fragment'):
        for name, fn in (('quiet', quiet), ('outlier', with_outlier)):
            monkeypatch.setattr(fr, 'sample_delta_v_kms', fn)
            ev = fengyun(tmp_path, cap).events[0]
            medians[cap, name] = kick_speeds(ev)['p50_mps']
            scales[cap, name] = ev.delta_v_diagnostics['cloud_cm_frame_cap_scale']
    assert scales['common', 'outlier'] < .9              # V2 behaviour, kept
    assert medians['common', 'outlier'] < .9 * medians['common', 'quiet']
    assert scales['per_fragment', 'outlier'] == 1.
    assert medians['per_fragment', 'outlier'] == pytest.approx(medians['per_fragment', 'quiet'], rel=.01)


def assert_balances(sim, ev):
    d = ev.delta_v_diagnostics
    total = ev.mass_a_kg + ev.mass_b_kg
    survivor = 0. if ev.survivor_id is None else sim.table.mass_kg[sim.table.row(ev.survivor_id)]
    assert (ev.tracked_mass_kg + ev.untracked_mass_kg + ev.lost_mass_kg + survivor
            == pytest.approx(total, abs=1e-8))
    assert ev.cm_momentum_error_kg_kms < 1e-8
    assert ev.cm_energy_after_j <= ev.cm_energy_before_j * (1 + 1e-10)
    assert not d['hypervelocity_cap_violation']


@pytest.mark.parametrize('types', [('SC', 'RB'), ('SC', 'SC'), ('unknown', 'unknown'), ('RB', 'unknown')])
def test_parent_types_keep_balances(tmp_path, types):
    for seed in (1, 2):
        sim = fengyun(tmp_path, 'per_fragment', types, seed)
        assert_balances(sim, sim.events[0])


@pytest.mark.parametrize('speed', [10., 4.5, .5])
def test_secondary_collision(tmp_path, speed):
    sim = fengyun(tmp_path, 'per_fragment')
    first = sim.events[0]
    heavy = first.fragment_ids[np.argsort(first.fragment_mass_kg)[::-1]]
    for a, b in ((heavy[0], heavy[1]), (heavy[2], heavy[-1])):   # similar and very unequal
        ev = sim.trigger_breakup(int(a), int(b), first.t + 1.,
                                 params=BreakupParams(impact_speed_kms=speed))
        assert ev.delta_v_diagnostics['velocity_cap_policy'] == 'per_fragment'
        assert_balances(sim, ev)


def test_default_is_the_old_limit(tmp_path):
    assert BreakupConfig().velocity_cap == 'common'
    assert 'velocity_cap_policy' not in fengyun(tmp_path, 'common').events[0].delta_v_diagnostics
    with pytest.raises(ValueError):
        BreakupConfig(velocity_cap='other')


def test_study_v3_is_explicit_and_separate():
    parser = argparse.ArgumentParser()
    study_options(parser)
    scenario, out = study_paths(parser.parse_args(['--v3']))
    assert scenario == 'catalogue_full_v3' and out.name == 'nine_v3'
    with pytest.raises(ValueError):
        study_paths(parser.parse_args(['--v3', '--out', 'results/nine_v2']))
    v2, v3 = (json.loads(resolve(n).read_text()) for n in ('catalogue_full_v2', scenario))
    assert v3.pop('velocity_cap') == 'per_fragment'
    assert v3.pop('drag') == dict(corotation=True, ap='series')
    assert v3.pop('refit_catalogue_am') is True
    assert {k: v for k, v in v2.items() if k not in ('name', 'description')} == \
           {k: v for k, v in v3.items() if k not in ('name', 'description')}
