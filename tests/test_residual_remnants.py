import json
import numpy as np
import pytest

from kessler_sim import load_scenario
from kessler_sim.cascade import CubeConfig, sample_pairs
from kessler_sim.residual_remnants import expected_small_mass, plan_remnants
from test_sim_engine import make_sim, crossing_elements, T_HIT


def rocket_pair(enabled=True, **kw):
    sim = make_sim([
        (1, 'RB-A', 'rocket_body', 900., 1.5, crossing_elements(86., False)),
        (2, 'RB-B', 'rocket_body', 560., 1.2, crossing_elements(100., False)),
    ], am_model='parental', track_residual_remnants=enabled, **kw)
    sim.table.am_parent_type[:] = 'RB'
    return sim


def test_small_reserve_reproduces_analytic_audit():
    value = expected_small_mass(1460., 1460., .1, 1.5, 'RB')
    assert value == pytest.approx(238.58324540584587, rel=3e-5)
    assert expected_small_mass(1460., 900., .001, 1.5, 'SC') == 0.


def test_geometry_and_no_double_counting():
    proxies, audit = plan_remnants([900., 560.], [1.5, 1.2], [.01, .02],
                                   ['RB', 'RB'], [500., 250.], .1, 2)
    assert len(proxies) == 2
    for side, mass, lc, am in proxies:
        f = mass / [900., 560.][side]
        assert lc == pytest.approx(2 * [1.5, 1.2][side] * f**(1/3))
        assert am * mass == pytest.approx([9., 11.2][side] * f**(2/3))
        assert mass + audit[side]['small_reserve_kg'] == pytest.approx([500., 250.][side])


def test_reserve_shortfall_and_cap_are_explicit():
    rows, audit = plan_remnants([900., 560.], [1.5, 1.2], [.01, .02],
                                ['SC', 'RB'], [1., 300.], .1, 0)
    assert rows == []
    assert audit[0]['small_mass_shortfall_kg'] > 0
    assert audit[1]['status'] == 'fragment_cap_reached'
    assert audit[1]['unresolved_excess_kg'] > 0


def test_promoted_remnants_are_real_orbiting_objects_and_conserve_cm():
    baseline, new = rocket_pair(False), rocket_pair()
    before = baseline.trigger_breakup(1, 2, T_HIT)
    after = new.trigger_breakup(1, 2, T_HIT)
    diag = after.delta_v_diagnostics['residual_remnants']
    ids = diag['retained_ids']
    assert len(ids) == diag['created_count'] == 2
    rows = [new.table.row(i) for i in ids]
    assert set(ids) <= set(new.state(T_HIT).ids.tolist())
    assert set(ids) <= set(new.state(T_HIT + 60.).ids.tolist())
    assert all(new.table.category[rows] == 'fragment')
    assert not any(new.table.maneuverable[rows])
    assert all(new.table.radius_m[rows] >= after.l_min_m / 2.)
    assert all(new.table.mass_kg[rows] > 100.)
    assert np.all(new.table.am_m2_per_kg[rows] > 0)
    assert before.untracked_mass_kg - after.untracked_mass_kg == pytest.approx(diag['created_mass_kg'])
    assert after.tracked_mass_kg - before.tracked_mass_kg == pytest.approx(diag['retained_mass_kg'])
    assert after.tracked_mass_kg + after.lost_mass_kg + after.untracked_mass_kg == pytest.approx(1460.)
    assert after.cm_energy_after_j == pytest.approx(before.cm_energy_after_j, rel=1e-12)
    assert after.cm_energy_after_j <= after.cm_energy_before_j * (1+1e-12)
    assert after.cm_momentum_error_kg_kms < 1e-8
    assert not after.delta_v_diagnostics['hypervelocity_cap_violation']
    assert after.delta_v_diagnostics['assigned_fragments'] == after.delta_v_diagnostics['assigned_sbm_fragments'] + 2
    # The CUBE detector actually accepts the proxy IDs as candidate pairs.
    r, v = new.table.states(T_HIT, rows)
    sample = sample_pairs(ids, r, v, new.table.radius_m[rows], new.table.parent_event[rows],
                          CubeConfig(exclude_siblings=False), np.random.default_rng(42))
    assert sample.candidate_count == 1 and sample.expected_collisions > 0
    # They are not just diagnostic entries: they can be destroyed in a later event.
    second = new.trigger_breakup(*ids, T_HIT + 60.)
    assert second.event_id == 1
    assert not set(ids) & set(new.state(T_HIT + 60.).ids.tolist())


def test_proxy_reentry_is_not_silently_removed():
    sim = make_sim(am_model='parental', track_residual_remnants=True)
    sim.table.am_parent_type[:] = 'RB'
    e = sim.trigger_breakup(1, 2, T_HIT)
    d = e.delta_v_diagnostics['residual_remnants']
    assert d['created_count'] > 0
    assert d['created_count'] == len(d['retained_ids']) + d['reentered_count'] + d['escaped_count']
    assert d['created_mass_kg'] == pytest.approx(d['retained_mass_kg'] + d['lost_mass_kg'])
    assert e.tracked_mass_kg + e.lost_mass_kg + e.untracked_mass_kg == pytest.approx(1460.)
    assert not e.delta_v_diagnostics['hypervelocity_cap_violation']


@pytest.mark.parametrize('cap', [1, 2, 50, 200, 5000])
def test_total_fragment_limit_includes_proxies(cap):
    e = rocket_pair(max_fragments=cap).trigger_breakup(1, 2, T_HIT)
    assert e.n_fragments + e.reentered_count + e.escaped_count <= cap
    assert e.tracked_mass_kg + e.lost_mass_kg + e.untracked_mass_kg == pytest.approx(1460.)


def test_noncatastrophic_unchanged():
    from kessler_sim import BreakupParams
    a, b = rocket_pair(False), rocket_pair(True)
    p = BreakupParams(mass_b_kg=.1, impact_speed_kms=1.)
    old, new = a.trigger_breakup(1, 2, T_HIT, p), b.trigger_breakup(1, 2, T_HIT, p)
    assert not new.catastrophic and new.survivor_id is not None
    assert np.array_equal(old.fragment_mass_kg, new.fragment_mass_kg)
    assert new.delta_v_diagnostics['residual_remnants']['created_count'] == 0


def test_scenario_switch(tmp_path):
    p = tmp_path / 'scenario.json'
    data = {'epoch_utc': '2009-02-10T16:46:00Z', 'objects': [], 'track_residual_remnants': True}
    p.write_text(json.dumps(data))
    assert load_scenario(p).config.track_residual_remnants is True
    data['track_residual_remnants'] = 'false'
    p.write_text(json.dumps(data))
    with pytest.raises(ValueError, match='boolean'):
        load_scenario(p)
