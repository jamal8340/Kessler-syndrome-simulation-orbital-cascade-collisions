"""End-to-end integration of explicit homogeneous sensitivity modes."""
import json
from pathlib import Path
import pytest
from kessler_sim import load_scenario
from test_sim_engine import make_sim, T_HIT


@pytest.mark.parametrize('model', ['legacy', 'SC', 'RB'])
def test_engine_preserves_invariants(model):
    ev = make_sim(am_model=model).trigger_breakup(1, 2, T_HIT)
    assert ev.delta_v_diagnostics['am_model'] == model
    assert ev.catastrophic
    assert ev.cm_energy_after_j <= ev.cm_energy_before_j*(1+1e-12)
    assert ev.cm_momentum_error_kg_kms < 1e-8
    assert ev.tracked_mass_kg+ev.lost_mass_kg+ev.untracked_mass_kg == pytest.approx(ev.mass_a_kg+ev.mass_b_kg)
    assert not ev.delta_v_diagnostics['hypervelocity_cap_violation']


@pytest.mark.parametrize('model', ['SC', 'RB'])
def test_scenario_model_selection(tmp_path, model):
    from kessler_sim.scenario import SCENARIO_DIR
    spec = json.loads((SCENARIO_DIR/'iridium_cosmos_2009.json').read_text(encoding='utf-8'))
    spec['am_model'] = model
    path = tmp_path/'sensitivity.json'
    path.write_text(json.dumps(spec), encoding='utf-8')
    sim = load_scenario(path)
    assert sim.config.am_model == model
    assert sim.events[0].delta_v_diagnostics['am_model'] == model


def test_invalid_scenario_model(tmp_path):
    path = tmp_path/'invalid.json'
    path.write_text(json.dumps({'am_model': 'unknown'}), encoding='utf-8')
    with pytest.raises(ValueError, match='am_model'):
        load_scenario(path)
