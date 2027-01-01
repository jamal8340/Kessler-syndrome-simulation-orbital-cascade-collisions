"""All cases of the nine studies with V3 on a synthetic catalogue (no private data needed)."""
import json
from pathlib import Path
import sys

import numpy as np
import pytest

from kessler_sim import drag, full_catalogue, load_scenario, orbits, study
from kessler_sim.scenario import study_physics
from kessler_sim.study import CASES, V2, V3, SCENARIO, provenance, run_job, simulate
from kessler_sim.study_report import write_report

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'tools'))
from audit_study import audit  # noqa: E402
import compare_versions  # noqa: E402
import v3_synthetic as synthetic  # noqa: E402


@pytest.fixture()
def catalogue(tmp_path, monkeypatch):
    path = synthetic.catalogue(tmp_path / 'catalogue_full.json')
    synthetic.use(monkeypatch.setattr, path)
    return path


def test_scenario_settings(catalogue):
    breakup, options = study_physics(V3)
    assert breakup['velocity_cap'] == 'per_fragment' and options == dict(corotation=True, ap='series')
    assert study_physics(V2)[1] == study_physics(SCENARIO)[1] == {}
    assert not any(k in json.loads(Path(study.resolve(V3)).read_text()) for k in ('dv_law', 'am_laws'))
    assert drag.AP_DENSITY_FILE.name in provenance(V3)
    assert drag.AP_DENSITY_FILE.name not in provenance(V2)


def test_refit_keeps_the_observed_decay_and_the_file(catalogue):
    before = catalogue.read_bytes()
    old, new = load_scenario(V2), load_scenario(V3)
    assert catalogue.read_bytes() == before and old.load_report.am_refit is None
    rows = json.loads(before)['objects']
    fitted = np.array(['decay_fit' in r['param_source'] for r in rows])
    np.testing.assert_array_equal(new.table.am_m2_per_kg[~fitted], old.table.am_m2_per_kg[~fitted])
    el = old.table.elements
    base = drag.DragConfig(solar_cycle='nominal', epoch_jd=old.epoch_jd)
    v3 = drag.DragConfig(solar_cycle='nominal', epoch_jd=old.epoch_jd, **new.drag_options)
    a, b = [drag.decay_rates(el.a, el.e, sim.table.am_m2_per_kg, cfg, t=0., inc=el.i)[0]
            for sim, cfg in ((old, base), (new, v3))]
    np.testing.assert_allclose(b[fitted], a[fitted], rtol=1e-12)
    assert new.load_report.am_refit['refitted'] == fitted.sum()


def test_every_case_runs_saves_reports_and_balances(catalogue, tmp_path):
    directories = []
    for scenario in (SCENARIO, V3):
        out = tmp_path / scenario
        (out / 'runs').mkdir(parents=True)
        hashes = provenance(scenario)
        cases = CASES if scenario == V3 else ('closed', 'impact')
        paths = [run_job((name, 1, 1, False, out, hashes, scenario)) for name in cases]
        assert run_job((next(iter(cases)), 1, 1, False, out, hashes, scenario)) == paths[0]  # resume
        write_report(paths, out, scenario)
        checks = audit(paths, hashes)
        assert checks['runs'] == len(cases)
        assert (out / 'summary.csv').exists() and (out / 'manifest.json').exists()
        directories.append(out)
    rows = compare_versions.compare(directories, subset=True)
    assert {r['case'] for r in rows} == {'closed', 'impact'}


@pytest.mark.parametrize('name', ['closed', 'impact', 'high_sun'])
def test_native_and_python_agree(catalogue, name):
    from kessler_sim import fast_drag
    try:
        fast_drag._load()
    except RuntimeError:
        pytest.skip('native library not built')
    a, ra = simulate(CASES[name], 1, 1, False, V3)
    b, rb = simulate(CASES[name], 1, 1, True, V3)
    rows = a.table.alive_rows(ra['end_s'])
    np.testing.assert_array_equal(a.table.ids[rows], b.table.ids[b.table.alive_rows(rb['end_s'])])
    ea, eb = (s.table.elements_at(ra['end_s'], rows) for s in (a, b))
    np.testing.assert_allclose(ea.a, eb.a, rtol=0, atol=1e-6)
    np.testing.assert_allclose(ea.e, eb.e, rtol=0, atol=1e-9)
    assert ra['secondary_collisions'] == rb['secondary_collisions']
