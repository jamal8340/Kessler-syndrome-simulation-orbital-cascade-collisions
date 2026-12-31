"""V4 factory, equivalence with V3, resume and identity (specification 4.1). Synthetic data."""
import json
from pathlib import Path
import shutil
import sys

import numpy as np
import pytest

from kessler_sim import cascade, drag, fast_drag, full_catalogue, study, study_v4
from kessler_sim.study import CASES, V3, simulate
from kessler_sim.study_v4 import cases_v4, load_record, prepare_v4, run_campaign, simulate_v4

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'tools'))
import v3_synthetic as synthetic  # noqa: E402


@pytest.fixture()
def data(tmp_path, monkeypatch):
    path = synthetic.catalogue(tmp_path / 'catalogue_full.json', n=500)
    synthetic.use(monkeypatch.setattr, path)
    synthetic.atmosphere(tmp_path / 'atmosphere', monkeypatch.setattr)
    yield path
    monkeypatch.undo()
    for table in (drag.solar_cycle_table, drag.forecast_ap_table, drag.ap_density_table):
        table.cache_clear()
    fast_drag.parameters.cache_clear()


def native():
    try:
        fast_drag._load()
    except (RuntimeError, OSError):
        return False
    return True


# Fields about the execution, not the science; the V4 clock computes its nodes directly,
# so times agree with the accumulated V3 clock only to rounding.
IGNORED = {'elapsed_s', 'v4', 'ticks_per_year', 'step_s'}


def assert_same(a, b, path=''):
    if isinstance(a, dict):
        assert set(a) - IGNORED == set(b) - IGNORED, path
        for key in set(a) - IGNORED:
            assert_same(a[key], b[key], f'{path}.{key}')
    elif isinstance(a, (list, tuple)):
        assert len(a) == len(b), path
        for k, pair in enumerate(zip(a, b)):
            assert_same(*pair, f'{path}[{k}]')
    elif isinstance(a, float) and isinstance(b, float):
        assert a == pytest.approx(b, rel=1e-9, abs=1e-5), path
    else:
        assert a == b, path


@pytest.mark.parametrize('fast', [False, True])
@pytest.mark.parametrize('arm,legacy', [('B', 'closed'), ('I5', 'impact_500')])
def test_v4_base_repeats_v3_over_one_and_ten_years(data, arm, legacy, fast):
    if fast and not native():
        pytest.skip('native library not built')
    collisions = 0
    for seed, years in ((1, 1), (2, 1), (1, 10), (2, 10)):
        _, v3 = simulate(CASES[legacy], seed, years, fast, V3)
        _, v4 = simulate_v4(cases_v4(6)[arm], seed, years, fast)
        assert_same(v3, v4)
        assert v4['ticks'] == 6 * years and len(v4['history']) == years + 1
        collisions += len(v4['events']) + len(v4['initial_event_details'])
    if arm == 'I5':
        assert collisions > 0


def test_arms_change_one_thing_and_pass_the_profile_check(data):
    arms = cases_v4(6)
    expected = dict(B={}, I5={'case.impact': True, 'case.impact_km': 500.},
                    I10={'case.impact': True, 'case.impact_km': 1000.}, A={'case.avoid_one': .5},
                    S_low={'case.solar': 'low'}, S_high={'case.solar': 'high'},
                    L={'case.missions.launches': 1500}, R={'adr_per_year': 5},
                    D={'case.missions.disposal': .5}, F={'max_proxy_fraction': 0.})
    assert {k: study_v4.changes_from_base(v, arms['B']) for k, v in arms.items()} == expected
    base, _, _ = prepare_v4(arms['B'], 1)
    for key, arm in arms.items():
        sim, cfg, _ = prepare_v4(arm, 1)
        assert sim.drag_config.solar_cycle == arm.case.solar
        assert sim.config.max_proxy_fraction == arm.max_proxy_fraction
        if key.startswith('S_'):       # only the future forcing changes, not the A/M refit
            np.testing.assert_array_equal(sim.table.am_m2_per_kg, base.table.am_m2_per_kg)
    # the proxy limit is set before the forced collision, not after it
    with_proxy, without = (prepare_v4(study_v4.replace(arms['I5'], max_proxy_fraction=f), 1)[0]
                           for f in (.5, 0.))
    assert without.table.mass_kg.sum() < with_proxy.table.mass_kg.sum()
    fine, _, _ = prepare_v4(arms['B'], 1, drag_profile='45d')
    assert (fine.drag_config.max_step_s, fine.drag_config.max_axis_change_km) == (45 * 86400., 2.5)


def test_invalid_profiles_are_rejected(data):
    base = cases_v4(6)['B']
    for bad in (study_v4.replace(base, case=study_v4.replace(base.case, kernel='shpere')),
                study_v4.replace(base, case=study_v4.replace(base.case, ticks=0))):
        with pytest.raises(ValueError):
            prepare_v4(bad, 1)
    with pytest.raises(ValueError):
        cases_v4(0)
    with pytest.raises(NotImplementedError):
        simulate_v4(cases_v4(6)['R'], 1, 1)
    with pytest.raises(ValueError, match='closed'):
        study_v4.check_out('results/nine_v3/v4')


def science(path):
    record = load_record(path)
    record['report'].pop('elapsed_s')
    return record['meta'], record['report']


def test_resume_workers_and_identity(data, tmp_path):
    arms, seeds = ['B', 'D'], [1, 2]
    one = run_campaign(arms, seeds, 1, 6, False, tmp_path / 'one', synthetic=True)
    setup = (synthetic.worker_setup, data, tmp_path / 'atmosphere')
    two = run_campaign(arms, seeds, 1, 6, False, tmp_path / 'two', synthetic=True, workers=2,
                       pool_setup=setup)
    assert [science(p) for p in one] == [science(p) for p in two]
    # interrupted: half of the jobs and a leftover temporary file, then the whole list
    first = run_campaign(arms, seeds[:1], 1, 6, False, tmp_path / 'cut', synthetic=True)
    first[0].with_name('2.json.tmp').write_bytes(b'interrupted')
    stamps = [p.stat().st_mtime_ns for p in first]
    resumed = run_campaign(arms, seeds, 1, 6, False, tmp_path / 'cut', synthetic=True)
    assert [p.stat().st_mtime_ns for p in resumed[:2]] == stamps
    assert [science(p) for p in resumed] == [science(p) for p in one]
    record = load_record(one[0])
    assert record['meta']['synthetic'] and record['runtime']['wall_s'] > 0
    manifest = json.loads(next((tmp_path / 'one').glob('manifest_*.json')).read_text(encoding='utf-8'))
    assert manifest['synthetic'] and 'input:catalogue' in manifest['model_and_data']['files']
    assert manifest['environment']['backend'] == 'python' and manifest['plan']['registry']['F']

    data.write_bytes(data.read_bytes() + b' ')          # one byte of an input
    with pytest.raises(ValueError, match='changed since'):
        run_campaign(arms, seeds, 1, 6, False, tmp_path / 'one', synthetic=True)


def test_one_byte_of_the_library_or_a_damaged_record_blocks_resume(data, tmp_path, monkeypatch):
    path = run_campaign(['B'], [1], 1, 6, False, tmp_path / 'c', synthetic=True)[0]
    record = load_record(path)
    record['report']['final_alive'] += 1
    import gzip
    with gzip.open(path, 'wt', encoding='utf-8') as stream:
        json.dump(record, stream)
    with pytest.raises(ValueError, match='checksum'):
        run_campaign(['B'], [1], 1, 6, False, tmp_path / 'c', synthetic=True)
    if not native():
        pytest.skip('native library not built')
    library = tmp_path / fast_drag.LIBRARY.name
    shutil.copy(fast_drag.LIBRARY, library)
    monkeypatch.setattr(fast_drag, 'LIBRARY', library)
    run_campaign(['B'], [1], 1, 6, True, tmp_path / 'f', synthetic=True)
    library.write_bytes(library.read_bytes() + b'\0')
    with pytest.raises(ValueError, match='changed since'):
        run_campaign(['B'], [1], 1, 6, True, tmp_path / 'f', synthetic=True)


def test_command_line_scenario_uses_the_refit_atmosphere(data):
    args = cascade.build_parser().parse_args(['--scenario', V3, '--solar-cycle', 'nominal'])
    sim = cascade.build_simulation(args)[0]
    assert sim.drag_config.corotation and sim.drag_config.ap == 'series'
    with pytest.raises(ValueError):       # without the solar cycle it cannot silently differ
        cascade.build_simulation(cascade.build_parser().parse_args(['--scenario', V3]))


def test_input_checks_and_pairing_diagnostics(data):
    summary = study_v4.catalogue_summary(expected_objects=500)
    assert summary['objects'] == summary['unique_ids'] == 500 and summary['decay_fitted'] > 0
    with pytest.raises(ValueError, match='campaign label'):
        study_v4.catalogue_summary(expected_objects=32598)
    tables = study_v4.check_tables()
    assert tables['ap_levels'] == [5., 15., 50.] and tables['repeat_period_years'] > 0
    same = study_v4.pairing_diagnostics([1, 2, 3], [1, 2, 3])
    assert same['correlation'] == pytest.approx(1.) and same['variance_ratio'] == 0.
    assert study_v4.pairing_diagnostics([1, 2, 3], [3, 2, 1])['variance_ratio'] == pytest.approx(2.)
    assert study_v4.pairing_diagnostics([1, 1], [1, 1]) == dict(n=2, correlation=None, variance_ratio=None)


def test_preflight_and_cadence_check_use_the_v4_factory(data, tmp_path):
    import check_cadence
    import validate_v4
    result = validate_v4.preflight(tmp_path / 'p', False, expected_objects=500)
    stored = json.loads((tmp_path / 'p/preflight.json').read_text(encoding='utf-8'))
    assert stored['manifest']['model_and_data']['id'] == result['manifest']['model_and_data']['id']
    assert stored['catalogue']['objects'] == 500 and 'norad_id' not in json.dumps(stored)
    if not native():
        pytest.skip('native library not built')
    row = check_cadence.trial((12, 1, 1, True))
    _, direct = simulate_v4(cases_v4(12)['B'], 1, 1, True)
    assert row['ticks'] == 12 and row['final_alive'] == direct['final_alive']
    assert row['expected_intensity'] == direct['expected_intensity']


def test_equivalence_command_reports_equal_and_finds_a_difference(data):
    import validate_v4
    rows = validate_v4.equivalence((1,), (1,), False)
    assert rows[0]['equal'] and rows[0]['differences'] == 0
    assert list(validate_v4.differences(dict(a=[1], t=1.), dict(a=[2], t=1.))) == ['.a[0]']
    assert list(validate_v4.differences(dict(n=1), dict(n=1.))) == ['.n']
