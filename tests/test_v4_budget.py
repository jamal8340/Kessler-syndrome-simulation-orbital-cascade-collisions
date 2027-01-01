"""Event and population budgets of V4 (specification 5.5)."""
import copy
import json
import sys
from pathlib import Path

import numpy as np
import pytest

from v4_data import dense, native, synthetic  # noqa: F401  (dense is a fixture)
from kessler_sim import Simulation, orbits
from kessler_sim.breakup import BreakupConfig
from kessler_sim.measurements import event_budget
from kessler_sim.study_v4 import cases_v4, load_record, run_campaign, simulate_v4
from audit_study import MASS_TOL, audit_v4
from compare_mass_closure import CASES as MASS_CASES



def breakup(mass_a, mass_b, radius_a, radius_b, speed, *, fraction=.5, l_min=.1, altitude=800.):
    sim = Simulation(config=BreakupConfig(am_model='parental_v2', velocity_cap='per_fragment',
                                          track_residual_remnants=True, max_proxy_fraction=fraction,
                                          max_fragments=60000, l_min_m=l_min))
    r = orbits.R_MEAN + altitude
    vc = np.sqrt(orbits.MU / r)
    angle = 2 * np.arcsin(speed / (2 * vc))
    el = orbits.Elements(np.full(2, r), np.zeros(2), np.array([np.pi / 2 - angle / 2, np.pi / 2 + angle / 2]),
                         np.zeros(2), np.zeros(2), np.zeros(2))
    sim.table.add([1, 2], ['A', 'B'], 'debris', [mass_a, mass_b], [radius_a, radius_b], el, t_ref=0.,
                  am_parent_type=['RB', 'SC'], maneuverable=False)
    return sim, sim.trigger_breakup(1, 2, 0.)


def balanced(b):
    total = b['mass_a_kg'] + b['mass_b_kg']
    parts = sum(b[k] for k in ('tracked_mass_kg', 'lost_mass_kg', 'untracked_mass_kg', 'survivor_mass_kg'))
    assert parts == pytest.approx(total, rel=MASS_TOL)
    assert b['lost_mass_kg'] == pytest.approx(b['reentered_mass_kg'] + b['escaped_mass_kg'], abs=1e-8 * total)
    assert b['cm_momentum_error_kg_kms'] <= 1e-6
    assert b['cm_energy_after_j'] <= b['cm_energy_before_j'] * (1 + 1e-8) + 1e-10
    assert b['sbm_retained'] + b['proxy_retained'] == b['n_fragments'] and not b['velocity_cap_violation']


@pytest.mark.parametrize('case', MASS_CASES, ids=[c[0] for c in MASS_CASES])
def test_reference_collisions_balance(case):
    _, ma, mb, ra, rb, v = case
    _, ev = breakup(ma, mb, ra, rb, v)
    b = event_budget(ev)
    balanced(b)
    assert b['survivor'] == int(not b['catastrophic'])
    assert (b['survivor_mass_kg'] > 0) == bool(b['survivor'])


def test_threshold_survivor_and_no_products():
    for speed, catastrophic in ((8.944, False), (8.945, True)):   # 40 J/g at 1000 and 1 kg
        b = event_budget(breakup(1000., 1., 1.5, .1, speed)[1])
        assert b['catastrophic'] == catastrophic
        balanced(b)
    empty = event_budget(breakup(1000., .001, 1.5, .01, .01)[1])
    assert empty['n_fragments'] == 0 and empty['survivor'] == 1
    balanced(empty)


def test_proxy_limit_changes_only_the_split_of_masses():
    with_proxy = breakup(9000., 1000., 2.5, 1.5, 10., fraction=.5)
    without = breakup(9000., 1000., 2.5, 1.5, 10., fraction=0.)
    a, b = (event_budget(ev) for _, ev in (with_proxy, without))
    for x in (a, b):
        balanced(x)
    assert a['sampled_fragments'] == b['sampled_fragments'] and a['sbm_retained'] == b['sbm_retained']
    assert b['proxy_retained'] == 0 < a['proxy_retained']
    assert b['untracked_mass_kg'] > a['untracked_mass_kg']
    sbm = lambda sim: np.sort(sim.table.mass_kg[sim.table.source_kind == 'sbm_fragment'])
    np.testing.assert_array_equal(sbm(with_proxy[0]), sbm(without[0]))


def test_proxies_removed_by_the_orbit_filter_count_as_losses():
    b = event_budget(breakup(9000., 1000., 2.5, 1.5, 10., altitude=155.)[1])
    balanced(b)
    assert b['lost_mass_kg'] > 0 and b['proxy_lost_mass_kg'] >= 0


@pytest.fixture()
def report(dense):
    _, out = simulate_v4(cases_v4(6)['L'], 1, 2)
    out = json.loads(json.dumps(out, allow_nan=False))
    assert out['events']
    return out


def test_full_run_balances(report):
    result = audit_v4(report)
    assert result['status'] == 'pass', result['blocked']
    assert result['max_population_error'] == 0 and result['max_relative_live_mass_residual'] <= MASS_TOL


@pytest.mark.parametrize('damage,reason', [
    (lambda r: r['v4']['events'][0].update(tracked_mass_kg=r['v4']['events'][0]['tracked_mass_kg'] + 1.),
     'mass balance'),
    (lambda r: r['history'][-1].update(alive=r['history'][-1]['alive'] + 1), 'population balance'),
    (lambda r: r['v4']['adr'].update(log=[dict(targets=[dict(id=1), dict(id=1)])]), 'removal log'),
    (lambda r: r['v4']['pairs']['years'][0]['stats'][0][0].__setitem__(0, 10**9),
     'pair classes: candidate_pairs'),
    (lambda r: r['v4']['events'].pop(), 'missing or duplicated event budget'),
    (lambda r: r['v4']['events'][0].update(l_min_m=1.), 'tracking threshold raised'),
    # Duplicated identifier: by replacing another record and by adding one more.
    (lambda r: r['v4']['events'][-1].update(event_id=0), 'missing or duplicated event budget'),
    (lambda r: r['v4']['events'].append(dict(r['v4']['events'][0])), 'missing or duplicated event budget'),
    (lambda r: r['v4']['events'][0].pop('event_id'), 'incomplete or malformed report'),
    (lambda r: r['v4']['collisions'].pop(), 'event identifiers'),
    (lambda r: r['v4']['events'][0].update(mass_a_kg=float('nan')), 'non-finite value'),
    (lambda r: r['v4']['events'][0].update(cm_energy_after_j=float('inf')), 'non-finite value'),
    (lambda r: r['history'][-1].update(alive_mass_kg=float('nan')), 'non-finite value'),
    (lambda r: r['v4']['events'][0].update(mass_b_kg=-1.), 'invalid physical value'),
    (lambda r: r['v4']['events'][0].update(cm_energy_before_j=-1.), 'invalid physical value'),
    (lambda r: r['v4']['events'][0].update(mass_a_kg=None), 'incomplete or malformed report'),
    (lambda r: r['v4'].pop('mass_ledger'), 'incomplete or malformed report'),
    (lambda r: r.update(completed=False), 'incomplete run'),
    (lambda r: [r['history'].pop(), r['v4']['mass_ledger'].pop(), r['v4']['missions']['years'].pop()],
     'missing snapshot records'),
])
def test_injected_damage_is_found(report, damage, reason):
    broken = copy.deepcopy(report)
    damage(broken)
    result = audit_v4(broken)
    assert result['status'] == 'blocked' and reason in result['blocked']
    json.dumps(result, allow_nan=False)


def test_records_resume_and_are_audited_for_every_arm(dense, tmp_path):
    import validate_v4
    arms = list(cases_v4(6))
    paths = run_campaign(arms, [1], 1, 6, False, tmp_path / 'c', synthetic=True)
    stamps = [p.stat().st_mtime_ns for p in paths]
    assert [p.stat().st_mtime_ns for p in run_campaign(arms, [1], 1, 6, False, tmp_path / 'c',
                                                       synthetic=True)] == stamps
    rows = validate_v4.budget(tmp_path / 'c')
    assert sorted(r['arm'] for r in rows) == sorted(arms)
    assert all(r['status'] == 'pass' for r in rows), [r for r in rows if r['status'] != 'pass']
    validate_v4.main(['budget', '--out', str(tmp_path / 'c')])
    assert (tmp_path / 'c/budget.json').is_file()


def test_frozen_phase_control_uses_the_v4_state(dense):
    import validate_v4
    result = validate_v4.phases(samples=4, days=2.)
    assert {x['mode'] for x in result['variants']} == {'time', 'random_phase'}


def science(path):
    record = load_record(path)
    record['report'].pop('elapsed_s')
    return record['meta'], record['report']


def test_p2_records_are_deterministic_across_workers_and_resume(dense, tmp_path):
    arms = ['B', 'R', 'F']
    one = run_campaign(arms, [1], 2, 6, False, tmp_path / 'one', synthetic=True)
    setup = (synthetic.worker_setup, dense, tmp_path / 'atmosphere')
    two = run_campaign(arms, [1], 2, 6, False, tmp_path / 'two', synthetic=True, workers=3, pool_setup=setup)
    assert [science(p) for p in one] == [science(p) for p in two]
    run_campaign(arms[:1], [1], 2, 6, False, tmp_path / 'cut', synthetic=True)
    resumed = run_campaign(arms, [1], 2, 6, False, tmp_path / 'cut', synthetic=True)
    assert [science(p) for p in resumed] == [science(p) for p in one]
    manifest = json.loads(next((tmp_path / 'one').glob('manifest_*.json')).read_text(encoding='utf-8'))
    files = manifest['model_and_data']['files']
    assert {'src/kessler_sim/measurements.py', 'src/kessler_sim/missions.py'} <= set(files)
    assert {'tools/audit_study.py', 'tools/audit_cube_geometry.py'} <= set(manifest['analysis']['files'])


@pytest.mark.parametrize('arm', ['B', 'R'])
def test_p2_observations_agree_between_backends(dense, arm):
    if not native():
        pytest.skip('native library not built')
    python, cpp = (simulate_v4(cases_v4(6)[arm], 1, 2, fast)[1]['v4'] for fast in (False, True))
    for key in ('pair_class', 'object_types', 'event_id', 'sbm_products_by_parent_class'):
        assert [c[key] for c in python['collisions']] == [c[key] for c in cpp['collisions']], key
    assert [s['alive'] for s in python['steps']] == [s['alive'] for s in cpp['steps']]
    assert [[x['id'] for x in e['targets']] for e in python['adr']['log']] == [
        [x['id'] for x in e['targets']] for e in cpp['adr']['log']]
    assert python['sources'] == cpp['sources']
    for a, b in zip(python['missions']['years'], cpp['missions']['years']):
        assert [a[k] for k in ('due', 'pmd', 'passive_at_eol', 'lost_before_eol')] == [
            b[k] for k in ('due', 'pmd', 'passive_at_eol', 'lost_before_eol')]
