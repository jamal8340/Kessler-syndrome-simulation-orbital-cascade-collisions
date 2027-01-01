"""Active debris removal of original rocket bodies (specification 5.3)."""
import json

import numpy as np
import pytest

from v4_data import dense, native, synthetic  # noqa: F401  (dense is a fixture)
from kessler_sim import Simulation, orbits
from kessler_sim.measurements import band
from kessler_sim.missions import apply_adr, select_adr_targets
from kessler_sim.study_v4 import cases_v4, replace, simulate_v4
from audit_study import audit_v4



def bodies(masses, *, altitude=None, order=None, cls='rocket_body', kind='catalogue', created=-np.inf):
    n = len(masses)
    order = np.arange(n) if order is None else np.asarray(order)
    a = orbits.R_MEAN + (np.full(n, 800.) if altitude is None else np.asarray(altitude, float))
    sim = Simulation()
    el = orbits.Elements(a[order], np.zeros(n), np.full(n, 1.), np.zeros(n), np.zeros(n), np.zeros(n))
    sim.table.add(order + 1, [f'R{k}' for k in order], 'rocket_body', np.asarray(masses, float)[order], 1.,
                  el, t_ref=0., t_created=created, source_class=cls, source_kind=kind,
                  mass_source='family', maneuverable=False)
    return sim


def chosen(sim, t=0., k=5):
    rows, pool, without = select_adr_targets(sim.table, t, k)
    return [int(i) for i in sim.table.ids[rows]], pool, without


def test_heaviest_first_with_stable_ties_and_row_order():
    masses = [100, 900, 900, 500, 900, 200, 50]
    expected = [2, 3, 5, 4, 6]
    assert chosen(bodies(masses)) == (expected, 7, 0)
    assert chosen(bodies(masses, order=[6, 4, 2, 0, 5, 3, 1])) == (expected, 7, 0)


def test_exclusions_and_small_pools():
    assert chosen(bodies([1, 2]))[:2] == ([2, 1], 2)
    assert chosen(bodies([1, 2], cls='unknown')) == ([], 0, 0)
    assert chosen(bodies([1, 2], cls='debris')) == ([], 0, 0)
    for kind in ('forcing', 'sbm_fragment', 'survivor', 'launch'):
        assert chosen(bodies([1, 2], kind=kind)) == ([], 0, 0)
    assert chosen(bodies([3, 2, 1], altitude=[100, 2001, 1999]))[0] == [3]
    late = bodies([1], created=10.)
    assert chosen(late, t=0.)[0] == [] and chosen(late, t=10.)[0] == [1]
    lost = bodies([1, 2])
    lost.table.destroy([1], 5.)
    assert chosen(lost, t=5.)[0] == [1]
    bad = bodies([1, 2])
    bad.table.mass_kg[0] = 0.
    assert chosen(bad) == ([2], 1, 1)
    excluded = bodies([1, 2])
    assert select_adr_targets(excluded.table, 0., 5, excluded_ids=[2])[1] == 1


def test_removal_is_logged_once_without_fragments_or_reentry():
    sim = bodies([5, 4, 3, 2, 1, 6, 7])
    before = sim.table.mass_kg[sim.table.alive_rows(0.)].sum()
    entry = apply_adr(sim, 0., 5, year=1)
    after = sim.table.mass_kg[sim.table.alive_rows(0.)].sum()
    assert before - after == pytest.approx(sum(x['mass_kg'] for x in entry['targets']), rel=1e-10)
    assert [x['rank'] for x in entry['targets']] == [1, 2, 3, 4, 5] and entry['missing_slots'] == 0
    second = apply_adr(sim, 1., 5, year=2)
    assert second['pool'] == 2 and second['missing_slots'] == 3
    assert not {x['id'] for x in entry['targets']} & {x['id'] for x in second['targets']}
    assert len(sim.table) == 7 and not sim.events and not sim.reentries


@pytest.mark.parametrize('fast', [False, True])
def test_zero_removals_is_the_base_and_the_first_year_matches(dense, fast):
    if fast and not native():
        pytest.skip('native library not built')
    arms = cases_v4(6)
    _, base = simulate_v4(arms['B'], 1, 3, fast)
    _, zero = simulate_v4(replace(arms['R'], adr_per_year=0), 1, 3, fast)
    _, removal = simulate_v4(arms['R'], 1, 3, fast)
    for key in ('events', 'history', 'object_years_by_year', 'expected_intensity'):
        assert json.dumps(base[key]) == json.dumps(zero[key]), key
    year_one = lambda r: json.dumps([s for s in r['v4']['steps'] if s['year'] == 1])
    assert year_one(base) == year_one(removal)
    assert base['history'][0] == removal['history'][0]
    log = removal['v4']['adr']['log']
    assert [e['year'] for e in log] == [1, 2, 3] and removal['v4']['adr']['removed'] == 15
    ids = [x['id'] for e in log for x in e['targets']]
    assert len(ids) == len(set(ids))
    assert removal['history'][1]['alive_mass_kg'] < base['history'][1]['alive_mass_kg']
    assert audit_v4(json.loads(json.dumps(removal)))['status'] == 'pass'


def test_removals_stop_after_the_last_programme_year(dense):
    _, report = simulate_v4(replace(cases_v4(6)['R'], adr_first_year=2, adr_last_year=2), 1, 3)
    assert [e['year'] for e in report['v4']['adr']['log']] == [2]


def test_horizon20_command_repeats_and_summarises(dense, tmp_path):
    import validate_v4
    setup = (synthetic.worker_setup, dense, tmp_path / 'atmosphere')
    out = validate_v4.horizon20(tmp_path / 'h', False, years=2, synthetic=True, pool_setup=setup)
    assert out['r_first_year_equals_base']
    assert out['manifests']['count'] == 2 and out['manifests']['complete'] and out['manifests']['one_model']
    assert all(r['deterministic'] and r['audit']['status'] == 'pass' for r in out['runs'])
    rows = {r['arm']: r for r in out['runs']}
    adr = rows['R']['adr']
    assert adr['removed'] == adr['unique'] == 10 and adr['ranked_within_each_year']
    assert adr['removed_mass_kg'] == pytest.approx(adr['ledger_adr_mass_kg'], rel=1e-10)
    assert rows['I5']['forced_cloud']['retained'] > 0 and 'forced_cloud' not in rows['B']
    assert 'norad' not in json.dumps(out) and '"id":' not in json.dumps(out)


def test_ranking_is_reproduced_from_the_state_before_the_action(dense, monkeypatch):
    from kessler_sim import study_v4
    expected = []

    def check(sim, t, k, *, year):
        tb = sim.table          # independent brute-force selection, before anything is removed
        pool = []
        for row in tb.alive_rows(t):
            if (tb.source_kind[row], tb.source_class[row]) != ('catalogue', 'rocket_body'):
                continue
            if tb.parent_event[row] != -1 or tb.controlled(t, [row])[0]:
                continue
            el = tb.elements_at(t, [row])
            if (orbits.perigee_radius(el)[0] - orbits.R_MEAN > 150.
                    and orbits.apogee_radius(el)[0] - orbits.R_MEAN <= 2000. and tb.mass_kg[row] > 0):
                pool.append((-float(tb.mass_kg[row]), int(tb.ids[row])))
        expected.append((len(pool), [oid for _, oid in sorted(pool)[:k]]))
        return apply_adr(sim, t, k, year=year)

    monkeypatch.setattr(study_v4, 'apply_adr', check)
    _, report = simulate_v4(cases_v4(6)['R'], 1, 3)
    log = report['v4']['adr']['log']
    assert [(e['pool'], [x['id'] for x in e['targets']]) for e in log] == expected and len(expected) == 3
