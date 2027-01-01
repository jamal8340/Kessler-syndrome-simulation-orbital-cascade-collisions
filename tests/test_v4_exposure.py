"""Object types, shells, sources and lineage (specification 5.4 and measure 2)."""
import json

import numpy as np
import pytest

from v4_data import dense  # noqa: F401  (fixture)
from kessler_sim import Simulation, orbits
from kessler_sim.failures import YEAR
from kessler_sim.full_catalogue import load_full_catalogue
from kessler_sim.measurements import EDGES, band, forced_cloud, object_types, offspring_by_class
from kessler_sim.study_v4 import cases_v4, simulate_v4



def test_shell_boundaries():
    assert [int(band(h)) for h in (0, 499.9, 500, 699.9, 700, 900, 1999.9, 2000, 5000)] == [
        0, 1, 2, 2, 3, 4, 6, 7, 7]


def test_types_come_from_stored_labels(dense):
    tb, _, _ = load_full_catalogue(dense)
    data = json.loads(dense.read_text(encoding='utf-8'))
    types = object_types(tb, np.arange(6), 0.)
    assert [o['object_class'] for o in data['objects'][:3]] == ['active_payload', 'debris', 'rocket_body']
    assert types[:3].tolist() == ['payload_controlled', 'catalogue_debris', 'rocket_body']
    tb.category[0], tb.maneuverable[0] = 'debris', False      # inactive payload kept as debris
    assert object_types(tb, [0], 0.)[0] == 'payload_passive'
    tb.source_kind[0] = 'survivor'                            # a survivor may stay active
    assert object_types(tb, [0], 0.)[0] == 'survivor'
    tb.source_kind[0], tb.source_class[0] = 'catalogue', 'unknown'
    tb.names[0] = 'SOMETHING DEB'
    assert object_types(tb, [0], 0.)[0] == 'unknown'          # never rebuilt from the name
    tb.remove_rows([0])
    assert object_types(tb, [0], 0.)[0] == 'catalogue_debris'


def test_offspring_weights_one_or_two_parent_events():
    event = lambda i, year, parents: dict(event_id=i, t=year * YEAR, parent_event_ids=parents)
    report = dict(start_s=0., initial_event_details=[], events=[
        event(0, 1., []), event(1, 2., []), event(2, 3., [0, 1]), event(3, 4., [0]),
        event(4, 21.5, [0, 1])])                              # after parent 0's window, inside parent 1's
    classes = {i: ['rocket_body', 'unknown'] for i in range(5)}
    classes[1] = ['new_sbm', 'new_sbm']
    out = offspring_by_class(report, classes, horizon=22)
    groups = out['by_parent_classes']
    assert out['cohort_parents'] == 2
    assert groups['rocket_body+unknown'] == dict(parents=1, weighted_children=1.5)
    assert groups['new_sbm+new_sbm'] == dict(parents=1, weighted_children=1.0)
    assert offspring_by_class(dict(report, events=[]), classes, 22)['children_per_parent'] is None


def test_exposure_participants_and_products_reconcile(dense):
    _, report = simulate_v4(cases_v4(6)['L'], 1, 2)
    v4, events = report['v4'], report['events']
    assert events
    total = sum(np.sum(report['object_years_by_year'], axis=1))
    control = sum(sum(s['shell_objects']) * s['dt'] for s in v4['steps']) / YEAR
    assert total == pytest.approx(control, rel=1e-10)
    participants = np.sum([y['participants'] for y in v4['pairs']['years']], axis=0)
    targets = np.sum([y['targets'] for y in v4['pairs']['years']], axis=0)
    assert participants.sum() == 2 * len(events) and targets.sum() == len(events)
    expected = np.zeros(len(EDGES))
    for e, record in zip(events, v4['collisions']):
        assert record['event_id'] == e['event_id']
        assert record['target_altitude_km'] == pytest.approx(e['altitude_km'], abs=1e-9)
        np.add.at(expected, band(np.array(record['participant_altitude_km'])), 1)
    np.testing.assert_array_equal(participants, expected)
    sources = v4['sources']
    budgets = {b['event_id']: b for b in v4['events']}
    catastrophic = [r['event_id'] for r in v4['collisions'] if r['catastrophic_leo']]
    assert sources['products'] == sum(budgets[i]['sbm_retained'] for i in catastrophic) > 0
    share = sources['rocket_body_share']
    assert share['lower'] <= share['value'] <= share['upper']
    for record in v4['collisions']:
        assert sum(record['sbm_products_by_parent_class'].values()) <= budgets[record['event_id']]['sbm_retained']


def test_forced_cloud_measure(dense):
    _, report = simulate_v4(cases_v4(6)['I5'], 1, 2)
    cloud = report['v4']['forced_cloud']
    assert cloud['retained'] == report['initial_event_details'][0]['n_fragments'] > 0
    assert cloud['life20_sum_years'] is None and cloud['life20_mean_years'] is None   # horizon below 20
    assert 0 < cloud['observed_sum_years'] <= 2 * cloud['retained']
    assert cloud['lost_reentry'] + cloud['lost_collision'] <= cloud['retained']
    assert report['v4']['forced_cloud'] != simulate_v4(cases_v4(6)['I10'], 1, 2)[1]['v4']['forced_cloud']


def test_restricted_lifetime_over_twenty_years():
    sim = Simulation()
    el = orbits.Elements(np.full(4, orbits.R_MEAN + 800.), np.zeros(4), np.ones(4), np.zeros(4),
                         np.zeros(4), np.zeros(4))
    sim.table.add([1, 2, 3, 4], list('abcd'), 'fragment', 1., .1, el, t_ref=0.)
    sim.table.destroy([0, 1, 2], np.array([5., 12., 30.]) * YEAR)
    sim.reentries[1] = 5. * YEAR
    sim.events = [type('Event', (), dict(fragment_ids=np.array([1, 2, 3, 4])))]
    out = forced_cloud(sim, 1, 0., 25 * YEAR)
    assert out['life20_sum_years'] == pytest.approx(5 + 12 + 20 + 20)
    assert out['life20_mean_years'] == pytest.approx(57 / 4)
    assert (out['lost_reentry'], out['lost_collision']) == (1, 1)


def test_zero_exposure_and_unequal_intervals():
    from kessler_sim.measurements import Exposure, PairExposure
    exposure = Exposure()
    empty = np.empty((0, 3))
    exposure(1., 100., empty, year=0)
    assert exposure.steps[0][2] == [0] * len(EDGES)
    r = np.array([[orbits.R_MEAN + 600., 0., 0.], [orbits.R_MEAN + 800., 0., 0.]])
    exposure = Exposure()
    exposure(1., .25 * YEAR, r, year=0)
    exposure(2., .75 * YEAR, r[:1], year=0)
    total = sum(weight * np.array(counts) for _, weight, counts, _ in exposure.steps)
    assert total[band(600.)] == pytest.approx(1.) and total[band(800.)] == pytest.approx(.25)
    assert PairExposure().report()['coordination_coverage'] == 'no_coverage'
    report = dict(start_s=0., initial_event_details=[], events=[])
    assert offspring_by_class(report, {}, 100)['children_per_parent'] is None
