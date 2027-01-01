"""A/M filter order (B3) and the fixed arc cohort (B3a). Synthetic data only."""
from datetime import datetime, timezone
from pathlib import Path
import sys

import numpy as np
import pytest
from sgp4.api import Satrec, WGS72, jday
from sgp4.exporter import export_tle

from kessler_sim import drag, fast_drag, orbits
from kessler_sim.full_catalogue import refit_decay_am
from kessler_sim.study_provenance import sha_file as v4_sha

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'tools'))
import v3_synthetic as synthetic  # noqa: E402
import validate_v4 as v4  # noqa: E402

EPOCH = synthetic.EPOCH_JD
FITS = [.002, 1., np.nan, .99, .0019, .05]


@pytest.fixture(autouse=True)
def atmosphere(tmp_path, monkeypatch):
    synthetic.atmosphere(tmp_path / 'atmosphere', monkeypatch.setattr)
    yield
    monkeypatch.undo()
    for table in (drag.solar_cycle_table, drag.forecast_ap_table, drag.ap_density_table):
        table.cache_clear()
    fast_drag.parameters.cache_clear()


def elements(n):
    return np.array([[orbits.R_MEAN + 500 + 10 * k, .001, 1.5, 0, 0, 0, 0] for k in range(n)])


def times_108(rows, el, am, epoch, options):
    assert all(r['param_source'] == 'decay_fit' for r in rows) and len(rows) == len(el)
    return am * 1.08, {}


def apply(profile, fits=FITS, refit=times_108):
    ids = list(range(100, 100 + len(fits)))
    return v4.apply_am(ids, ['X DEB'] * len(fits), fits, elements(len(fits)), EPOCH, profile, refit=refit)


def test_range_filter_comes_before_the_refit():
    new, old = apply('V4'), apply('V3_repro')
    accepted = [s == 'decay_fit' for s in new['source']]
    assert accepted == [True, True, False, True, False, True]          # as the importer
    imported = [v4.debris_parameters(100 + k, 'X DEB', f)[4] for k, f in enumerate(FITS)]
    assert new['source'] == imported
    np.testing.assert_allclose(new['am'][[0, 1, 3, 5]], np.array([.002, 1., .99, .05]) * 1.08)
    for k in (2, 4):       # rejected fits keep the drawn A/M
        assert new['am'][k] == v4.debris_parameters(100 + k, 'X DEB', None)[2]
    assert [s == 'decay_fit' for s in old['source']] == [True, False, False, False, True, True]
    counts = v4.am_classification(list(range(100, 106)), ['X DEB'] * 6, FITS, elements(6), EPOCH,
                                  refit=times_108)
    assert counts == dict(objects=6, accepted=4, rejected=2, changed_vs_old_order=3, to_fit=2, from_fit=1)


def test_no_fits_and_empty_sample():
    def never(*args):
        raise AssertionError('refit must not be called without accepted fits')
    assert apply('V4', [np.nan, 5.], never)['source'] == ['sbm_distribution'] * 2
    assert apply('V4', [], never)['source'] == [] == apply('V3_repro', [], never)['source']


def test_refit_reproduces_the_observed_decay():
    fits = [.01, .05, .3]
    el = elements(3)
    new = apply('V4', fits, refit_decay_am)['am']
    old = drag.DragConfig(solar_cycle='nominal', epoch_jd=EPOCH)
    v3 = drag.DragConfig(solar_cycle='nominal', epoch_jd=EPOCH, **v4.drag_options('V4'))
    before = drag.decay_rates(el[:, 0], el[:, 1], np.array(fits), old, t=0.)[0]
    after = drag.decay_rates(el[:, 0], el[:, 1], new, v3, t=0., inc=el[:, 2])[0]
    assert (before < 0).all()
    np.testing.assert_allclose(after, before, rtol=1e-12)
    np.testing.assert_array_equal(apply('V2', fits, refit_decay_am)['am'], fits)


def tle(number, altitude, bstar, when=(2026, 11, 10, 0, 0, 0.)):
    jd, fr = jday(*when)
    sat = Satrec()
    n = np.sqrt(orbits.MU / (orbits.R_MEAN + altitude) ** 3) * 60.
    sat.sgp4init(WGS72, 'i', number, jd + fr - 2433281.5, bstar, 0., 0., .001, 0., np.radians(86.4),
                 0., n, 1.)
    return ('X DEB', *export_tle(sat))


def targets(ids, epoch='2026-12-29T00:00:00+00:00'):
    return [dict(norad_id=i, gp_epoch_utc=epoch, mean_elements=[orbits.R_MEAN + 650, 0, 0, 0, 0, 0, 0])
            for i in ids]


START_JD = v4.datetime_to_jd(v4.ARC_START)


def cohort(sets, rows):
    return v4.match_arc_ids(sets, rows, START_JD, EPOCH, parent_id=1)


def test_cohort_is_fixed_before_prediction_and_order_free():
    sets = [tle(11, 700., 1e-4), tle(12, 750., 1e-4), tle(13, 800., 1e-4), tle(14, 650., 1e-4),
            tle(1, 700., 1e-4)]
    rows = targets([11, 12, 13]) + targets([14], '2026-11-12T00:00:00+00:00')
    first = cohort(sets, rows)
    assert first['t_ids'] == [11, 12, 13, 14] and list(first['o']) == [11, 12, 13]
    assert first['excluded'] == {14: 'gp_not_after_start'}
    second = cohort(sets[::-1], rows[::-1])
    assert second == first
    result = v4.score_arc(first, {p: v4.predict_arc(first, p) for p in v4.PROFILES})
    assert result == v4.score_arc(second, {p: v4.predict_arc(second, p) for p in v4.PROFILES})
    assert result['status'] == 'scored' and (result['T'], result['O'], result['S']) == (4, 3, 3)
    assert set(result['models']) == set(v4.PROFILES) and result['reference_on_S'] == result['reference_on_O']
    with pytest.raises(ValueError, match='duplicated'):
        cohort(sets + sets[:1], rows)
    with pytest.raises(ValueError, match='duplicated'):
        cohort(sets, rows + rows[:1])
    empty = cohort(sets, targets([99]))
    assert v4.score_arc(empty, {p: v4.predict_arc(empty, p) for p in v4.PROFILES})['status'] == 'missing_data'


def fake_cohort():
    base = [7000., 0., 1., 0., 0., 0., 0.]
    o = {i: dict(name='X DEB', elements=base, decay=(7000., 0., 1e-15), target_a_km=7000. - d,
                 gp_jd=START_JD + 40, epoch_gap_days=EPOCH - START_JD - 40)
         for i, d in ((11, .5), (12, 1.), (13, 30.))}
    return dict(start_jd=START_JD, end_jd=EPOCH, t_ids=list(o), excluded={}, o=o,
                o_hash=v4.digest(sorted(o)))


def fake_prediction(cohort_, lost=()):
    return dict(o_hash=cohort_['o_hash'], objects={
        i: dict(am_source='decay_fit', delta_a_km=None, status='predicted_reentry', reentry_jd=START_JD + 5)
        if i in lost else dict(am_source='decay_fit', delta_a_km=-.7, status='alive', reentry_jd=None)
        for i in cohort_['o']})


def test_losing_the_worst_object_cannot_improve_the_comparison():
    c = fake_cohort()
    result = v4.score_arc(c, dict(a=fake_prediction(c), b=fake_prediction(c, lost=[13])))
    assert (result['O'], result['S']) == (3, 2)
    assert result['models']['b']['premature_reentry'] == 1 and result['models']['a']['premature_reentry'] == 0
    assert result['models']['b']['coverage'] == pytest.approx(2 / 3)
    assert result['models']['a']['on_S'] == result['models']['b']['on_S']     # same IDs, same errors
    assert result['reference_on_O']['static']['mae_m'] != result['reference_on_S']['static']['mae_m']
    # disjoint losses: equal counts, different identifiers, one common survivor
    other = v4.score_arc(c, dict(a=fake_prediction(c, lost=[11]), b=fake_prediction(c, lost=[12])))
    assert other['S'] == 1 and other['models']['a']['alive'] == other['models']['b']['alive'] == 2
    assert other['s_hash'] == v4.digest([13])
    none = v4.score_arc(c, dict(a=fake_prediction(c, lost=[11, 12, 13])))
    assert none['status'] == 'no_common_survivors' and 'reference_on_S' not in none


def test_unaccounted_identifiers_or_another_cohort_stop_the_check():
    c = fake_cohort()
    short = fake_prediction(c)
    del short['objects'][13]
    with pytest.raises(ValueError, match='accounted'):
        v4.score_arc(c, dict(a=short))
    with pytest.raises(ValueError, match='different cohort'):
        v4.score_arc(c, dict(a=dict(fake_prediction(c), o_hash='x')))
    bad = fake_prediction(c)
    bad['objects'][11] = dict(am_source='decay_fit', delta_a_km=None, status='invalid', reentry_jd=None)
    assert v4.score_arc(c, dict(a=bad))['status'] == 'blocked_invalid_prediction'


def test_whole_check_writes_aggregates_and_marks_missing_files(tmp_path, monkeypatch):
    # The manifest hashes the model inputs: never read the private catalogue from a test.
    synthetic.use(monkeypatch.setattr, synthetic.catalogue(tmp_path / 'catalogue_full.json', n=3))
    lines = [x for s in (tle(11, 700., 1e-4), tle(12, 750., 1e-4)) for x in s]
    (tmp_path / 'a.tle').write_text('\n'.join(lines), encoding='utf-8')
    frozen = dict(epoch_jd=EPOCH, objects=targets([11, 12]))
    summary, local = v4.arc_check_v4(frozen, tmp_path, parents=[(1, 'A', 'a.tle'), (2, 'B', 'none.tle')])
    assert summary['retrospective'] and summary['parents']['B']['status'] == 'missing_data'
    assert summary['parents']['A']['status'] == 'scored' and local['A']['o_ids'] == [11, 12]
    assert summary['parents']['A']['am_classification']['objects'] == 2
    row = local['A']['objects'][11]
    assert set(row['models']) == set(v4.PROFILES) and row['epoch_gap_days'] > 0
    assert summary['parents']['A']['models']['V3_repro']['own_survivors_reproduction']['n'] == 2
    assert 'B' not in local and summary['parents']['B']['reason'] == 'TLE file absent'
    manifest = v4.arc_manifest(tmp_path, [(1, 'A', 'a.tle'), (2, 'B', 'none.tle')])
    files = manifest['model_and_data']['files']
    assert 'input:tle:A' in files and 'input:tle:B' not in files
    assert files['input:catalogue'] == v4_sha(tmp_path / 'catalogue_full.json')
    assert '"11"' not in str(summary) and datetime.fromisoformat(summary['start_utc']).tzinfo == timezone.utc
