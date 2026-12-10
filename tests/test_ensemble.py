"""Series runner (kessler_sim.ensemble): grid of options x seeds, saved runs, tables, plots."""
import csv
import json

import numpy as np
import pytest

from kessler_sim import Simulation, ensemble, orbits


def small_catalogue():
    """Six objects in two tight groups: a few collisions within days."""
    sim = Simulation()
    n = 6
    z = np.zeros(n)
    a = orbits.R_MEAN + np.array([500., 500., 500., 800., 800., 800.])
    sim.table.add(range(1, n + 1), [f'o{k}' for k in range(n)],
                  ['active', 'active', 'debris', 'active', 'debris', 'debris'], 500., 3000.,
                  orbits.Elements(a, z, z + np.array([.9, 1.0, 1.1, .9, 1.0, 1.1]), z, z, z, z), 0.,
                  am_m2_per_kg=.01)
    return sim


@pytest.fixture
def catalogue(monkeypatch):
    monkeypatch.setattr(Simulation, 'from_catalogue', classmethod(lambda cls: small_catalogue()))


def test_parse_seeds():
    assert ensemble.parse_seeds('1-3,7,2') == [1, 2, 3, 7]
    for bad in ('3-1', 'a', '1-', ''):
        with pytest.raises(ValueError):
            ensemble.parse_seeds(bad)


def test_parse_vary():
    assert ensemble.parse_vary(['failure-rate=0,0.5', '--no-stationkeeping=on,off']) == [
        ('failure-rate', ('0', '0.5')), ('no-stationkeeping', ('on', 'off'))]
    for bad in (['seed=1,2'], ['output=a'], ['bogus=1'], ['failure-rate'], ['failure-rate=0,0'],
                ['no-stationkeeping=2'], ['years=1', 'years=2']):
        with pytest.raises(ValueError):
            ensemble.parse_vary(bad)


def test_build_jobs():
    jobs = ensemble.build_jobs(['--years', '0.1', '--initial-impact'],
                               [('failure-rate', ('0', '1')), ('solar-cycle', ('none', 'high'))], [1, 2])
    assert len(jobs) == 8 and len({j.run_id for j in jobs}) == 8
    job = jobs[1]
    assert job.run_id == 'failure-rate=0__solar-cycle=none__seed002'
    assert job.label == 'failure-rate=0, solar-cycle=none'
    assert job.argv == ('--years', '0.1', '--initial-impact', '--progress-every-days', '0',
                        '--failure-rate', '0', '--seed', '2', '--impact-seed', '2')
    assert '--solar-cycle' in jobs[2].argv and 'high' in jobs[2].argv
    with pytest.raises(ValueError):
        ensemble.build_jobs(['--seed', '3'], [], [1])
    with pytest.raises(ValueError):
        ensemble.build_jobs(['--failure-rate', '0.1'], [('failure-rate', ('0',))], [1])
    with pytest.raises(ValueError):
        ensemble.build_jobs([], [('failure-rate', ('2',))], [1])


def read_csv(path):
    with open(path, newline='', encoding='utf-8') as f:
        return list(csv.DictReader(f))


def test_series_tables_resume_and_merge(tmp_path, catalogue):
    out = tmp_path / 'series'
    argv = ['--name', 'test', '--out', str(out), '--seeds', '1-2', '--vary', 'failure-rate=0,1',
            '--years', '0.02', '--workers', '1', '--note', 'test']
    assert ensemble.main(argv) == 0
    runs = read_csv(out / 'runs.csv')
    assert [(r['failure-rate'], r['seed']) for r in runs] == [('0', '1'), ('0', '2'), ('1', '1'), ('1', '2')]
    assert all(r['status'] == 'completed' for r in runs)
    assert {r['controlled_initial'] for r in runs} == {'3', '0'}
    summary = read_csv(out / 'summary.csv')
    assert [s['label'] for s in summary] == ['failure-rate=0', 'failure-rate=1']
    assert summary[0]['runs'] == '2' and 'collisions_mean' in summary[0]
    info = json.loads((out / 'summary.json').read_text())
    assert info['seeds'] == [1, 2] and info['vary'] == [['failure-rate', ['0', '1']]]
    assert (out / 'plots' / 'objects.png').stat().st_size > 1000
    assert any(r['series'] == 'objects' for r in read_csv(out / 'timeseries.csv'))
    report = ensemble.load_run(out / 'runs' / 'failure-rate=1__seed002.json.gz')
    assert report['ensemble']['seed'] == 2 and report['failures']['annual_probability'] == 1

    # A second call reuses the saved runs.
    saved = {p.name: p.stat().st_mtime_ns for p in (out / 'runs').iterdir()}
    assert ensemble.main(argv) == 0
    assert {p.name: p.stat().st_mtime_ns for p in (out / 'runs').iterdir()} == saved
    # Other fixed options with the same folder: refused.
    with pytest.raises(SystemExit):
        ensemble.main(argv[:-4] + ['--years', '0.03', '--workers', '1'])

    # Runs from another computer (seed 3) merged with --report-only.
    other = tmp_path / 'other'
    assert ensemble.main(['--name', 'test', '--out', str(other), '--seeds', '3', '--vary', 'failure-rate=0,1',
                          '--years', '0.02', '--workers', '1', '--no-plots']) == 0
    for path in (other / 'runs').glob('*.json.gz'):
        path.rename(out / 'runs' / path.name)
    assert ensemble.main(['--name', 'test', '--out', str(out), '--report-only', '--no-plots']) == 0
    assert len(read_csv(out / 'runs.csv')) == 6
    assert read_csv(out / 'summary.csv')[1]['runs'] == '3'


def synthetic_report(status='completed', end_years=2.):
    year = ensemble.YEAR
    events = [dict(t=.5 * year, parent_event_ids=[], altitude_km=500., n_fragments=100, catastrophic=True),
              dict(t=1.2 * year, parent_event_ids=[0], altitude_km=800., n_fragments=50, catastrophic=False),
              dict(t=1.5 * year, parent_event_ids=[0, 1], altitude_km=810., n_fragments=10, catastrophic=True)]
    history = [dict(t=0., days=0., alive=100, alive_10cm=100, by_category={'active': 60, 'debris': 40},
                    controlled=60, alt_hist=[1, 2], alt_hist_fragments=[0, 0]),
               dict(t=end_years * year, days=end_years * 365.25, alive=200, alive_10cm=190,
                    by_category={'active': 58, 'debris': 40, 'fragment': 102}, controlled=55,
                    alt_hist=[3, 4], alt_hist_fragments=[1, 1])]
    return dict(status=status, completed=status == 'completed', seed=7, start_s=0., end_s=end_years * year,
                years=2., simulated_years=end_years, elapsed_s=60., initial_alive=100, final_alive=200,
                peak_alive_at_tick=210, controlled_initial=60, controlled_final=55, failed_by_end=4,
                drag_reentries=9, expected_collisions=2.5, descendant_collisions=2,
                initial_descendant_collisions=0, children_of_initial=0, children_per_collision=1.0,
                max_generation=3, record_every_days=30., events=events, history=history,
                ensemble=dict(run_id='x__seed007', label='x=1', combo=[['x', '1']], seed=7))


def test_run_metrics_and_curves():
    m = ensemble.run_metrics(synthetic_report())
    assert (m['collisions'], m['g2plus'], m['catastrophic'], m['fragments_created']) == (3, 2, 2, 160)
    assert m['collisions_per_year'] == 1.5 and m['g2plus_share'] == pytest.approx(2 / 3)
    assert (m['collisions_first_year'], m['collisions_last_year']) == (1, 2)
    assert m['final_10cm'] == 190 and m['final_fragments'] == 102 and m['x'] == '1'
    assert m['collision_altitude_median_km'] == 800. and m['years_to_limit'] is None
    stopped = ensemble.run_metrics(synthetic_report('max_objects', end_years=1.6))
    assert stopped['years_to_limit'] == 1.6 and stopped['collisions_last_year'] == 2
    grid = np.array([0., 200., 500., 700., 800.])
    curves = ensemble.run_curves(synthetic_report(), grid)
    np.testing.assert_array_equal(curves['collisions'], [0, 1, 2, 3, np.nan])
    np.testing.assert_array_equal(curves['g2plus'], [0, 0, 1, 2, np.nan])
    assert curves['objects'][0] == 100 and np.isnan(curves['objects'][-1])
    np.testing.assert_array_equal(ensemble.yearly_collisions(synthetic_report(), 2), [1, 2])
    per_year = ensemble.yearly_collisions(synthetic_report('max_objects', end_years=1.6), 2)
    assert per_year[0] == 1 and np.isnan(per_year[1])


def test_summary_statistics():
    rows = [dict(label='a', x='1', status='completed', completed=True, years_to_limit=None, collisions=c)
            for c in (10, 12, 14)]
    (row,) = ensemble.summarize(rows, ['a'], ['x'])
    assert row['runs'] == 3 and row['x'] == '1'
    assert row['collisions_mean'] == 12 and row['collisions_sd'] == 2
    assert row['collisions_ci95'] == pytest.approx(4.303 * 2 / 3 ** .5, rel=1e-3)
