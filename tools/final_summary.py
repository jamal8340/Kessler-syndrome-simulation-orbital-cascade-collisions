"""Check the finished V1/V2/V3 studies and collect per-seed metrics and paired differences.

Reads only the summary files of each study (not the stored runs) and never writes into
the result directories. Stops at the first missing or duplicated run.

    python tools/final_summary.py
"""
import argparse
import csv
import json
from pathlib import Path
from statistics import mean, stdev

from scipy.stats import t as student

from kessler_sim.study_report import save_csv

VERSIONS = dict(V1='results/nine', V2='results/nine_v2', V3='results/nine_v3')
PAIRS = (('V2', 'V1'), ('V3', 'V2'), ('V3', 'V1'))
SEEDS = range(1, 11)
STUDIES = {
    1: ('closed',), 2: ('closed', 'impact_500', 'impact', 'impact_1000'),
    4: ('no_avoidance', 'avoid_50', 'avoid_90', 'avoid_99', 'avoid_999'),
    5: ('closed', 'no_avoidance', 'blackout', 'failures'), 6: ('low_sun', 'closed', 'high_sun'),
    7: ('closed',), 8: ('closed', 'cube', 'radius_15'), 9: ('closed', 'launches', 'growth'),
}


def read(path):
    with path.open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream))


def keyed(rows, fields, expected, name):
    """Index rows by fields; every expected key exactly once and nothing else."""
    index = {}
    for r in rows:
        key = tuple(str(r[f]) for f in fields)
        if key in index:
            raise ValueError(f'{name}: duplicated {key}')
        index[key] = r
    wanted = {tuple(str(x) for x in k) for k in expected}
    if set(index) != wanted:
        raise ValueError(f'{name}: {len(wanted - set(index))} missing, {len(set(index) - wanted)} extra')
    return index


def load(directory):
    manifest, audit = [json.loads((directory / f'{f}.json').read_text(encoding='utf-8'))
                       for f in ('manifest', 'audit')]
    cases = sorted(manifest['cases'])
    runs = [(c, s) for c in cases for s in SEEDS]
    listed = keyed(manifest['runs'], ('case', 'seed'), runs, f'{directory}/manifest')
    if len(cases) != 17 or any(r['status'] != 'completed' or r['years'] != 100 for r in listed.values()):
        raise ValueError(f'{directory}: unfinished runs or wrong case list')
    metrics = keyed(read(directory / 'metrics.csv'), ('case', 'seed'), runs, f'{directory}/metrics')
    table = keyed(read(directory / 'runs.csv'), ('case', 'seed'), runs, f'{directory}/runs')
    for key, r in metrics.items():
        # 'final' is LEO >= 10 cm in metrics.csv and all tracked objects in runs.csv.
        if not (float(table[key]['final']) == float(listed[key]['final'])
                and float(r['collisions']) == float(table[key]['collisions'])
                == float(listed[key]['collisions'])):
            raise ValueError(f'{directory}: tables disagree for {key}')
    catalogue = manifest['sha256']['catalogue_full.json']
    if (audit['runs'] != len(runs) or audit['seeds'] != list(SEEDS) or audit['catalogue_sha256'] != catalogue
            or set(audit['raw_hashes']) != {f'{c}-{s}.json.gz' for c, s in runs}):
        raise ValueError(f'{directory}: audit does not match the manifest')

    keyed(read(directory / 'paired_vs_closed.csv'), ('case', 'seed', 'year'),
          [(c, s, y) for c in cases if c != 'closed' for s in SEEDS for y in (1, 10, 25, 50, 100)],
          f'{directory}/paired_vs_closed')
    history = keyed(read(directory / 'historical_seeds.csv'), ('parent', 'seed'),
                    [(p, s) for p in ('IRIDIUM 33', 'COSMOS 2251') for s in SEEDS],
                    f'{directory}/historical_seeds')
    cloud = keyed(read(directory / 'solar_cloud.csv'), ('solar', 'seed'),
                  [(x, s) for x in ('low', 'nominal', 'high') for s in SEEDS], f'{directory}/solar_cloud')
    shells = read(directory / 'shells.csv')
    if len({(r['case'], r['seed'], r['start'], r['stop'], r['lo']) for r in shells}) != len(shells):
        raise ValueError(f'{directory}: duplicated shell rows')
    bands = [r for r in shells if r['case'] == 'closed' and r['start'] == '0' and r['stop'] == '100'
             and 300 <= float(r['lo']) < 2000]
    bands = keyed(bands, ('lo', 'seed'), {(r['lo'], s) for r in bands for s in SEEDS},
                  f'{directory}/shells')
    if len(bands) != 6 * len(SEEDS):
        raise ValueError(f'{directory}: six altitude bands expected')

    # (source, case, metric) -> {seed: value}
    values = {}
    def put(source, case, seed, metric, value):
        values.setdefault((source, case, metric), {})[int(seed)] = None if value in ('', None) else float(value)
    for (case, seed), r in metrics.items():
        for k, v in r.items():
            if k not in ('case', 'seed'):
                put('study', case, seed, k, v)
    for (parent, seed), r in history.items():
        for k in ('initial', 'y2013', 'y2016', 'y2026', 'ratio_16_26', 'height_km_median', 'height_km_ks'):
            put('historical', parent, seed, k, r[k])
    for (solar, seed), r in cloud.items():
        for k in ('rmst100_y', 'rmst20_y', 'remaining_1', 'remaining_10', 'remaining_25', 'remaining_100'):
            put('solar_cloud', solar, seed, k, r[k])
    for (lo, seed), r in bands.items():
        for k in ('events_per_100k', 'mean_residents', 'events'):
            put('band', f'{int(float(lo))}-{int(float(r["hi"]))}', seed, k, r[k])
    info = dict(catalogue=catalogue, cases=manifest['cases'], inputs=audit['source_inputs'],
                groups=manifest.get('source_groups', []), observed=json.loads(
                    (directory / 'historical.json').read_text(encoding='utf-8'))['observations'],
                arc=audit['arc_check'])
    return info, metrics, values


def interval(delta):
    n = len(delta)
    if n < 2:
        return dict(n=n, difference=mean(delta) if n else None, sd=None, low95=None, high95=None)
    avg, sd = mean(delta), stdev(delta)
    half = student.ppf(.975, n - 1) * sd / n ** .5
    return dict(n=n, difference=avg, sd=sd, low95=avg - half, high95=avg + half)


def contrast(a, b):
    """Paired b - a over seeds; seeds where either value is undefined are left out."""
    if set(a) != set(b):
        raise ValueError('different seeds')
    seeds = [s for s in sorted(a) if a[s] is not None and b[s] is not None]
    return interval([b[s] - a[s] for s in seeds]), seeds


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=Path('docs/validation_v3'))
    args = parser.parse_args()
    data = {v: load(Path(d)) for v, d in VERSIONS.items()}
    first = data['V1'][0]
    for version, (info, _, values) in data.items():
        for k in ('catalogue', 'cases', 'inputs', 'observed'):
            if info[k] != first[k]:
                raise ValueError(f'{version}: different {k}')
        if set(values) != set(data['V1'][2]):
            raise ValueError(f'{version}: different metric set')

    seeds_rows = [dict(version=v, studies=';'.join(str(s) for s, c in STUDIES.items() if case in c),
                       **r) for v, (_, metrics, _) in data.items() for (case, _), r in sorted(
                           metrics.items(), key=lambda x: (x[0][0], int(x[0][1])))]
    other = [dict(version=v, source=source, case=case, metric=metric, seed=seed, value=value)
             for v, (_, _, values) in data.items() for (source, case, metric), by in values.items()
             if source != 'study' for seed, value in sorted(by.items())]

    between = []
    for new, old in PAIRS:
        for key, a in data[old][2].items():
            d, seeds = contrast(a, data[new][2][key])
            between.append(dict(comparison=f'{new}-{old}', source=key[0], case=key[1], metric=key[2],
                                reference_mean=mean(a[s] for s in seeds) if seeds else None,
                                mean=mean(data[new][2][key][s] for s in seeds) if seeds else None, **d))
    effects = []
    for v, (_, _, values) in data.items():
        for (source, case, metric), by in values.items():
            if source == 'study' and case != 'closed':
                d, _ = contrast(values['study', 'closed', metric], by)
                effects.append(dict(version=v, case=case, reference='closed', metric=metric, **d))
            if source == 'solar_cloud' and case != 'nominal':
                d, _ = contrast(values[source, 'nominal', metric], by)
                effects.append(dict(version=v, case='cloud_' + case, reference='cloud_nominal',
                                    metric=metric, **d))
    args.out.mkdir(parents=True, exist_ok=True)
    for name, rows in (('final_seed_metrics', seeds_rows), ('final_seed_diagnostics', other),
                       ('final_version_differences', between), ('final_case_effects', effects)):
        save_csv(args.out / f'{name}.csv', rows)
        print(name, len(rows))
    print('catalogue', first['catalogue'][:12], 'V1 source groups', len(data['V1'][0]['groups']))


if __name__ == '__main__':
    main()
