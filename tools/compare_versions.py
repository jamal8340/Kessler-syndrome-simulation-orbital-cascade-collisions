"""Paired comparison of study directories (V1, V2, V3): same case, seed and year.

The first directory is the reference. All must come from the same catalogue file.
Every run listed in a manifest must have all its horizon rows, once. All studies must
hold the same case/seed/year keys; --subset allows a deliberate partial comparison
(for example a one-year check) and reports how many keys were left out.

    python tools/compare_versions.py results/nine results/nine_v2 results/nine_v3 --out results/compare_v3
"""
import argparse
import csv
import json
from pathlib import Path
from statistics import mean, stdev

from scipy.stats import t as student

from kessler_sim.study_report import HORIZONS, save_csv

CATALOGUE = 'catalogue_full.json'
METRICS = ('leo_10cm', 'alive', 'alive_mass_kg', 'collisions', 'catastrophic_leo', 'g2plus',
           'generated', 'fragments_alive', 'drag_reentries')


def load(directory):
    manifest = json.loads((directory / 'manifest.json').read_text(encoding='utf-8'))
    rows = {}
    with (directory / 'annual.csv').open(encoding='utf-8', newline='') as stream:
        for r in csv.DictReader(stream):
            if int(r['year']) not in HORIZONS:
                continue
            key = (r['case'], int(r['seed']), int(r['year']))
            if key in rows:
                raise ValueError(f'{directory}: duplicated row for case/seed/year {key}')
            rows[key] = r
    runs = [(r['case'], int(r['seed'])) for r in manifest['runs']]
    if len(set(runs)) != len(runs):
        raise ValueError(f'{directory}: the manifest lists a run twice')
    horizons = [y for y in HORIZONS if y <= int(manifest['years'])]
    expected = {(case, seed, year) for case, seed in runs for year in horizons}
    if set(rows) != expected:
        raise ValueError(f'{directory}: annual.csv does not match the manifest, '
                         f'{len(expected - set(rows))} rows missing, {len(set(rows) - expected)} extra')
    return manifest['sha256'][CATALOGUE], rows


def compare(directories, subset=False):
    data = [load(d) for d in directories]
    if len({sha for sha, _ in data}) != 1:
        raise ValueError('the studies used different catalogue files and cannot be compared')
    reference = data[0][1]
    result = []
    for directory, (_, rows) in zip(directories[1:], data[1:]):
        common = sorted(set(reference) & set(rows))
        missing, extra = len(set(reference) - set(rows)), len(set(rows) - set(reference))
        if missing or extra:
            if not subset:
                raise ValueError(f'{directory}: different case/seed/year keys than the reference, '
                                 f'{missing} missing, {extra} extra (use --subset if intended)')
            print(f'{directory.name}: partial comparison, {len(common)} shared keys, '
                  f'{missing} only in reference, {extra} only here')
        if not common:
            raise ValueError(f'no common case/seed/year in {directory}')
        for case, year in dict.fromkeys((c, y) for c, _, y in common):
            keys = [k for k in common if k[0] == case and k[2] == year]
            for metric in METRICS:
                a = [float(reference[k][metric]) for k in keys]
                b = [float(rows[k][metric]) for k in keys]
                delta = [y - x for x, y in zip(a, b)]
                n = len(delta)
                half = student.ppf(.975, n - 1) * stdev(delta) / n ** .5 if n > 1 else None
                result.append(dict(
                    version=directory.name, reference=directories[0].name, case=case, year=year,
                    metric=metric, n=n, reference_mean=mean(a), mean=mean(b), difference=mean(delta),
                    low95=None if half is None else mean(delta) - half,
                    high95=None if half is None else mean(delta) + half))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directories', nargs='+', type=Path)
    parser.add_argument('--out', type=Path, default=Path('results/compare_v3'))
    parser.add_argument('--subset', action='store_true',
                        help='compare only the shared case/seed/year keys')
    args = parser.parse_args()
    if len(args.directories) < 2:
        parser.error('a reference and at least one other study are required')
    rows = compare(args.directories, args.subset)
    args.out.mkdir(parents=True, exist_ok=True)
    save_csv(args.out / 'comparison.csv', rows)
    for r in rows:
        if r['case'] == 'closed' and r['metric'] == 'leo_10cm':
            print(f"{r['version']} vs {r['reference']}, closed, year {r['year']}: "
                  f"{r['reference_mean']:.0f} -> {r['mean']:.0f} (n={r['n']})")
    print(args.out / 'comparison.csv')


if __name__ == '__main__':
    main()
