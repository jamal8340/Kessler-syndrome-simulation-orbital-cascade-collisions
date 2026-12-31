"""Paired comparison of study directories (V1, V2, V3): same case, seed and year.

The first directory is the reference. All must come from the same catalogue file.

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
    with (directory / 'annual.csv').open(encoding='utf-8', newline='') as stream:
        rows = {(r['case'], int(r['seed']), int(r['year'])): r for r in csv.DictReader(stream)
                if int(r['year']) in HORIZONS}
    return manifest['sha256'][CATALOGUE], rows


def compare(directories):
    data = [load(d) for d in directories]
    if len({sha for sha, _ in data}) != 1:
        raise ValueError('the studies used different catalogue files and cannot be compared')
    reference = data[0][1]
    result = []
    for directory, (_, rows) in zip(directories[1:], data[1:]):
        common = sorted(set(reference) & set(rows))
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
    args = parser.parse_args()
    if len(args.directories) < 2:
        parser.error('a reference and at least one other study are required')
    rows = compare(args.directories)
    args.out.mkdir(parents=True, exist_ok=True)
    save_csv(args.out / 'comparison.csv', rows)
    for r in rows:
        if r['case'] == 'closed' and r['metric'] == 'leo_10cm':
            print(f"{r['version']} vs {r['reference']}, closed, year {r['year']}: "
                  f"{r['reference_mean']:.0f} -> {r['mean']:.0f} (n={r['n']})")
    print(args.out / 'comparison.csv')


if __name__ == '__main__':
    main()
