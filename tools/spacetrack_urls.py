"""Space-Track gp_history queries for the delta-v experiment. Nothing is downloaded here.

    python tools/spacetrack_urls.py urls satcat.csv docs/validation_v3/spacetrack
    python tools/spacetrack_urls.py coverage docs/validation_v3/spacetrack results/lifetime/input/tle
"""
import argparse
import csv
from pathlib import Path

import numpy as np

BASE = 'https://www.space-track.org/basicspacedata/query/class/gp_history'
BATCH = 50
SEED = 1
PARENTS = {  # file stem: NORAD ids, epoch range
    'parents_iridium_cosmos': ((24946, 22675), '2009-01-11--2009-02-11'),
    'parents_fengyun': ((25730,), '2006-12-12--2007-01-12'),
    'parents_cosmos1408': ((13552,), '2021-10-15--2021-11-16'),
    'sealed_parent_microsatr': ((43947,), '2019-02-25--2019-03-28'),
}
CLOUDS = {  # stem: SATCAT name, sample size (None = all), years of history
    'iridium': ('IRIDIUM 33 DEB', 300, ('2009-02-10--2010-02-10', '2010-02-10--2011-02-10')),
    'cosmos2251': ('COSMOS 2251 DEB', 300, ('2009-02-10--2010-02-10', '2010-02-10--2011-02-10')),
    'fengyun': ('FENGYUN 1C DEB', 300, ('2007-01-11--2008-01-11', '2008-01-11--2009-01-11')),
    'cosmos1408': ('COSMOS 1408 DEB', 200, ('2021-11-15--2022-11-15',)),
    # independent test: download only after the model parameters are frozen
    'sealed_microsatr': ('MICROSAT-R DEB', None, ('2019-03-27--2020-03-27',)),
}


def sample(rows, size):
    """Proportional random sample over catalogue order x (decayed or still in orbit).

    Decayed objects stay in, otherwise the sample is biased towards long lives.
    """
    rows = sorted(rows, key=lambda r: int(r['NORAD_CAT_ID']))
    ids = np.array([int(r['NORAD_CAT_ID']) for r in rows])
    if size is None or size >= len(ids):
        return ids.tolist()
    decayed = np.array([bool(r['DECAY_DATE'].strip()) for r in rows])
    third = np.arange(len(ids)) * 3 // len(ids)
    strata = [np.flatnonzero((third == t) & (decayed == d)) for t in range(3) for d in (False, True)]
    exact = np.array([len(s) * size / len(ids) for s in strata])
    take = exact.astype(int)
    take[np.argsort(take - exact)[:size - take.sum()]] += 1
    rng = np.random.default_rng(SEED)
    return sorted(int(x) for s, n in zip(strata, take) for x in rng.choice(ids[s], n, replace=False))


def url(ids, epochs):
    return (f"{BASE}/NORAD_CAT_ID/{','.join(map(str, ids))}/EPOCH/{epochs}"
            '/orderby/NORAD_CAT_ID,EPOCH/format/3le')


def queries(satcat_rows):
    out = {name: url(ids, epochs) for name, (ids, epochs) in PARENTS.items()}
    for stem, (name, size, ranges) in CLOUDS.items():
        ids = sample([r for r in satcat_rows if r['OBJECT_NAME'] == name], size)
        for k in range(0, len(ids), BATCH):
            for year, epochs in enumerate(ranges, 1):
                out[f'{stem}_b{k // BATCH + 1:02d}_y{year}'] = url(ids[k:k + BATCH], epochs)
    return out


def coverage(folder, downloads):
    for line in (folder / 'queries.tsv').read_text(encoding='utf-8').splitlines():
        name, address = line.split('\t')
        wanted = {int(x) for x in address.split('/NORAD_CAT_ID/')[1].split('/')[0].split(',')}
        if name.startswith('sealed_'):
            continue  # the test set is not opened here
        path = downloads / f'{name}.tle'
        if not path.exists():
            print(f'{name}: not downloaded')
            continue
        sets = [x for x in path.read_text(encoding='utf-8').splitlines() if x.startswith('1 ')]
        found = {int(x[2:7]) for x in sets}
        epochs = sorted((2000 + int(x[18:20]), float(x[20:32])) for x in sets)
        span = ' - '.join(f'{y}:{d:05.1f}' for y, d in (epochs[0], epochs[-1])) if epochs else '-'
        print(f'{name}: {len(found & wanted)}/{len(wanted)} objects, {len(sets)} element sets, '
              f'epochs (year:day) {span}, {path.stat().st_size / 1e6:.2f} MB')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    make = sub.add_parser('urls')
    make.add_argument('satcat', type=Path)
    make.add_argument('folder', type=Path)
    check = sub.add_parser('coverage')
    check.add_argument('folder', type=Path)
    check.add_argument('downloads', type=Path)
    args = parser.parse_args()
    if args.command == 'coverage':
        coverage(args.folder, args.downloads)
        return
    with open(args.satcat, encoding='utf-8-sig') as f:
        out = queries(list(csv.DictReader(f)))
    args.folder.mkdir(parents=True, exist_ok=True)
    (args.folder / 'queries.tsv').write_text(
        ''.join(f'{k}\t{v}\n' for k, v in out.items()), encoding='utf-8')
    print(len(out), 'queries')


if __name__ == '__main__':
    main()
