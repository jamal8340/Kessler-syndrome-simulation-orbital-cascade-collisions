import csv
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'tools'))
from compare_versions import METRICS, compare


def study(directory, keys, runs=None):
    directory.mkdir()
    runs = runs or sorted({(c, s) for c, s, _ in keys})
    (directory / 'manifest.json').write_text(json.dumps(dict(
        years=1, sha256={'catalogue_full.json': 'x'},
        runs=[dict(case=c, seed=s) for c, s in runs])), encoding='utf-8')
    with (directory / 'annual.csv').open('w', encoding='utf-8', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['case', 'seed', 'year', *METRICS])
        writer.writerows([*k, *[1] * len(METRICS)] for k in keys)
    return directory


FULL = [('closed', s, y) for s in (1, 2) for y in (0, 1)]


def keys():
    from compare_versions import HORIZONS
    return [k for k in FULL if k[2] in HORIZONS]


def test_complete_studies_compare(tmp_path):
    rows = compare([study(tmp_path / 'a', keys()), study(tmp_path / 'b', keys())])
    assert {r['n'] for r in rows} == {2}


def test_duplicated_row_is_rejected(tmp_path):
    bad = study(tmp_path / 'b', keys() + keys()[:1])
    with pytest.raises(ValueError, match='duplicated'):
        compare([study(tmp_path / 'a', keys()), bad])


def test_row_missing_from_a_listed_run_is_rejected(tmp_path):
    runs = [('closed', 1), ('closed', 2)]
    bad = study(tmp_path / 'b', keys()[:-1], runs)
    with pytest.raises(ValueError, match='missing'):
        compare([study(tmp_path / 'a', keys()), bad])


def test_smaller_study_needs_explicit_subset(tmp_path):
    full = study(tmp_path / 'a', keys())
    small = study(tmp_path / 'b', [k for k in keys() if k[1] == 1])
    with pytest.raises(ValueError, match='--subset'):
        compare([full, small])
    assert {r['n'] for r in compare([full, small], subset=True)} == {1}
