import json
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'tools'))
from validate_historical_modes import distances, stats, variant_spec, run_case, TLE_DIR


def test_exact_empirical_distances():
    assert distances([0, 1], [1, 2]) == {'ks': .5, 'wasserstein': 1.}
    assert distances([2, 2], [2]) == {'ks': 0., 'wasserstein': 0.}
    assert distances([0], [1, 2]) == {'ks': 1., 'wasserstein': 1.5}


def test_empty_and_nonfinite():
    assert distances([], [1]) == {'ks': None, 'wasserstein': None}
    assert stats([None])['mean'] is None
    assert stats([1, None, 3])['mean'] == 2.
    with pytest.raises(ValueError):
        distances([np.nan], [1])


def test_spec_does_not_change_base():
    base = {'objects': [{'id': 25730}, {'id': 900001}], 'seed': 123}
    old = json.dumps(base)
    spec = variant_spec(base, 'fengyun_1c_2007', 'parental_remnants', 5)
    assert json.dumps(base) == old
    assert spec['am_model'] == 'parental' and spec['track_residual_remnants'] is True
    assert [o['am_parent_type'] for o in spec['objects']] == ['SC', 'RB']
    assert spec['seed'] == 5


@pytest.mark.parametrize('name', ['iridium_cosmos_2009', 'fengyun_1c_2007'])
def test_historical_smoke(name):
    r = run_case(name, 2, 0, TLE_DIR)
    assert len(r['modes']) == 4
    assert all(v['count'] > 0 for v in r['real_survivors'].values())
    for m in r['modes'].values():
        assert m['invariant_violations'] == 0
        assert m['event']['count']['n'] == 2
        assert len(m['per_seed']) == 2
    json.dumps(r, allow_nan=False)
