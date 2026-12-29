import sys
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
import prototype_mass_closure as p


def test_reserve_matches_previous_analytic_audit():
    assert p.expected_band_mass(1460,1,'SC') == pytest.approx(250.0587,rel=.002)
    assert p.expected_band_mass(1460,1,'RB') == pytest.approx(238.5832,rel=.002)


def test_closure_and_shift():
    r=p.close_parent(900,'RB',100,100,2,np.random.default_rng(42))
    assert r['status']=='ok'
    assert r['medium_count']==100
    assert r['large_mass_kg']>0
    assert r['mass_error_kg']<1e-10
    assert r['large_chi_shift']==pytest.approx(-np.log10(r['large_mass_scale']))


def test_infeasible_reserve():
    assert p.close_parent(10,'SC',20,10,1,np.random.default_rng(0))['status']=='reserve_exceeds_budget'


def test_rejection_limit(monkeypatch):
    monkeypatch.setattr(p.fr,'sample_nasa_log_am',lambda lc,kind,rng: np.full(len(lc),-9.))
    r=p.close_parent(10,'SC',5,0,1,np.random.default_rng(0),3)
    assert r=={'status':'medium_rejection_limit','attempts':3}


def test_variants_keep_same_medium_draws_and_failures():
    r=p.run_case(p.CASES[0],10)
    v=r['variants']
    assert all(x['success_events']+x['failed_events']==10 for x in v)
    assert all(x['medium_mass_kg_given_success']==v[0]['medium_mass_kg_given_success'] for x in v)
    assert all(x['max_parent_mass_error_kg']<1e-9 for x in v)
    assert r==p.run_case(p.CASES[0],10)
