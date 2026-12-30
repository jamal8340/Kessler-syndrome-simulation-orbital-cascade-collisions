import sys
from pathlib import Path
import numpy as np
import pytest
from kessler_sim.cascade import CubeConfig, DAY, YEAR, sample_pairs

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
from audit_cube_geometry import same_cell_pairs, attribution, aggregate_sample, summarise


def test_pairs_match_brute_force():
    rng=np.random.default_rng(42)
    r=rng.uniform(-10,10,(100,3)); off=np.array([.5,1.,2.])
    i,j=same_cell_pairs(r,5.,off)
    cells=np.floor((r+off)/5.)
    expected={(a,b) for a in range(len(r)) for b in range(a+1,len(r)) if np.array_equal(cells[a],cells[b])}
    actual={tuple(sorted((a,b))) for a,b in zip(i,j)}
    assert actual==expected and len(actual)==len(i)


@pytest.mark.parametrize('avoid',[0.,.9])
def test_intensity_and_saturation_agree_with_production(avoid):
    r=np.array([[7000.,0.,0.],[7002.,0.,0.],[7003.,0.,0.],[7050.,0.,0.]])
    v=np.array([[0.,7.,0.],[0.,-7.,0.],[0.,6.,0.],[0.,7.,0.]])
    radius=np.array([5.,5.,1.,1.]); active=np.array([True,True,False,False])
    rp=r[:,0].copy(); ra=rp.copy(); off=np.zeros(3)
    lam,cc,masks=attribution(r,v,radius,active,np.array(['STARLINK','STARLINK','','']),rp,ra,5.,off)
    result=aggregate_sample(lam,cc,masks,avoid)
    s=sample_pairs(np.arange(4),r,v,radius,np.full(4,-1),CubeConfig(cube_km=5.,active_pair_avoidance=avoid),np.random.default_rng(1),grid_offset_km=off,intact_active=active)
    assert result['annualized_intensity']==pytest.approx(s.expected_intensity*YEAR/DAY)
    assert result['step_sensitivity']['86400']['linear']==pytest.approx(s.expected_collisions*YEAR/DAY)
    assert result['step_sensitivity']['86400']['saturated']==s.saturated_count
    b=result['breakdown']; assert b['radially_disjoint']==pytest.approx(result['annualized_intensity'])
    assert sum(b[k] for k in ('controlled_controlled','controlled_passive','passive_passive'))==pytest.approx(result['annualized_intensity'])
    assert b['same_named_constellation']==pytest.approx(b['controlled_controlled'])
    assert result['step_sensitivity']['3600']['saturated']==0
    assert result['step_sensitivity']['3600']['poisson']<=result['annualized_intensity']
    assert summarise([result,result])['annualized_intensity_se']==0.


def test_no_candidates():
    i,j=same_cell_pairs(np.array([[0.,0.,0.],[100.,0.,0.]]),5.,np.zeros(3))
    assert len(i)==len(j)==0
