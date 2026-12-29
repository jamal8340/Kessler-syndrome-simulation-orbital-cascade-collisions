import sys
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
import audit_nasa_am as am

@pytest.mark.parametrize('kind',['SC','RB'])
def test_small_regime(kind):
    w,mu,s=am.components(.001,kind)
    assert w == pytest.approx([1,0,0])
    assert mu[0] == pytest.approx(-.3)
    assert s[0] == pytest.approx(.26665)
    assert am.components(.05,kind)[1][0] == pytest.approx(-.3-1.4*(np.log10(.05)+1.75))

@pytest.mark.parametrize('kind',['SC','RB'])
def test_bridge(kind):
    w,mu,s=am.components(np.array([.08,.095,.11,1.]),kind)
    assert w[:,0] == pytest.approx([1,.5,0,0])
    assert w.sum(axis=1) == pytest.approx(np.ones(4))
    assert np.all(s>0)


def test_large_sc_matches_legacy_and_rb_coefficients():
    lc=np.geomspace(.11,3,200)
    w,mu,s=am.components(lc,'SC')
    old=am.legacy_components(lc)
    for arr,ref in zip((w,mu,s),old):
        np.testing.assert_allclose(arr[:,1:],ref,atol=1e-14)
    w,mu,s=am.components(1.,'RB')
    assert w == pytest.approx([0,.5,.5])
    assert mu[1:] == pytest.approx([-.9,-.9])
    assert s[1:] == pytest.approx([.55,.28-.18/1.1])

@pytest.mark.parametrize('kind',['SC','RB'])
def test_analytic_mass_against_sample(kind):
    lc=np.full(200000,.095)
    chi=am.sample_log_am(lc,kind,np.random.default_rng(8))
    observed=np.mean(am.fr.average_cross_section_area_m2(.095)/10**chi)
    assert observed == pytest.approx(am.mean_mass(.095,am.components(.095,kind)),rel=.025)


def test_mass_integral_convergence():
    for kind in ('legacy','SC','RB'):
        assert am.band_mass(1460,.001,1,kind,20000)==pytest.approx(am.band_mass(1460,.001,1,kind,10000),rel=1e-5)


def test_invalid_inputs():
    for lc in [0,float('nan'),.0001]:
        with pytest.raises(ValueError): am.components(lc,'SC')
    with pytest.raises(ValueError): am.components(.1,'unknown')
