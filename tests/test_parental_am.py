import numpy as np
import pytest
from collision_physics import fragmentation as fr

A = fr.Body(900., 1.5, (7., 0., 0.), 'SC')
B = fr.Body(560., 1.2, (-4.7, 0., 0.), 'RB')


def test_parent_types_are_sampled_before_mass_filter(monkeypatch):
    seen = []
    def sampler(lc, kind, rng):
        seen.append((kind, len(lc)))
        return np.full(len(lc), -1. if kind == 'SC' else 0.)
    monkeypatch.setattr(fr, 'sample_nasa_log_am', sampler)
    r = fr.simulate_collision(A, B, seed=3, am_model='parental')
    assert r.am_model_effective == 'parental'
    assert seen[0][0] == 'SC' and seen[1][0] == 'RB'
    assert sum(n for _, n in seen) == r.n_expected
    assert set(r.fragment_parent_index) == {0, 1}
    np.testing.assert_array_equal(r.am_m2_per_kg[r.fragment_parent_index == 0], .1)
    np.testing.assert_array_equal(r.am_m2_per_kg[r.fragment_parent_index == 1], 1.)


@pytest.mark.parametrize('kind_a,kind_b', [('SC','RB'),('RB','SC'),('SC','SC'),('RB','RB')])
def test_parental_invariants(kind_a, kind_b):
    a = fr.Body(A.mass_kg, A.radius_m, A.velocity_kms, kind_a)
    b = fr.Body(B.mass_kg, B.radius_m, B.velocity_kms, kind_b)
    for seed in range(50):
        r = fr.simulate_collision(a,b,seed=seed,am_model='parental')
        q = fr.simulate_collision(a,b,seed=seed,am_model='parental')
        np.testing.assert_array_equal(r.fragment_parent_index,q.fragment_parent_index)
        np.testing.assert_array_equal(r.velocity_kms,q.velocity_kms)
        for side,body in enumerate((a,b)):
            assert r.mass_kg[r.fragment_parent_index == side].sum() <= body.mass_kg + 1e-9
        assert r.mass_kg.sum()+r.remnant_mass_kg == pytest.approx(a.mass_kg+b.mass_kg)
        assert r.remnant_mass_kg >= -1e-9
        np.testing.assert_allclose(r.mass_kg*r.am_m2_per_kg,fr.average_cross_section_area_m2(r.lc_m))
        dv = r.velocity_kms-r.v_cm_kms
        assert np.linalg.norm(np.sum(r.mass_kg[:,None]*dv,axis=0)) < 1e-8
        assert r.dv_kinetic_fraction <= 1.+1e-12
        assert np.linalg.norm(dv,axis=1).max(initial=0.) <= r.dv_cap_kms+1e-10
        assert r.dv_cap_applied == (r.dv_count_above_cap_before > 0)


def test_parent_indices_follow_argument_order():
    r = fr.simulate_collision(A,B,seed=12,am_model='parental')
    q = fr.simulate_collision(B,A,seed=12,am_model='parental')
    np.testing.assert_array_equal(r.fragment_parent_index,1-q.fragment_parent_index)
    np.testing.assert_array_equal(r.mass_kg,q.mass_kg)
    np.testing.assert_array_equal(r.velocity_kms,q.velocity_kms)


@pytest.mark.parametrize('projectile,expected', [
    (fr.Body(560.,1.2,(-4.7,0.,0.)), 'legacy_unknown_fallback'),
    (fr.Body(.1,.05,(-3.,0.,0.),'RB'), 'legacy_noncat_fallback')])
def test_fallback_is_explicit_and_legacy_identical(projectile,expected):
    r=fr.simulate_collision(A,projectile,seed=1,am_model='parental')
    q=fr.simulate_collision(A,projectile,seed=1,am_model='legacy')
    assert r.am_model_effective == expected
    assert r.fragment_parent_index is None
    np.testing.assert_array_equal(r.velocity_kms,q.velocity_kms)
    np.testing.assert_array_equal(r.mass_kg,q.mass_kg)


def test_empty_parental_result():
    r=fr.simulate_collision(fr.Body(1.,.04,(7.,0.,0.),'SC'),fr.Body(1.,.04,(-7.,0.,0.),'RB'),seed=2,am_model='parental')
    assert r.am_model_effective == 'parental'
    assert r.fragment_parent_index.shape == (0,)
    assert r.remnant_mass_kg == 2.


def test_cap_count_matches_centered_kicks(monkeypatch):
    def kicks(chi,rng):
        d=np.zeros((len(chi),3)); d[0,0]=100.; return d
    monkeypatch.setattr(fr,'sample_delta_v_kms',kicks)
    r=fr.simulate_collision(A,B,seed=4,am_model='RB')
    d=kicks(r.am_m2_per_kg,None)
    d=fr._mass_centre_delta_v(d,r.mass_kg)
    assert r.dv_count_above_cap_before == np.count_nonzero(np.linalg.norm(d,axis=1)>r.dv_cap_kms)
    assert r.dv_count_above_cap_before > 0
    assert fr.simulate_collision(A,B,seed=4,am_model='RB',hypervelocity_threshold_kms=None).dv_count_above_cap_before == 0
