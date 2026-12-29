"""Check the experimental core A/M sampler without orbital dependencies."""
import sys
from pathlib import Path
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from collision_physics import fragmentation as fr

A = fr.Body(900., 1.5, (7., 0., 0.))
B = fr.Body(560., 1.2, (-4.7, 0., 0.))


def test_legacy_default_is_unchanged():
    a = fr.simulate_collision(A, B, seed=8)
    b = fr.simulate_collision(A, B, seed=8, am_model='legacy')
    for key in ('lc_m', 'mass_kg', 'am_m2_per_kg', 'velocity_kms'):
        np.testing.assert_array_equal(getattr(a, key), getattr(b, key))


@pytest.mark.parametrize('kind', ['SC', 'RB'])
def test_production_components_match_audited_reference(kind):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'tools'))
    import audit_nasa_am as ref
    lc = np.geomspace(.001, 3., 500)
    for actual, expected in zip(fr.nasa_am_components(lc, kind), ref.components(lc, kind)):
        np.testing.assert_allclose(actual, expected, atol=1e-14, rtol=0.)
    np.testing.assert_array_equal(fr.sample_nasa_log_am(lc, kind, np.random.default_rng(42)),
                                  ref.sample_log_am(lc, kind, np.random.default_rng(42)))


@pytest.mark.parametrize('model', ['legacy', 'SC', 'RB'])
@pytest.mark.parametrize('projectile', [B, fr.Body(.1, .05, (-3., 0., 0.))])
def test_core_invariants(model, projectile):
    for seed in range(20):
        r = fr.simulate_collision(A, projectile, seed=seed, am_model=model)
        q = fr.simulate_collision(A, projectile, seed=seed, am_model=model)
        np.testing.assert_array_equal(r.velocity_kms, q.velocity_kms)
        assert np.all(r.mass_kg > 0) and np.all(r.am_m2_per_kg > 0)
        np.testing.assert_allclose(r.mass_kg*r.am_m2_per_kg, fr.average_cross_section_area_m2(r.lc_m))
        assert r.remnant_mass_kg >= -1e-9
        assert r.mass_kg.sum() <= r.mass_budget_kg + 1e-9
        assert r.mass_kg.sum()+r.remnant_mass_kg == pytest.approx(A.mass_kg+projectile.mass_kg)
        dv = r.velocity_kms-r.v_cm_kms
        assert np.linalg.norm(np.sum(r.mass_kg[:, None]*dv, axis=0)) < 1e-8
        energy = .5e6*np.sum(r.mass_kg[:, None]*dv**2)
        vrel = np.linalg.norm(np.subtract(A.velocity_kms, projectile.velocity_kms))
        before = .5e6*A.mass_kg*projectile.mass_kg/(A.mass_kg+projectile.mass_kg)*vrel**2
        assert energy <= before*(1+1e-12)
        if r.dv_cap_kms is not None and r.n_fragments:
            assert np.linalg.norm(dv, axis=1).max() <= r.dv_cap_kms + 1e-10


def test_model_selection_changes_actual_samples():
    sc = fr.simulate_collision(A, B, seed=8, am_model='SC')
    rb = fr.simulate_collision(A, B, seed=8, am_model='RB')
    assert not np.array_equal(sc.am_m2_per_kg, rb.am_m2_per_kg)


def test_invalid_model_and_range_rejected():
    with pytest.raises(ValueError):
        fr.simulate_collision(A, B, am_model='unknown')
    with pytest.raises(ValueError):
        fr.simulate_collision(A, B, l_min_m=.0001, am_model='SC')
