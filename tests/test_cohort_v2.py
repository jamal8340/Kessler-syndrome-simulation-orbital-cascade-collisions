from argparse import Namespace
from pathlib import Path
import sys

import numpy as np
import pytest

from collision_physics import fragmentation as fr
from kessler_sim import BreakupConfig, drag, fast_drag, orbits
from kessler_sim.study import study_paths, V2, SCENARIO
from test_sim_engine import make_sim, T_HIT

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'tools'))
import cohort_orbits as co
import cohort_score as cs


@pytest.mark.parametrize('first,second', [('unknown', 'unknown'), ('unknown', 'RB'), ('SC', 'unknown')])
def test_parent_budgets_and_order(first, second):
    a = fr.Body(900., 1.5, (7.,0.,0.), first)
    b = fr.Body(100., .25, (-4.,0.,0.), second)
    def run(x,y):
        return fr.simulate_collision(x,y,seed=5,am_model='parental_v2')
    r,q = run(a,b), run(b,a)
    np.testing.assert_array_equal(r.fragment_parent_index, 1-q.fragment_parent_index)
    np.testing.assert_array_equal(r.velocity_kms, q.velocity_kms)
    assert r.am_model_effective == 'parental_v2'
    for i, body in enumerate((a,b)):
        idx = r.fragment_parent_index == i
        assert idx.any()
        assert r.mass_kg[idx].sum() <= body.mass_kg + 1e-9
        assert r.lc_m[idx].max() <= 2*body.radius_m
    np.testing.assert_allclose(r.am_m2_per_kg*r.mass_kg, fr.average_cross_section_area_m2(r.lc_m))


def test_below_threshold_parent_and_local_fallback(monkeypatch):
    a = fr.Body(100., .7, (7.,0.,0.), 'SC')
    b = fr.Body(1., .04, (-4.,0.,0.))
    monkeypatch.setattr(fr, 'sample_nasa_log_am', lambda sizes, typ, rng: np.full(len(sizes),-1.))
    r = fr.simulate_collision(a,b,am_model='parental_v2',seed=70)
    assert r.catastrophic and r.n_fragments
    assert (r.fragment_parent_index == 0).all()
    np.testing.assert_allclose(r.am_m2_per_kg, .1)
    assert r.remnant_mass_kg >= 1.-1e-9


def test_secondary_unknown_and_proxy_caps():
    sim = make_sim(am_model='parental_v2', track_residual_remnants=True, max_proxy_fraction=.15)
    sim.table.am_parent_type[:] = 'RB'
    e = sim.trigger_breakup(1,2,T_HIT)
    d = e.delta_v_diagnostics['residual_remnants']
    assert len(d['retained_ids']) == 2
    assert any(p['unresolved_excess_kg'] > 0 for p in d['parents'])
    other = sim.trigger_breakup(*d['retained_ids'], T_HIT+60.)
    assert other.delta_v_diagnostics['am_parent_types'] == ['unknown', 'unknown']
    for ev in (e,other):
        assert ev.catastrophic and ev.delta_v_diagnostics['am_model_effective'] == 'parental_v2'
        assert ev.tracked_mass_kg + ev.untracked_mass_kg + ev.lost_mass_kg == pytest.approx(ev.mass_a_kg+ev.mass_b_kg)
        assert ev.cm_energy_after_j <= ev.cm_energy_before_j * (1+1e-10)
        assert ev.cm_momentum_error_kg_kms < 1e-8
        for parent,m in zip(ev.delta_v_diagnostics['residual_remnants']['parents'],(ev.mass_a_kg,ev.mass_b_kg)):
            assert parent['promoted_mass_kg'] <= .15*m
            assert sum(parent[k] for k in ('promoted_mass_kg','unresolved_excess_kg','small_reserve_kg')) == pytest.approx(parent['residual_before_kg'])


def test_separate_study_results():
    assert study_paths(Namespace(v2=False,out=None)) == (SCENARIO,Path('results/nine'))
    assert study_paths(Namespace(v2=True,out=None)) == (V2,Path('results/nine_v2'))
    with pytest.raises(ValueError):
        study_paths(Namespace(v2=True,out=Path('results/nine')))
    with pytest.raises(ValueError):
        BreakupConfig(max_proxy_fraction=1.2)


def test_no_future_flux_in_cycle(monkeypatch):
    jd, obs = drag.observed_table()
    _, original = co.solar(True)
    changed = obs.copy()
    changed[jd+40 >= co.EPOCH+co.DATES[cs.ORIGIN]/co.DAY] = 200.
    monkeypatch.setattr(drag, 'observed_table', lambda: (jd, changed))
    np.testing.assert_array_equal(co.solar(True)[1], original)


def test_survivor_conditioning_and_loss_metrics():
    d = np.full((2,len(co.GRID)), 8.)
    d[0,1:] = 0.
    d[1,:] = 2.
    np.testing.assert_allclose(cs.conditional(d, [1.,3.,9.], [-1.,.5]), [2,1,0])
    scores = cs.score(np.array([10,8,7]), np.array([10,10,7]))
    assert scores['mae_losses']==2 and scores['mae_stock']==1


@pytest.mark.skipif(not fast_drag.LIBRARY.exists(), reason='optional native integrator')
def test_observed_reentry_matches_reference():
    start = co.seconds('2013-01-01')
    cfg = drag.DragConfig(solar_cycle='observed', epoch_jd=co.EPOCH, max_step_s=30*co.DAY)
    axis, ecc = orbits.R_MEAN+510, .003
    zero = np.zeros(1)
    el = orbits.Elements(np.array([axis]),np.array([ecc]),zero,zero,zero,zero)
    t = start
    for _ in range(500):
        seg = drag.plan_segments(el, t, np.array([.04]), cfg)
        t = seg[0,drag.END]
        el = drag.segment_elements(seg,t)
        if el.a[0]*(1-el.e[0]) < orbits.R_MEAN+150+1e-8:
            break
    assert t < co.DATES[-1]
    assert co.propagate(start, axis, ecc, .04, False).item() == pytest.approx(t, abs=.05)
