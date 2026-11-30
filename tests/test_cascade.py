import numpy as np
import pytest
from kessler_sim.cascade import CubeConfig, CascadeSampler, collision_probability, collision_intensity, sample_pairs, run_batch, main, DAY
from kessler_sim import Simulation, orbits
from kessler_sim.state import ObjectTable


def test_formula_real_radii():
    assert collision_probability(10, 1, 2, 86400, 10) == pytest.approx(10*np.pi*.003**2*86400/1000)
    assert collision_probability(0, 1, 2, 86400, 10) == 0
    assert collision_probability(10, 1000, 1000, 86400, 1) == 1
    with pytest.raises(ValueError):
        collision_probability(10, -1, 2, 86400, 10)


def sample(ids, r, v, radii, parents, seed=1, config=CubeConfig(grid="fixed")):
    return sample_pairs(ids, r, v, radii, parents, config, np.random.default_rng(seed))


def test_cells_and_siblings():
    ids = [1, 2, 3, 4]
    r = [[-.1,0,0],[-.2,0,0],[.1,0,0],[.2,0,0]]
    v = [[1,0,0],[-1,0,0],[1,0,0],[-1,0,0]]
    a = sample(ids,r,v,[1]*4,[0,0,-1,-1])
    assert a.candidate_count == 1
    assert a.expected_collisions == pytest.approx(collision_probability(2,1,1,86400,10))
    b = sample(ids,r,v,[1]*4,[0,0,-1,-1],config=CubeConfig(exclude_siblings=False, grid="fixed"))
    assert b.candidate_count == 2


def test_repeatability_and_conflicts():
    ids = np.array([8, 2, 4, 6]); r = np.zeros((4,3)); v = np.arange(4)[:,None]*np.array([[1,0,0]])
    radius = np.full(4, 1000.); parents = np.full(4,-1)
    a = sample(ids,r,v,radius,parents)
    b = sample(ids[::-1],r[::-1],v[::-1],radius[::-1],parents[::-1])
    assert a.candidate_count == a.saturated_count == 6
    np.testing.assert_array_equal(a.pairs,b.pairs)
    assert len(a.pairs) == 2 and len(np.unique(a.pairs)) == 4


def test_empty_and_invalid():
    assert sample([],np.empty((0,3)),np.empty((0,3)),[],[]).pairs.shape == (0,2)
    with pytest.raises(ValueError):
        CubeConfig(cube_km=0)
    with pytest.raises(ValueError):
        sample([1,1],np.zeros((2,3)),np.zeros((2,3)),[1,1],[-1,-1])


def make_sim():
    tb = ObjectTable()
    r = np.array([[7100.5,.5,.5],[7100.5,.5,.5]])
    v = np.array([[0,7.5,0],[0,-7.5,0]])
    el, bound = orbits.state_to_elements(r,v)
    assert bound.all()
    tb.add([1,2],['a','b'],'debris',100.,1.,el,0.)
    return Simulation(tb)


def test_driver_breakup_and_drag():
    # Deliberately tiny step and large test cross sections force a statistical hit;
    # production radii remain the catalogue values.
    results=[]
    for _ in range(2):
        sim=make_sim(); sim.table.radius_m[:]=10000; sim.table.am_m2_per_kg[:]=.001
        sim.enable_drag()
        sampler=CascadeSampler(sim,CubeConfig(cube_km=1,step_s=.001,seed=5, sampling="endpoint", grid="fixed"))
        s, ev=sampler.step(.001)
        assert len(ev) == 1
        assert not sim.table.is_alive(sim.table.row(1), .001)
        assert sim.drag_time == .001
        with pytest.raises(ValueError): sampler.step(.001)
        results.append((s.pairs.tolist(),[(x.id_a,x.id_b,x.seed) for x in ev]))
    assert results[0] == results[1]


def test_seeded_unsaturated_draw_and_real_units():
    # A 10 m/s relative velocity, 1 m radii and 10 km cube.
    cfg = CubeConfig(cube_km=10, step_s=86400, grid="fixed")
    r = [[1,1,1],[2,1,1]]; v = [[0,0,0],[.01,0,0]]
    p = collision_probability(.01,1,1,86400,10)
    a = sample([1,2],r,v,[1,1],[-1,-1],seed=10,config=cfg)
    assert 0 < p < 1 and a.expected_collisions == pytest.approx(p)
    rng = np.random.default_rng(10)
    assert len(a.pairs) == int(rng.random() < p)
    # Changing seed changes nontrivial Bernoulli draws in a controlled case.
    cfg = CubeConfig(cube_km=1, step_s=86400, grid="fixed")
    v = [[0,0,0],[.5,0,0]]; r = [[.1,0,0],[.2,0,0]]
    counts = {len(sample([1,2],r,v,[1,1],[-1,-1],seed=s,config=cfg).pairs) for s in range(20)}
    assert counts == {0,1}


def test_poisson_and_saturation():
    lam = collision_intensity(10, 1, 2, DAY, 10)
    assert collision_probability(10,1,2,DAY,10,model='poisson') == pytest.approx(-np.expm1(-lam))
    assert collision_probability(1,1000,1000,1,1,model='poisson') < 1
    with pytest.raises(ValueError): collision_probability(1,1,1,1,1,model='bad')


def test_grid_translation_boundary():
    cfg = CubeConfig(grid='fixed')
    args = ([1,2], [[-.1,0,0],[.1,0,0]], [[1,0,0],[-1,0,0]], [1,1], [-1,-1], cfg)
    assert sample_pairs(*args, np.random.default_rng(2)).candidate_count == 0
    assert sample_pairs(*args, np.random.default_rng(2), grid_offset_km=[.5,.5,.5]).candidate_count == 1


def test_random_grid_statistical_boundary_frequency():
    # In one dimension two objects separated by L/2 share a uniformly shifted
    # cube with probability 1/2. Other coordinates are identical.
    rng = np.random.default_rng(18)
    cfg = CubeConfig(cube_km=10, grid='random')
    counts = [sample_pairs([1,2], [[0,0,0],[5,0,0]], [[0,0,0],[1,0,0]],
                           [1,1], [-1,-1], cfg, rng).candidate_count for _ in range(2000)]
    assert np.mean(counts) == pytest.approx(.5, abs=.04)


def test_sibling_cooldown_boundary():
    cfg = CubeConfig(grid='fixed', sibling_cooldown_s=DAY)
    args = ([1,2], [[1,1,1],[2,1,1]], [[0,0,0],[1,0,0]], [1,1], [7,7], cfg)
    young = sample_pairs(*args,np.random.default_rng(1),ages_s=[DAY-1,DAY])
    old = sample_pairs(*args,np.random.default_rng(1),ages_s=[DAY,DAY])
    assert young.candidate_count == 0 and young.sibling_excluded_count == 1
    assert old.candidate_count == 1 and old.sibling_excluded_count == 0


def test_random_time_and_drag_chronology():
    out = []
    for _ in range(2):
        sim = make_sim(); sim.table.radius_m[:]=10000; sim.table.am_m2_per_kg[:]=.001
        sim.enable_drag()
        cfg = CubeConfig(cube_km=1, step_s=.001, seed=5, grid='fixed', min_fragment_size_m=.5, max_fragments=40)
        sampler = CascadeSampler(sim,cfg)
        sample, events = sampler.step(.001)
        assert len(events) == 1 and 0 < events[0].t < .001
        assert sim.drag_time == sampler.time == .001
        assert events[0].l_min_m >= .5 and events[0].n_expected <= 41
        assert len(sample.pair_intensities) == 1
        assert sim.table.is_alive(sim.table.row(1), 0.)
        assert not sim.table.is_alive(sim.table.row(1), .001)
        out.append((events[0].t, events[0].seed, events[0].fragment_ids.tolist()))
    assert out[0] == out[1]


def test_stratified_random_time_and_partial_step():
    sim = Simulation(ObjectTable())
    s = CascadeSampler(sim, CubeConfig(step_s=10, seed=9))
    times = []
    for end in range(10,1001,10):
        s.step(end)
        assert end-10 < s.last_sample_time <= end
        times.append((s.last_sample_time-(end-10))/10)
    assert .4 < np.mean(times) < .6
    s.step(1003.)
    assert 1000 < s.last_sample_time <= 1003


def test_batch_reporting_limit_and_partial_tick():
    sim = make_sim(); sim.enable_drag()
    cfg = CubeConfig(step_s=10, grid='fixed')
    r = run_batch(sim,cfg,23.,record_every_days=10/DAY,progress_every_days=0)
    assert r['completed'] and r['ticks'] == 3 and r['end_s'] == 23
    assert [x['t'] for x in r['history']] == [0,10,20,23]
    assert r['drawn_collisions'] == r['secondary_collisions'] + r['conflict_rejections']
    sim = make_sim(); sim.enable_drag()
    r = run_batch(sim,cfg,23.,max_objects=2)
    assert r['status'] == 'max_objects' and not r['completed'] and r['ticks'] == 0
    assert r['final_alive'] == 2 and r['requested_end_s'] == 23


def test_report_event_metadata():
    sim = make_sim(); sim.table.radius_m[:]=10000; sim.table.am_m2_per_kg[:]=.001
    sim.enable_drag()
    cfg = CubeConfig(cube_km=1,step_s=.001,grid='fixed',max_fragments=40)
    r = run_batch(sim,cfg,.001)
    assert r['secondary_collisions'] == 1
    ev, = r['events']
    assert ev['origin'] == 'statistical_cube' and ev['cube_probability'] == 1
    assert ev['cube_intensity'] >= 1 and ev['separation_km'] >= 0


def test_cli_json_and_progress(tmp_path, capsys, monkeypatch):
    import json
    monkeypatch.setattr(Simulation, 'from_catalogue', classmethod(lambda cls: make_sim()))
    output = tmp_path/'nested'/'report.json'
    assert main(['--years','0.000001','--step-s','10','--output',str(output), '--progress-every-days','0.00001']) == 0
    printed = capsys.readouterr()
    r = json.loads(output.read_text())
    assert json.loads(printed.out)['completed'] and 'day ' in printed.err
    assert r['history'] and r['scenario'] == 'catalogue' and r['end_s'] == pytest.approx(.000001*365.25*DAY)
    assert main(['--years','1','--max-catalogue','1','--output',str(output)]) == 2
    assert json.loads(output.read_text())['status'] == 'max_catalogue'


@pytest.mark.parametrize('kwargs',[{'sibling_cooldown_s':-1},{'min_fragment_size_m':0},{'max_fragments':100000},{'sampling':'bad'},{'grid':'bad'},{'probability':'bad'}])
def test_config_validation(kwargs):
    with pytest.raises(ValueError): CubeConfig(**kwargs)
