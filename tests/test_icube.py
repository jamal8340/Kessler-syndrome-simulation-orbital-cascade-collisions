import numpy as np
import pytest
from kessler_sim.cascade import (CubeConfig, CascadeSampler, DAY, check_args,
    build_parser, sample_pairs, sphere_intensity, sphere_pairs, run_batch)
from kessler_sim import orbits, Simulation
from kessler_sim.state import ObjectTable


def test_exact_neighbours_against_all_pairs():
    rng = np.random.default_rng(411)
    r = rng.uniform(-5., 5., (150, 3))
    r[1] = r[0]
    ids = rng.permutation(np.arange(len(r)))
    i, j = sphere_pairs(ids, r, 2.)
    a, b = np.triu_indices(len(r), 1)
    keep = np.linalg.norm(r[a]-r[b], axis=1) <= 2.
    expected = {tuple(sorted((ids[x], ids[y]))) for x,y in zip(a[keep],b[keep])}
    actual = list(zip(ids[i], ids[j]))
    assert actual == sorted(expected)


def test_sphere_volume_and_boundary():
    assert sphere_intensity(10.,1.,2.,DAY,5.) == pytest.approx(
        10.*np.pi*.003**2*DAY/(4.*np.pi*5.**3/3.))
    i,j = sphere_pairs([3,1,2], [[-1.,0,0],[1.,0,0],[1.,2.00001,0]],2.)
    assert list(zip(i,j)) == [(1,0)]


def test_sphere_seeded_grid_and_row_invariance():
    ids = np.array([4,1,3,2]); r = np.array([[-.1,0,0],[.1,0,0],[0,1,0],[0,0,1.]])
    v = np.arange(4.)[:,None]*np.array([[1.,0,0]])
    radii = np.full(4,100.); parents = np.full(4,-1)
    results = []
    for width, grid, perm in [(1.,'fixed',np.arange(4)),(20.,'random',np.arange(4)[::-1]),(5.,'fixed',[2,0,1,3])]:
        cfg = CubeConfig(cube_km=width,grid=grid,encounter_radius_km=2.,probability='poisson')
        results.append(sample_pairs(ids[perm],r[perm],v[perm],radii[perm],parents[perm],cfg,np.random.default_rng(99)))
    for a in results:
        assert a.candidate_count == 6
        assert a.expected_intensity == results[0].expected_intensity
        assert a.expected_collisions == results[0].expected_collisions
        assert a.pair_intensities == results[0].pair_intensities
        np.testing.assert_array_equal(a.pairs,results[0].pairs)


def test_radial_screen_only_controlled_and_failure_reenables():
    args = ([1,2], [[7000.,0,0],[7002.,0,0]], [[0,7.,0],[0,-7.,0]], [1.,1.], [-1,-1])
    ranges = [[6999.9,7000.1],[7001.9,7002.1]]
    cfg = CubeConfig(encounter_radius_km=5.,controlled_geometry_margin_km=1.)
    a = sample_pairs(*args,cfg,np.random.default_rng(1),intact_active=[True,True],radial_ranges_km=ranges)
    assert a.geometry_excluded_count == 1 and a.candidate_count == 0
    b = sample_pairs(*args,cfg,np.random.default_rng(1),intact_active=[True,False],radial_ranges_km=ranges)
    assert b.geometry_excluded_count == 0 and b.candidate_count == 1
    c = sample_pairs(*args,CubeConfig(encounter_radius_km=5.,controlled_geometry_margin_km=2.),np.random.default_rng(1),intact_active=[True,True],radial_ranges_km=ranges)
    assert c.geometry_excluded_count == 0 and c.candidate_count == 1


def test_siblings_avoidance_and_poisson():
    args = ([1,2],[[0.,0,0],[1.,0,0]],[[1.,0,0],[-1.,0,0]],[1.,1.],[7,7])
    cfg = CubeConfig(encounter_radius_km=5.,active_pair_avoidance=.9,probability='poisson')
    def go(ages, active):
        return sample_pairs(*args,cfg,np.random.default_rng(1),ages_s=ages,intact_active=active)
    assert go([DAY-1,DAY],[True,True]).sibling_excluded_count == 1
    a = go([DAY,DAY],[True,True]); b = go([DAY,DAY],[True,False])
    assert a.expected_intensity == pytest.approx(.1*b.expected_intensity)
    assert a.expected_collisions == pytest.approx(-np.expm1(-a.expected_intensity))


@pytest.mark.parametrize('kwargs',[{'encounter_radius_km':0.},{'encounter_radius_km':float('nan')},
    {'controlled_geometry_margin_km':0.},{'encounter_radius_km':5.,'controlled_geometry_margin_km':-1.}])
def test_invalid_config(kwargs):
    with pytest.raises(ValueError): CubeConfig(**kwargs)


def test_missing_or_invalid_radial_geometry():
    cfg = CubeConfig(encounter_radius_km=5.,controlled_geometry_margin_km=0.)
    args = ([1,2],[[0.,0,0],[1.,0,0]],[[1.,0,0],[-1.,0,0]],[1.,1.],[-1,-1],cfg,np.random.default_rng(1))
    for ranges in [None,[[7001.,7000.],[7002.,7003.]]]:
        with pytest.raises(ValueError): sample_pairs(*args,intact_active=[True,True],radial_ranges_km=ranges)
    with pytest.raises(ValueError): sample_pairs(*args,radial_ranges_km=[[1.,2.],[1.,2.]])


def test_empty_and_cli_and_engine_report():
    cfg,_,_ = check_args(build_parser().parse_args(['--encounter-radius-km','5','--controlled-geometry-margin-km','1','--step-s','3600','--probability','poisson']))
    assert cfg.encounter_radius_km == 5. and cfg.controlled_geometry_margin_km == 1.
    s = sample_pairs([],np.empty((0,3)),np.empty((0,3)),[],[],cfg,np.random.default_rng(2),intact_active=[],radial_ranges_km=np.empty((0,2)))
    assert s.pairs.shape == (0,2) and s.expected_intensity == 0.
    tb=ObjectTable()
    r=np.array([[7100.,0,0],[7100.,0,0]])
    v=np.array([[0,7.5,0],[0,-7.5,0]])
    el,bound=orbits.state_to_elements(r,v); assert bound.all()
    tb.add([1,2],['a','b'],'debris',100.,10000.,el,0.)
    sim=Simulation(tb)
    # Use a large cross-section to force a deterministic test event.
    report=run_batch(sim,CubeConfig(encounter_radius_km=1.,step_s=.01,
                      sampling='endpoint',max_fragments=40),.01,progress_every_days=0)
    assert report['encounter_kernel']=='sphere' and report['geometry_excluded_pairs']==0
    assert report['secondary_collisions']==1
    assert report['events'][0]['encounter_kernel']=='sphere'


def test_mutual_node_geometry_distinguishes_overlapping_radial_ranges():
    from kessler_sim.cascade import controlled_geometry_exclusion
    # Equal a,e => exactly overlapping radial ranges. Pericentre directions
    # differ by 90 degrees at the common node line, so the ellipses miss.
    el=orbits.Elements(np.full(2,7000.),np.full(2,.0001),np.array([.3,1.3]),
                      np.zeros(2),np.array([0.,np.pi/2]),np.array([0.,-np.pi/2]))
    r,v=orbits.elements_to_state(el,0.)
    def screen(el,margin):
        r,v=orbits.elements_to_state(el,0.)
        return controlled_geometry_exclusion(np.array([0]),np.array([1]),np.ones(2,bool),r,v,
            orbits.perigee_radius(el),orbits.apogee_radius(el),np.ones(2),margin)[0]
    assert screen(el,.1)
    assert not screen(el,1.)
    el.argp[:]=0. # both mutual nodes intersect
    assert not screen(el,0.)
    el.argp[1]=np.pi/2;el.i[:]=.3 # coplanar crossing; do not screen
    assert not screen(el,0.)


def test_geometry_never_rejects_an_actual_nearby_pair():
    from kessler_sim.cascade import controlled_geometry_exclusion
    # At t=0 every pair shares exactly the +x point, across random inclinations
    # and eccentricities; choose a from the common pericentre.
    rng=np.random.default_rng(411)
    e=rng.uniform(0.,.25,200)
    el=orbits.Elements(7000./(1.-e),e,rng.uniform(0.,np.pi,200),
                      np.zeros(200),np.zeros(200),np.zeros(200))
    r,v=orbits.elements_to_state(el,0.)
    i,j=np.triu_indices(200,1)
    assert not controlled_geometry_exclusion(i,j,np.ones(200,bool),r,v,
        orbits.perigee_radius(el),orbits.apogee_radius(el),np.ones(200),0.).any()


def test_driver_geometry_screen_on_separated_circular_orbits():
    tb=ObjectTable();el=orbits.Elements(np.array([7000.,7002.]),np.zeros(2),
        np.array([.3,1.3]),np.zeros(2),np.zeros(2),np.zeros(2))
    tb.add([1,2],['a','b'],'active',100.,1.,el,0.)
    sim=Simulation(tb)
    cfg=CubeConfig(encounter_radius_km=5.,controlled_geometry_margin_km=.1,
                   step_s=.01,sampling='endpoint')
    sample,events=CascadeSampler(sim,cfg).step(.01)
    assert not events and sample.geometry_excluded_count==1 and sample.candidate_count==0
