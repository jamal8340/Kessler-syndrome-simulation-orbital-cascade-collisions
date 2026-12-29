import json
import numpy as np
import pytest
from kessler_sim import load_scenario
from kessler_sim.state import catalogue_am_parent_type
from test_sim_engine import make_sim,T_HIT


@pytest.mark.parametrize('obj,expected', [({'object_class':'inactive_payload','category':'debris'},'SC'),({'object_class':'unknown_status_payload','category':'debris'},'SC'),({'object_class':'rocket_body'},'RB'),({'object_class':'debris','category':'debris'},'unknown'),({'category':'active'},'unknown'),({'category':'rocket_body'},'RB')])
def test_catalogue_type_mapping(obj,expected):
    assert catalogue_am_parent_type(obj) == expected


def test_engine_preserves_assigned_owner_and_reservoir(monkeypatch):
    from collision_physics import fragmentation as fr
    sim=make_sim(am_model='parental')
    sim.table.am_parent_type[:]=['SC','RB']
    captured={}
    original=fr.simulate_collision
    def record(*a,**kw):
        r=original(*a,**kw)
        captured['lc']=r.lc_m.copy(); captured['owner']=r.fragment_parent_index.copy(); captured['mass']=r.mass_kg.copy()
        return r
    monkeypatch.setattr(fr,'simulate_collision',record)
    ev=sim.trigger_breakup(1,2,T_HIT)
    assert ev.catastrophic
    assert ev.delta_v_diagnostics['am_model_effective']=='parental'
    assert ev.assignment_untracked_count == 0
    for side,pid in enumerate([1,2]):
        sel=captured['owner']==side
        assert ev.untracked_parent_mass_kg[side]+captured['mass'][sel].sum()==pytest.approx([ev.mass_a_kg,ev.mass_b_kg][side])
        for lc in ev.fragment_lc_m[ev.fragment_origin_ids==pid]:
            assert np.any(captured['lc'][sel]==lc)
    assert ev.cm_energy_after_j<=ev.cm_energy_before_j*(1+1e-12)
    assert ev.cm_momentum_error_kg_kms < 1e-8
    assert ev.tracked_mass_kg+ev.lost_mass_kg+ev.untracked_mass_kg==pytest.approx(ev.mass_a_kg+ev.mass_b_kg)
    assert not ev.delta_v_diagnostics['hypervelocity_cap_violation']
    assert all(sim.table.am_parent_type[sim.table.row(i)]=='unknown' for i in ev.fragment_ids)


def test_scenario_metadata_and_remove_rows(tmp_path):
    spec={'epoch_utc':'2009-02-10T16:46:00Z','am_model':'parental','objects':[]}
    for oid,kind in [(1,'SC'),(2,'RB')]:
        spec['objects'].append(dict(id=oid,name=str(oid),category='debris',am_parent_type=kind,mass_kg=10,radius_m=1,elements=dict(a_km=7200,i_deg=55)))
    p=tmp_path/'parental.json';p.write_text(json.dumps(spec))
    sim=load_scenario(p)
    assert sim.config.am_model=='parental'
    assert sim.table.am_parent_type.tolist()==['SC','RB']
    sim.table.remove_rows([0])
    assert sim.table.am_parent_type.tolist()==['RB']


def test_full_catalogue_preserves_type_without_using_category_as_payload(tmp_path):
    from kessler_sim.full_catalogue import load_full_catalogue
    rows=[]
    for oid,kind in [(1,'inactive_payload'),(2,'debris'),(3,'rocket_body')]:
        rows.append(dict(norad_id=oid,name=str(oid),object_class=kind,category='rocket_body' if oid==3 else 'debris',mass_kg=10,radius_m=1,am_m2_per_kg=.1,maneuverable=False,mean_elements=[7200.,0.,.9,0.,0.,0.,0.]))
    p=tmp_path/'full.json'; p.write_text(json.dumps(dict(schema_version=1,epoch_jd=2460000.,objects=rows)))
    table,_,_=load_full_catalogue(p)
    assert table.am_parent_type.tolist()==['SC','unknown','RB']
    assert table.category.tolist()==['debris','debris','rocket_body']
