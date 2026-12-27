import json
import math
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src/data_pipeline"))
import enrich_gcat as g


def row(oid=1, **kw):
    r = dict(JCAT=f"S{oid:05d}", Satcat=str(oid), Piece="2024-001A", Type="P A", Mass="200", DryMass="150", Length="2", Diameter="1", Span="2", Shape="Box", MassFlag="?", DryFlag="")
    r.update(kw)
    return r


def obj(oid=1, label="active_payload", **kw):
    r = dict(norad_id=oid, object_class=label, object_type="payload_unknown", object_id="2024-001A", mass_kg=500., area_m2=math.pi*2.25, radius_m=1.5, am_m2_per_kg=0.014, param_source="default", category="active" if label=="active_payload" else "debris", maneuverable=label=="active_payload", mean_elements=[7000.,0.,0.,0.,0.,0.,0.])
    r.update(kw)
    return r


def snap(*objects):
    return {"schema_version":1, "epoch_jd":2461405.4, "objects":list(objects), "report": {"rocket_bodies": {"total_mass_kg":0}}}


def write(path, rows):
    keys=list(rows[0]); path.write_text("#"+"\t".join(keys)+"\n# Updated test\n"+"\n".join("\t".join(r[k] for k in keys) for r in rows)+"\n", encoding="utf-8")
    return path


def test_read_six_digit_duplicate_and_comments(tmp_path):
    a=write(tmp_path/'a.tsv',[row(100123),row(2),row(3,JCAT='A00003')]); b=write(tmp_path/'b.tsv',[row(2,Mass='300')])
    rec, amb=g.read_gcat([a,b]); assert set(rec)=={100123} and amb=={2}


def test_active_passive_and_fitted_am():
    active=obj(); passive=obj(2,'inactive_payload',param_source='default+passive_decay_fit',am_m2_per_kg=.03)
    s=g.enrich(snap(active,passive),{1:row(),2:row(2)})
    assert active['mass_kg']==200 and passive['mass_kg']==150
    assert active['area_m2']==2.5 and active['am_m2_per_kg']==pytest.approx(2.5/200)
    assert passive['am_m2_per_kg']==.03 and not passive['maneuverable']
    assert active['mean_elements']==[7000.,0.,0.,0.,0.,0.,0.] and active['maneuverable']
    assert s['report']['gcat_enrichment']['counts']['enriched']==2
    assert s['report']['gcat_enrichment']['counts']['mass_flag_estimated']==1
    assert json.dumps(s,allow_nan=False)


def test_appendages_keep_existing_geometry():
    a=obj(); g.enrich(snap(a),{1:row(Span='10',Shape='Box + 2 pan')})
    assert a['mass_kg']==200 and a['radius_m']==1.5
    assert a['am_m2_per_kg']==pytest.approx(math.pi*2.25/200)
    assert a['gcat_metadata']['area_method'] is None


@pytest.mark.parametrize('changes', [dict(Type='R2'),dict(Piece='2024-002A'),dict(Mass='0',DryMass='-'),dict(Mass='100',DryMass='200')])
def test_invalid_or_conflicting_match(changes):
    a=obj(); s=g.enrich(snap(a),{1:row(**changes)})
    assert a['mass_kg']==500 and s['report']['gcat_enrichment']['remaining_default_payload_mass']==1


def test_only_fallback_intact_and_rocket_dry_mass():
    known=obj(1,object_type='starlink_v2_mini'); debris=obj(2,'debris',object_type='debris'); rocket=obj(3,'rocket_body',object_type='rocket_body_unknown',category='rocket_body',maneuverable=False)
    s=g.enrich(snap(known,debris,rocket),{i:row(i,Type='R2' if i==3 else 'P') for i in [1,2,3]})
    assert known['mass_kg']==debris['mass_kg']==500 and rocket['mass_kg']==150
    assert s['report']['rocket_bodies']['total_mass_kg']==150
    with pytest.raises(ValueError): g.enrich(s,{})


def test_bad_header(tmp_path):
    p=tmp_path/'bad.tsv'; p.write_text('foo\tbar\n');
    with pytest.raises(ValueError,match='missing GCAT'): g.read_gcat([p])
