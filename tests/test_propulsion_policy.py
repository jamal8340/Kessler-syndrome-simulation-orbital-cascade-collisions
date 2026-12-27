"""Sensitivity endpoints for unverified propulsion, no external catalogue needed."""
import json
from copy import deepcopy

import numpy as np
import pytest
from kessler_sim.full_catalogue import load_full_catalogue, maneuverability_flags
from kessler_sim import scenario


def row(oid, kind="payload_unknown", cls="active_payload", category="active", maneuverable=True):
    return dict(norad_id=oid, name=f"TEST {oid}", object_type=kind, object_class=cls,
                category=category, maneuverable=maneuverable, mass_kg=300., radius_m=1.,
                am_m2_per_kg=.02, mean_elements=[7000., .001, .5, .1, .2, .3, 0.])


def rows():
    return [row(100123), row(2, "starlink_v2_mini"), row(3, "hst", maneuverable=False),
            row(4, cls="inactive_payload", category="debris", maneuverable=False),
            row(5, cls="unknown_status_payload", category="debris", maneuverable=False),
            row(6, "rocket_body_unknown", "rocket_body", "rocket_body", False)]


@pytest.mark.parametrize("policy,expected", [("assumed", [True, True, False, False, False, False]),
                                            ("passive", [False, True, False, False, False, False])])
def test_flags_only_unknown_active(policy, expected):
    objects = rows()
    objects[0]["gcat_metadata"] = {"mass_field": "Mass"}
    original = deepcopy(objects)
    assert maneuverability_flags(objects, policy) == expected
    assert objects == original


def test_invalid_policy():
    with pytest.raises(ValueError, match="unknown_propulsion"):
        maneuverability_flags(rows(), "invalid")


def test_loader_preserves_objects(tmp_path):
    path = tmp_path / "snapshot.json"
    path.write_text(json.dumps({"schema_version": 1, "epoch_jd": 2461405., "objects": rows()}))
    a, ja, ra = load_full_catalogue(path)
    b, jb, rb = load_full_catalogue(path, unknown_propulsion="passive")
    assert ja == jb and ra.loaded == rb.loaded == 6
    assert set(a.ids[a.controlled(0.)]) == {100123, 2}
    assert set(b.ids[b.controlled(0.)]) == {2}
    for key in ("ids", "category", "mass_kg", "radius_m", "am_m2_per_kg"):
        np.testing.assert_array_equal(getattr(a, key), getattr(b, key))
    for key in ("a", "e", "i", "raan", "argp", "m", "ndot"):
        np.testing.assert_array_equal(getattr(a.elements, key), getattr(b.elements, key))


def test_scenario_passes_policy(monkeypatch, tmp_path):
    import kessler_sim.full_catalogue as full
    path = tmp_path / "snapshot.json"
    path.write_text(json.dumps({"schema_version": 1, "epoch_jd": 2461405., "objects": rows()}))
    original = full.load_full_catalogue
    monkeypatch.setattr(full, "load_full_catalogue", lambda **kw: original(path, **kw))
    base = scenario.load_scenario("catalogue_full")
    variant = scenario.load_scenario("catalogue_full_conservative")
    assert base.table.controlled(0.).sum() == 2
    assert variant.table.controlled(0.).sum() == 1
    assert variant.name == "catalogue_full_conservative"
