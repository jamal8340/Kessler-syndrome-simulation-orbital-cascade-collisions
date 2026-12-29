"""Synthetic GP CSV and SATCAT coverage; no account or external data needed."""
import csv
import json
from datetime import datetime, timezone
from pathlib import Path
import sys

import numpy as np
import pytest
from sgp4.api import Satrec

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src" / "data_pipeline"))
import import_full_catalogue as imp
from kessler_sim.catalogue import datetime_to_jd, mean_elements_at
from kessler_sim.full_catalogue import load_full_catalogue


def gp(oid, kind="PAYLOAD", name="TEST PAYLOAD", epoch="2026-12-27T00:00:00.000000", **changes):
    row = dict(NORAD_CAT_ID=str(oid), OBJECT_TYPE=kind, OBJECT_NAME=name,
               OBJECT_ID="2024-001A", EPOCH=epoch, MEAN_MOTION="15.0", ECCENTRICITY="0.001",
               INCLINATION="53.0", RA_OF_ASC_NODE="10.0", ARG_OF_PERICENTER="20.0",
               MEAN_ANOMALY="30.0", BSTAR="0.00005", MEAN_MOTION_DOT="0.00001",
               MEAN_MOTION_DDOT="0", CLASSIFICATION_TYPE="U", EPHEMERIS_TYPE="0",
               ELEMENT_SET_NO="999", REV_AT_EPOCH="1", CENTER_NAME="EARTH",
               REF_FRAME="TEME", TIME_SYSTEM="UTC", MEAN_ELEMENT_THEORY="SGP4", DECAY_DATE="")
    row.update(changes)
    return row


def meta(oid, kind="PAY", status="+", **changes):
    row = dict(NORAD_CAT_ID=str(oid), OBJECT_TYPE=kind, OPS_STATUS_CODE=status,
               DECAY_DATE="", OBJECT_NAME="", OBJECT_ID="", ORBIT_TYPE="ORB", ORBIT_CENTER="EA")
    row.update(changes)
    return row


def write(path, rows):
    fields = sorted(set().union(*(r.keys() for r in rows)))
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader(); writer.writerows(rows)
    return path


@pytest.mark.parametrize("code", ["+", "P", "B", "S", "X"])
def test_active_status_codes(code):
    assert imp.object_kind(gp(1), meta(1, status=code))[2] == "active_payload"


@pytest.mark.parametrize("code,label", [("-", "inactive_payload"), ("?", "unknown_status_payload"), ("", "unknown_status_payload")])
def test_noncontrolled_status_codes(code, label):
    assert imp.object_kind(gp(1), meta(1, status=code))[2] == label


def test_type_precedence_and_six_digit_propagation():
    assert imp.object_kind(gp(1, "ROCKET BODY"), meta(1))[2] == "rocket_body"
    assert imp.object_kind(gp(1, "UNKNOWN"), meta(1, "DEB"))[2] == "debris"
    a = gp(100123); b = gp(123)
    jd = datetime_to_jd(imp.utc(a["EPOCH"]))
    ea = mean_elements_at(imp.satrec_from_gp(a), jd)
    eb = mean_elements_at(imp.satrec_from_gp(b), jd)
    assert ea is not None and eb is not None
    np.testing.assert_allclose(ea[0], eb[0], rtol=0, atol=0)


def test_reconcile_latest_and_age(tmp_path):
    g = write(tmp_path / "gp.csv", [gp(100123), gp(100123, epoch="2026-12-26T00:00:00"),
              gp(2, epoch="2026-11-01T00:00:00"), gp(3, epoch="2026-12-28T00:00:00")])
    s = write(tmp_path / "satcat.csv", [meta(100123)])
    epoch = datetime(2026, 12, 27, tzinfo=timezone.utc)
    rows, catalog, ep, stats = imp.read_inputs(g, s, epoch)
    assert set(rows) == {100123} and ep == epoch
    assert stats["duplicate_gp"] == stats["stale_epoch"] == stats["future_epoch"] == 1
    assert catalog[100123]["OPS_STATUS_CODE"] == "+"




def test_default_epoch_never_uses_future_gp_records(monkeypatch, tmp_path):
    class FrozenDateTime(datetime):
        @classmethod
        def now(cls, tz=None):
            return cls(2026, 12, 28, 12, 0, 0, tzinfo=tz or timezone.utc)

    monkeypatch.setattr(imp, "datetime", FrozenDateTime)
    g = write(tmp_path / "gp.csv", [
        gp(100123, epoch="2026-12-27T00:00:00.000000"),
        gp(100124, epoch="2026-12-30T21:34:34.000000"),
    ])
    s = write(tmp_path / "satcat.csv", [meta(100123), meta(100124)])

    rows, _, epoch, stats = imp.read_inputs(g, s)

    assert epoch == FrozenDateTime(2026, 12, 28, 12, 0, 0, tzinfo=timezone.utc)
    assert set(rows) == {100123}
    assert stats["future_epoch"] == 1


def test_reject_reserved_id_and_bad_headers(tmp_path):
    g = write(tmp_path / "gp.csv", [gp(1_000_000)])
    s = write(tmp_path / "satcat.csv", [meta(1)])
    with pytest.raises(ValueError, match="synthetic fragment ID"):
        imp.read_inputs(g, s)
    g.write_text("NORAD_CAT_ID,OBJECT_NAME\n1,broken\n", encoding="utf-8")
    with pytest.raises(ValueError, match="CSV headers"):
        imp.read_inputs(g, s)


def test_snapshot_and_real_loader(tmp_path):
    g = write(tmp_path / "gp.csv", [gp(100123, name="STARLINK-TEST"), gp(2, name="STARLINK-DEAD"),
              gp(3, "ROCKET BODY", "SL-16 R/B"), gp(4, "DEBRIS", "ANONYMOUS"),
              gp(5, "UNKNOWN", "UNKNOWN"), gp(6), gp(7), gp(8, ECCENTRICITY="1.5")])
    s = write(tmp_path / "satcat.csv", [meta(100123), meta(2, status="-"), meta(3, "R/B"),
              meta(4, "DEB"), meta(5, "UNK", "?"), meta(7, status="D"), meta(8)])
    snapshot = imp.build_snapshot(g, s)
    rows = {o["norad_id"]: o for o in snapshot["objects"]}
    assert set(rows) == {100123, 2, 3, 4, 5, 6}
    assert rows[100123]["maneuverable"] is True
    assert rows[2]["object_class"] == "inactive_payload" and not rows[2]["maneuverable"]
    assert rows[2]["mass_kg"] == rows[100123]["mass_kg"]
    assert rows[3]["mass_kg"] == 8900 and rows[3]["category"] == "rocket_body"
    assert rows[4]["object_type"] == "debris" and rows[4]["radius_m"] <= .5
    assert rows[5]["object_type"] == "unknown_proxy"
    assert rows[6]["object_class"] == "unknown_status_payload" and not rows[6]["maneuverable"]
    assert snapshot["report"]["counts"]["decayed"] == 1
    assert snapshot["report"]["counts"]["invalid_orbit"] == 1
    path = tmp_path / "snapshot.json"
    path.write_text(json.dumps(snapshot, allow_nan=False), encoding="utf-8")
    table, jd, report = load_full_catalogue(path)
    assert report.loaded == 6 and jd == snapshot["epoch_jd"]
    controlled = table.controlled(0.)
    assert set(table.ids[controlled]) == {100123}
    assert table.am_m2_per_kg[table.row(2)] == pytest.approx(rows[2]["am_m2_per_kg"])
    assert np.isfinite(table.elements.a).all()
    snapshot["objects"].append(snapshot["objects"][0]); path.write_text(json.dumps(snapshot))
    with pytest.raises(ValueError, match="duplicate or reserved"):
        load_full_catalogue(path)


def test_rocket_family_models_reach_snapshot(tmp_path):
    g = write(tmp_path / "gp.csv", [gp(11, "ROCKET BODY", "SL-8 R/B"),
              gp(12, "ROCKET BODY", "SL-12 R/B(AUX MOTOR)"),
              gp(13, "ROCKET BODY", "UNMODELED R/B"),
              gp(14, "DEBRIS", "SL-8 R/B")])
    s = write(tmp_path / "satcat.csv", [meta(i, "R/B" if i != 14 else "DEB") for i in range(11, 15)])
    snapshot = imp.build_snapshot(g, s)
    rows = {o["norad_id"]: o for o in snapshot["objects"]}
    assert rows[11]["mass_kg"] == 1435
    assert rows[12]["mass_kg"] == 56
    assert rows[13]["mass_kg"] == 1500
    assert rows[14]["category"] == "debris"
    report = snapshot["report"]["rocket_bodies"]
    assert report["new_family_models"] == 2 and report["fallback"] == 1
    assert report["total_mass_kg"] == 1435 + 56 + 1500
    path = tmp_path / "snapshot.json"
    path.write_text(json.dumps(snapshot, allow_nan=False), encoding="utf-8")
    table, _, _ = load_full_catalogue(path)
    assert table.mass_kg[table.row(11)] == 1435
    assert table.mass_kg[table.row(12)] == 56
    assert not table.controlled(0.).any()
