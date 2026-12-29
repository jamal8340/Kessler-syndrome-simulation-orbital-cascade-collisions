"""Import a local Space-Track GP CSV and CelesTrak SATCAT CSV into a separate snapshot.

Run from the repository root with uv run python src/data_pipeline/import_full_catalogue.py.
No network calls, credentials, or writes to the original TLE catalogue.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from sgp4.api import Satrec
from sgp4 import omm

from kessler_sim.catalogue import datetime_to_jd, mean_elements_at

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUTPUT = ROOT / "data/local/full_catalogue/catalogue_full.json"
# Existing breakup.py reserves IDs >= 1,000,000 for synthetic fragments. Do not
# silently remap or drop real IDs which could collide with that namespace.
REAL_ID_LIMIT = 1_000_000
ACTIVE_CODES = frozenset({"+", "P", "B", "S", "X"})
TYPE_ALIASES = {"PAY": "PAYLOAD", "PAYLOAD": "PAYLOAD", "R/B": "ROCKET BODY",
                "ROCKET BODY": "ROCKET BODY", "DEB": "DEBRIS", "DEBRIS": "DEBRIS",
                "UNK": "UNKNOWN", "UNKNOWN": "UNKNOWN"}
GP_REQUIRED = {"NORAD_CAT_ID", "EPOCH", "MEAN_MOTION", "ECCENTRICITY", "INCLINATION",
               "RA_OF_ASC_NODE", "ARG_OF_PERICENTER", "MEAN_ANOMALY", "BSTAR",
               "MEAN_MOTION_DOT", "MEAN_MOTION_DDOT"}
SATCAT_REQUIRED = {"NORAD_CAT_ID", "OBJECT_TYPE", "OPS_STATUS_CODE"}
CLOUD_NAMES = {"COSMOS 2251": "cosmos-2251-debris", "IRIDIUM 33": "iridium-33-debris",
               "FENGYUN 1C": "fengyun-1c-debris", "COSMOS 1408": "cosmos-1408-debris"}


def clean(value):
    value = str(value or "").strip()
    return "" if value.upper() in {"NULL", "NULL-VAL", "N/A", "NONE"} else value


def utc(value):
    dt = datetime.fromisoformat(clean(value).replace("Z", "+00:00"))
    return (dt.replace(tzinfo=timezone.utc) if dt.tzinfo is None else dt.astimezone(timezone.utc))


def csv_rows(path, required):
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        headers = [str(x).strip().upper() for x in (reader.fieldnames or [])]
        if len(set(headers)) != len(headers) or not required <= set(headers):
            raise ValueError(f"{Path(path).name}: missing/duplicate CSV headers; missing: {sorted(required - set(headers))}")
        reader.fieldnames = headers
        for row in reader:
            if None in row or any(v is None for v in row.values()):
                raise ValueError(f"{Path(path).name}: malformed CSV row at line {reader.line_num}")
            yield {k: clean(v) for k, v in row.items()}


def type_of(row):
    return TYPE_ALIASES.get(row.get("OBJECT_TYPE", "").upper(), "UNKNOWN")


def object_kind(gp, satcat):
    """GP explicit type wins; SATCAT fills unknown type. Never infer activity from name."""
    kind = type_of(gp)
    if kind == "UNKNOWN":
        kind = type_of(satcat)
    status = satcat.get("OPS_STATUS_CODE", "").upper()
    if kind == "PAYLOAD":
        label = "active_payload" if status in ACTIVE_CODES else (
            "inactive_payload" if status == "-" else "unknown_status_payload")
    else:
        label = {"ROCKET BODY": "rocket_body", "DEBRIS": "debris", "UNKNOWN": "unknown_object"}[kind]
    return kind, status, label


def satrec_from_gp(row):
    """Initialize SGP4 from OMM values, not a five-character TLE. External ID stays in the dataset."""
    for key, allowed in (("CENTER_NAME", "EARTH"), ("REF_FRAME", "TEME"),
                         ("TIME_SYSTEM", "UTC"), ("MEAN_ELEMENT_THEORY", "SGP4")):
        if row.get(key) and row[key].upper() != allowed:
            raise ValueError(f"unsupported {key}: {row[key]}")
    for key in GP_REQUIRED - {"NORAD_CAT_ID", "EPOCH"}:
        if not math.isfinite(float(row[key])):
            raise ValueError(f"nonfinite {key}")
    if not 0 <= float(row["ECCENTRICITY"]) < 1 or float(row["MEAN_MOTION"]) <= 0:
        raise ValueError("unbound orbit or invalid mean motion")
    if not 0 <= float(row["INCLINATION"]) <= 180:
        raise ValueError("invalid inclination")
    fields = dict(row)
    # Satrec implementations can have a narrower satnum field than OMM. The
    # internal number has no dynamical meaning. Keep the real ID separately.
    fields["NORAD_CAT_ID"] = "0"
    fields["EPOCH"] = utc(row["EPOCH"]).strftime("%Y-%m-%dT%H:%M:%S.%f")
    for k, v in {"OBJECT_ID": "", "CLASSIFICATION_TYPE": "U", "EPHEMERIS_TYPE": "0",
                 "ELEMENT_SET_NO": "0", "REV_AT_EPOCH": "0"}.items():
        fields[k] = fields.get(k) or v
    sat = Satrec()
    omm.initialize(sat, fields)
    return sat


def launch_of(designator):
    m = re.match(r"^(\d{4})-(\d{3})", designator)
    return (int(m[1]), int(m[2])) if m else None


def cloud_of(name):
    return next((g for n, g in CLOUD_NAMES.items() if name.upper().startswith(n + " ") or name.upper() == n), "gp-debris")


def read_inputs(gp_path, satcat_path, epoch=None, max_age_days=10.):
    if not math.isfinite(max_age_days) or max_age_days <= 0:
        raise ValueError("max_age_days must be finite and positive")
    stats = Counter()
    satcat = {}
    for row in csv_rows(satcat_path, SATCAT_REQUIRED):
        stats["satcat_rows"] += 1
        oid = int(row["NORAD_CAT_ID"])
        if oid in satcat and satcat[oid] != row:
            raise ValueError(f"conflicting SATCAT rows for {oid}")
        satcat[oid] = row
    candidates = []
    for row in csv_rows(gp_path, GP_REQUIRED):
        stats["gp_rows"] += 1
        try:
            oid = int(row["NORAD_CAT_ID"])
            if oid <= 0:
                raise ValueError("nonpositive NORAD ID")
            t = utc(row["EPOCH"])
        except (ValueError, OverflowError):
            stats["invalid_id_or_epoch"] += 1
            continue
        if oid >= REAL_ID_LIMIT:
            raise ValueError(f"NORAD ID {oid} overlaps the current synthetic fragment ID range; migrate IDs before import")
        candidates.append((oid, t, row))
    if not candidates:
        raise ValueError("no usable GP records")
    if epoch is None:
        # Never let a malformed/future GP epoch silently move the whole simulation
        # beyond the current UTC time. Use the latest available epoch not later than now.
        latest_gp_epoch = max(t for _, t, _ in candidates)
        epoch = min(latest_gp_epoch, datetime.now(timezone.utc))
    else:
        epoch = utc(epoch.isoformat())
    newest = {}
    for oid, t, row in candidates:
        age = (epoch - t).total_seconds() / 86400.
        if age < 0:
            stats["future_epoch"] += 1
            continue
        if age > max_age_days:
            stats["stale_epoch"] += 1
            continue
        if oid in newest:
            stats["duplicate_gp"] += 1
            prev_t, prev = newest[oid]
            if t == prev_t and row != prev:
                raise ValueError(f"conflicting GP records for {oid} at the same epoch")
            if t <= prev_t:
                continue
        newest[oid] = (t, row)
    return newest, satcat, epoch, stats


def propagate_rows(newest, satcat, epoch, stats):
    jd = datetime_to_jd(epoch)
    objects = []
    for oid, (t, row) in sorted(newest.items()):
        meta = satcat.get(oid, {})
        if not meta:
            stats["missing_satcat"] += 1
        if type_of(row) != "UNKNOWN" and type_of(meta) not in {"UNKNOWN", type_of(row)}:
            stats["type_conflicts"] += 1
        kind, status, label = object_kind(row, meta)
        if status == "D" or row.get("DECAY_DATE") or (meta.get("DECAY_DATE") and utc(meta["DECAY_DATE"]) <= epoch):
            stats["decayed"] += 1
            continue
        try:
            sat = satrec_from_gp(row)
            now = mean_elements_at(sat, jd)
            later = mean_elements_at(sat, jd + 1.)
            if now is None:
                stats["sgp4_failed"] += 1
                continue
            el, n = now
            a, e, *_ = el
            if later is None:
                stats["missing_day_later_decay"] += 1
            ndot = (later[1] - n) / 86400. if later is not None else 0.
            if not all(math.isfinite(x) for x in (*el, ndot)) or not a > 0 or not 0 <= e < 1:
                raise ValueError("invalid propagated mean elements")
            # Keep even low-perigee bound objects; engine applies its own cutoff.
            name = row.get("OBJECT_NAME") or meta.get("OBJECT_NAME") or f"NORAD {oid}"
            source = cloud_of(name) if kind == "DEBRIS" else "gp-full"
            obj = {"norad_id": oid, "name": name, "source_group": source,
                   "object_class": label, "gp_object_type": type_of(row), "satcat_object_type": type_of(meta),
                   "ops_status_code": status, "gp_epoch_utc": t.isoformat(),
                   "object_id": row.get("OBJECT_ID") or meta.get("OBJECT_ID", ""),
                   "mean_elements": [float(x) for x in (*el, ndot)],
                   "_launch": launch_of(row.get("OBJECT_ID") or meta.get("OBJECT_ID", "")),
                   "_decay": (float(a), float(e), float(ndot)) if later is not None else None}
            # Only use explicit SATCAT docking relationships; do not merge merely nearby objects.
            if meta.get("ORBIT_TYPE", "").upper() == "DOC" and meta.get("ORBIT_CENTER", "").isdigit():
                obj["docked_to"] = int(meta["ORBIT_CENTER"])
            objects.append(obj)
        except (ValueError, TypeError, OverflowError, ArithmeticError, KeyError):
            stats["invalid_orbit"] += 1
    return objects, jd


def assign_parameters(objects, jd):
    # Reuse the merged physical model and atmosphere, not the pre-merge defaults.
    from process_TLE_to_json import fitted_area_to_mass
    from object_parameters import (AM_FIT_RANGE, object_parameters, cap_cloud_masses)
    from rocket_parameters import rocket_parameters
    batch = Counter(o["_launch"] for o in objects if o["name"].upper().startswith("STARLINK") and o["_launch"])
    for o, fit in zip(objects, fitted_area_to_mass(objects, jd)):
        name, label = o["name"], o["object_class"]
        am = float(fit) if np.isfinite(fit) and AM_FIT_RANGE[0] <= fit <= AM_FIT_RANGE[1] else None
        args = dict(launch=o["_launch"], starlink_batch=batch[o["_launch"]], am_fit=am)
        if label == "rocket_body":
            p = rocket_parameters(name, am)
            if p is None:
                p = object_parameters("ROCKET BODY " + name, "gp-full", o["norad_id"], **args)
        elif label in {"debris", "unknown_object"}:
            # Do not mistake every debris name lacking 'DEB' for a 1-m remnant.
            lookup = name if o["source_group"] in CLOUD_NAMES.values() else name + " DEB"
            # Authoritative type must beat misleading name tokens like R/B.
            lookup = re.sub(r"R/B|ROCKET", "", lookup, flags=re.I)
            p = object_parameters(lookup, "gp-debris", o["norad_id"], **args)
            if label == "unknown_object":
                p["object_type"] = "unknown_proxy"
                p["param_source"] += "+unknown_debris_proxy"
        else:
            p = object_parameters(name, "gp-full", o["norad_id"], **args)
            if p["category"] != "active":
                p = object_parameters("UNKNOWN PAYLOAD", "gp-full", o["norad_id"], **args)
            if label != "active_payload":
                # Intact passive payload, not a sampled small fragment. Existing
                # backend/UI groups it as debris; retain original class in snapshot.
                p.update(category="debris", maneuverable=False)
                if am is not None and "decay_fit" not in p["param_source"]:
                    p["am_m2_per_kg"] = round(am, 6)
                    p["param_source"] += "+passive_decay_fit"
        o.update(p)
        o.pop("_launch", None)
        o.pop("_decay", None)
    return cap_cloud_masses(objects)


def build_snapshot(gp_path, satcat_path, epoch=None, max_age_days=10.):
    newest, satcat, epoch, stats = read_inputs(gp_path, satcat_path, epoch, max_age_days)
    objects, jd = propagate_rows(newest, satcat, epoch, stats)
    if not objects:
        raise ValueError("no propagatable GP records; check epoch and input files")
    # Station-complex masses already include the attached vehicles. Only merge
    # explicit docked entries whose primary is the ISS or CSS in this snapshot.
    ids = {o["norad_id"] for o in objects}
    merged = [o["norad_id"] for o in objects if o.get("docked_to") in ({25544, 48274} & ids)
              and o["norad_id"] not in {25544, 48274}]
    drop = set(merged)
    objects = [o for o in objects if o["norad_id"] not in drop]
    caps = assign_parameters(objects, jd)
    for o in objects:
        for k in ("mass_kg", "radius_m", "am_m2_per_kg"):
            if not math.isfinite(o[k]) or o[k] <= 0:
                raise ValueError(f"invalid physical parameter {k} for NORAD {o['norad_id']}")
    stats["merged_explicit_station_members"] = len(merged)
    stats["exported"] = len(objects)
    report = {"epoch_utc": epoch.isoformat(), "epoch_jd": jd, "max_age_days": max_age_days,
              "counts": dict(stats), "by_object_class": dict(Counter(o["object_class"] for o in objects)),
              "by_category": dict(Counter(o["category"] for o in objects)),
              "by_param_source": dict(Counter(o["param_source"] for o in objects)),
              "rocket_bodies": {
                  "by_type": dict(Counter(o["object_type"] for o in objects if o["object_class"] == "rocket_body")),
                  "total_mass_kg": round(sum(o["mass_kg"] for o in objects if o["object_class"] == "rocket_body"), 2),
                  "new_family_models": sum(o["object_class"] == "rocket_body" and o["param_source"].startswith("rocket_family") for o in objects),
                  "fallback": sum(o["object_class"] == "rocket_body" and o["object_type"] == "rocket_body_unknown" for o in objects),
              },
              "maneuverable": sum(bool(o["maneuverable"]) for o in objects),
              "assumed_propulsion_unknown_payload": sum(o["object_type"] == "payload_unknown" and o["maneuverable"] for o in objects),
              "merged_station_ids": merged, "cloud_mass_caps": caps,
              "inputs": {key: {"file": Path(path).name, "sha256": hashlib.sha256(Path(path).read_bytes()).hexdigest()}
                         for key, path in (("gp", gp_path), ("satcat", satcat_path))}}
    return {"schema_version": 1, "epoch_jd": jd, "report": report, "objects": objects}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gp", type=Path, required=True)
    ap.add_argument("--satcat", type=Path, required=True)
    ap.add_argument("--epoch", type=utc, help="UTC common epoch; default latest GP epoch")
    ap.add_argument("--max-age-days", type=float, default=10.)
    ap.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    ap.add_argument("--force", action="store_true", help="replace existing local snapshot")
    args = ap.parse_args(argv)
    out = args.output.resolve()
    # Guard the original data and keep Space-Track-derived records in ignored local storage.
    local = (ROOT / "data/local/full_catalogue").resolve()
    if not out.is_relative_to(local):
        ap.error(f"output must be inside {local}")
    if out.exists() and not args.force:
        ap.error("snapshot exists; choose a different --output or use --force deliberately")
    snapshot = build_snapshot(args.gp, args.satcat, args.epoch, args.max_age_days)
    out.parent.mkdir(parents=True, exist_ok=True)
    temp = out.with_suffix(out.suffix + ".tmp")
    temp.write_text(json.dumps(snapshot, ensure_ascii=False, allow_nan=False, separators=(",", ":")), encoding="utf-8")
    temp.replace(out)
    report = out.with_suffix(".summary.json")
    report.write_text(json.dumps(snapshot["report"], ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(snapshot["report"], ensure_ascii=False, indent=2))
    print(f"Snapshot: {out}\nSummary: {report}")


if __name__ == "__main__":
    main()
