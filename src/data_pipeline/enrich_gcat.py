"""F8.2: optionally enrich F8.1's local snapshot with McDowell GCAT metadata.

No network, no changes to orbital elements, categories or propulsion assumptions.
Only default-parameter intact payloads and rocket bodies are eligible.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[2]
LOCAL = ROOT / "data/local/full_catalogue"
PAYLOAD_CLASSES = {"active_payload", "inactive_payload", "unknown_status_payload"}
CITATION = "McDowell, J. (2020), General Catalog of Artificial Space Objects, https://planet4589.org/space/gcat"


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_gcat(paths):
    """Use only primary S records; reject ambiguous duplicate NORAD matches."""
    records, ambiguous = {}, set()
    for path in paths:
        with Path(path).open(encoding="utf-8-sig", newline="") as handle:
            header = handle.readline().lstrip("#").strip().split("\t")
            header = [s.strip() for s in header]
            required = {"JCAT", "Satcat", "Piece", "Type", "Mass", "DryMass", "Length", "Diameter", "Span", "Shape"}
            if not required.issubset(header):
                raise ValueError(f"{path}: missing GCAT TSV columns {sorted(required - set(header))}")
            for row in csv.DictReader((line for line in handle if not line.lstrip().startswith("#")), fieldnames=header, delimiter="\t", quoting=csv.QUOTE_NONE):
                row = {k: (v or "").strip() for k, v in row.items() if k is not None}
                satcat, jcat = row.get("Satcat", ""), row.get("JCAT", "")
                if not satcat.isdigit() or not re.fullmatch(r"S\d+", jcat):
                    continue
                oid = int(satcat)
                if int(jcat[1:]) != oid or oid <= 0:
                    continue
                if oid in records and records[oid] != row:
                    ambiguous.add(oid)
                records.setdefault(oid, row)
    for oid in ambiguous:
        records.pop(oid, None)
    return records, ambiguous


def positive(row, key):
    try:
        n = float(row.get(key, ""))
    except (ValueError, TypeError):
        return None
    return n if math.isfinite(n) and n > 0 else None


def mass_estimate(row, active):
    launch, dry = positive(row, "Mass"), positive(row, "DryMass")
    # Reject inconsistent pairs rather than guessing which is correct.
    if launch is not None and dry is not None and dry > launch * 1.01:
        return None, None
    order = [(launch, "Mass"), (dry, "DryMass")] if active else [(dry, "DryMass"), (launch, "Mass")]
    return next(((m, k) for m, k in order if m is not None), (None, None))


def area_estimate(row):
    """Average projected BODY area, no unsupported solar-panel-width estimate."""
    length, diameter = positive(row, "Length"), positive(row, "Diameter")
    if length is None or diameter is None:
        return None, None
    length, diameter = max(length, diameter), min(length, diameter)
    shape = row.get("Shape", "").lower().strip()
    if shape.startswith("cyl"):
        return math.pi * diameter * (length + diameter / 2) / 4, "cylinder_body"
    if shape.startswith("box"):
        return length * diameter + diameter**2 / 2, "square_box_body"
    if shape.startswith(("sphere", "sph")) and length / diameter <= 1.1:
        return math.pi * diameter**2 / 4, "sphere_body"
    return None, None


def eligible(obj):
    return ((obj.get("object_class") in PAYLOAD_CLASSES and obj.get("object_type") == "payload_unknown")
            or (obj.get("object_class") == "rocket_body" and obj.get("object_type") == "rocket_body_unknown"))


def enrich(snapshot, records, ambiguous=()):
    if snapshot.get("schema_version") != 1 or "gcat_enrichment" in snapshot.get("report", {}):
        raise ValueError("use an original schema-1 F8.1 snapshot, not an already enriched snapshot")
    counts = Counter()
    classes = Counter()
    for obj in snapshot["objects"]:
        if not eligible(obj):
            continue
        counts["eligible"] += 1
        oid = int(obj["norad_id"])
        if oid in ambiguous:
            counts["ambiguous"] += 1
            continue
        row = records.get(oid)
        if row is None:
            counts["missing_gcat"] += 1
            continue
        expected = "R" if obj["object_class"] == "rocket_body" else "P"
        if not row.get("Type", "").startswith(expected):
            counts["type_conflict"] += 1
            continue
        piece, original = row.get("Piece", ""), obj.get("object_id", "")
        pattern = r"\d{4}-\d{3}[A-Z]+"
        if re.fullmatch(pattern, piece) and re.fullmatch(pattern, original) and piece != original:
            counts["piece_conflict"] += 1
            continue
        mass, field = mass_estimate(row, obj["object_class"] == "active_payload")
        if mass is None:
            counts["no_valid_mass"] += 1
            continue
        # Preserve F8.1 radius if appendages extend beyond the main body; GCAT
        # span alone cannot determine average projected area of solar arrays.
        area, method = area_estimate(row)
        span = positive(row, "Span")
        length = positive(row, "Length")
        if span is not None and length is not None and span > length * 1.1:
            area, method = None, None
        if "+" in row.get("Shape", ""):
            area, method = None, None
        if area is not None:
            obj["area_m2"] = area
            obj["radius_m"] = math.sqrt(area / math.pi)
            counts["mass_and_body_geometry"] += 1
        else:
            counts["mass_only_default_geometry"] += 1
        old_source = obj["param_source"]
        obj["mass_kg"] = mass
        # Keep independently fitted decay A/M; otherwise recompute geometric A/M.
        if "decay_fit" not in old_source:
            obj["am_m2_per_kg"] = obj["area_m2"] / mass
        obj["param_source"] = old_source + "+gcat_mass" + ("+gcat_body_geometry" if area is not None else "")
        obj["gcat_metadata"] = {"jcat": row["JCAT"], "mass_field": field,
            "mass_flag": row.get("MassFlag" if field == "Mass" else "DryFlag", ""),
            "length_flag": row.get("LFlag", ""), "diameter_flag": row.get("DFlag", ""),
            "shape": row.get("Shape", ""), "area_method": method,
            "span_m": span, "bus": row.get("Bus", "")}
        counts["enriched"] += 1
        classes[obj["object_class"]] += 1
        if obj["gcat_metadata"]["mass_flag"] == "?":
            counts["mass_flag_estimated"] += 1
    report = snapshot["report"]
    report["by_param_source"] = dict(Counter(o["param_source"] for o in snapshot["objects"]))
    report["gcat_enrichment"] = {"citation": CITATION, "counts": dict(counts), "by_object_class": dict(classes),
        "remaining_default_payload_mass": sum(eligible(o) and o["object_class"] in PAYLOAD_CLASSES and "gcat_metadata" not in o for o in snapshot["objects"]),
        "remaining_default_rocket_mass": sum(eligible(o) and o["object_class"] == "rocket_body" and "gcat_metadata" not in o for o in snapshot["objects"])}
    if "rocket_bodies" in report:
        report["rocket_bodies"]["total_mass_kg"] = round(sum(o["mass_kg"] for o in snapshot["objects"] if o["object_class"] == "rocket_body"), 2)
    return snapshot


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", type=Path, required=True)
    ap.add_argument("--gcat", type=Path, nargs="+", required=True)
    ap.add_argument("--output", type=Path, default=LOCAL / "catalogue_full.json")
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args(argv)
    src, out = args.input.resolve(), args.output.resolve()
    if not src.is_relative_to(LOCAL.resolve()) or not out.is_relative_to(LOCAL.resolve()) or src == out:
        ap.error("input and output must be different files inside data/local/full_catalogue")
    if out.exists() and not args.force:
        ap.error("output exists; use --force deliberately")
    records, ambiguous = read_gcat(args.gcat)
    result = enrich(json.loads(src.read_text(encoding="utf-8")), records, ambiguous)
    report = result["report"]["gcat_enrichment"]
    report["input_snapshot_sha256"] = digest(src)
    report["gcat_inputs"] = [{"file": p.name, "sha256": digest(p)} for p in args.gcat]
    if not report["counts"].get("enriched"):
        raise ValueError("no eligible matches with valid mass; check GCAT files and snapshot")
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(out.suffix + ".tmp")
    tmp.write_text(json.dumps(result, ensure_ascii=False, allow_nan=False, separators=(",", ":")), encoding="utf-8")
    tmp.replace(out)
    out.with_suffix(".summary.json").write_text(json.dumps(result["report"], ensure_ascii=False, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print(json.dumps(report, ensure_ascii=False, indent=2))
    print(f"Snapshot: {out}")


if __name__ == "__main__":
    main()
