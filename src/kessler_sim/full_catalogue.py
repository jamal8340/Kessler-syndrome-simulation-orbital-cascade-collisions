"""Load a locally generated GP/OMM snapshot; the original TLE path is unchanged."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from . import orbits
from .catalogue import CatalogueLoadReport, PROJECT_ROOT
from .state import ObjectTable, catalogue_am_parent_type
from .breakup import FRAGMENT_ID_BASE

DEFAULT_FULL_CATALOGUE = PROJECT_ROOT / "data/local/full_catalogue/catalogue_full.json"


def maneuverability_flags(rows, unknown_propulsion="assumed"):
    """Two sensitivity endpoints, not independently verified propulsion status.

    Keep active status, physical properties and orbital elements unchanged. GCAT
    enrichment intentionally preserves object_type even when it supplies mass.
    """
    if unknown_propulsion not in {"assumed", "passive"}:
        raise ValueError("unknown_propulsion must be assumed or passive")
    return [o["maneuverable"] and not (
        unknown_propulsion == "passive"
        and o["category"] == "active"
        and o.get("object_class") == "active_payload"
        and o.get("object_type") == "payload_unknown"
    ) for o in rows]


def load_full_catalogue(dataset: Path = DEFAULT_FULL_CATALOGUE, table: ObjectTable | None = None,
                        *, unknown_propulsion="assumed"):
    path = Path(dataset)
    if not path.is_file():
        raise FileNotFoundError(f"Missing local GP snapshot: {path}. Run src/data_pipeline/import_full_catalogue.py first.")
    payload = json.loads(path.read_text(encoding="utf-8"))
    if payload.get("schema_version") != 1:
        raise ValueError("unsupported full catalogue schema")
    epoch = float(payload["epoch_jd"])
    rows = payload["objects"]
    if not rows or not np.isfinite(epoch):
        raise ValueError("empty snapshot or invalid epoch")
    ids = [int(o["norad_id"]) for o in rows]
    if any(not 0 < oid < FRAGMENT_ID_BASE for oid in ids) or len(set(ids)) != len(ids):
        raise ValueError("duplicate or reserved NORAD IDs")
    el = np.asarray([o["mean_elements"] for o in rows], dtype=float)
    if el.shape != (len(rows), 7) or not np.isfinite(el).all() or np.any(el[:, 0] <= 0) or np.any((el[:, 1] < 0) | (el[:, 1] >= 1)):
        raise ValueError("invalid orbital elements")
    mass, radius, am = [np.asarray([o[k] for o in rows], dtype=float) for k in ("mass_kg", "radius_m", "am_m2_per_kg")]
    if any(not np.isfinite(x).all() or np.any(x <= 0) for x in (mass, radius, am)):
        raise ValueError("invalid physical parameters")
    categories = [o["category"] for o in rows]
    if any(c not in {"active", "debris", "rocket_body"} for c in categories):
        raise ValueError("unsupported category")
    if any(not isinstance(o["maneuverable"], bool) or (o["maneuverable"] and o["category"] != "active") for o in rows):
        raise ValueError("invalid maneuverability")
    table = table if table is not None else ObjectTable()
    table.add(ids=ids, names=[o["name"] for o in rows], category=categories,
              mass_kg=mass, radius_m=radius, am_m2_per_kg=am, elements=orbits.Elements(*el.T),
              t_ref=0., maneuverable=maneuverability_flags(rows, unknown_propulsion),
              am_parent_type=[catalogue_am_parent_type(o) for o in rows])
    return table, epoch, CatalogueLoadReport(dataset_objects=len(rows), loaded=len(rows))
