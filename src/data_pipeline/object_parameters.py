"""Physical parameters of catalogue objects: mass, average cross-section and A/M.

Replaces the earlier three-category estimate (every active satellite 500 kg / r = 1.5 m,
every debris piece 1.5 kg / r = 0.15 m, every rocket body 1500 kg / r = 2.5 m).

* Intact objects get the values of their object type (table ``TYPES`` below, with
  sources). The type comes from the name, and for Starlink from the launch (COSPAR ID)
  and the number of Starlinks still in orbit from that launch.
* Catalogued debris pieces get a size drawn from the NASA standard breakup model size
  distribution (deterministic per NORAD ID) and an A/M fitted to the object's observed
  orbital decay; mass = area / (A/M). See ``debris_parameters``.
* ``area_m2`` is the average projected area over random orientations (thin plate: half
  its one-sided area; convex body: a quarter of its surface). The collision radius is
  ``sqrt(area / pi)`` for intact objects and Lc / 2 for debris, as for simulated fragments.

Documented in docs/PHYSICAL_PARAMETERS.md.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass

import numpy as np

from collision_physics import fragmentation as sbm


def tumbling_area(plates_m2: float = 0.0, box_m=None, cylinder_m=None) -> float:
    """Average projected area [m^2] over random orientations.

    plates_m2: total one-sided area of thin flat parts (solar arrays, flat-panel buses),
    contributing half of it; box_m = (a, b, c) and cylinder_m = (length, diameter) are
    convex bodies contributing a quarter of their surface (Cauchy's formula).
    """
    area = plates_m2 / 2.0
    if box_m is not None:
        a, b, c = box_m
        area += 2.0 * (a * b + b * c + a * c) / 4.0
    if cylinder_m is not None:
        length, d = cylinder_m
        area += (math.pi * d * length + math.pi * d * d / 2.0) / 4.0
    return area


@dataclass(frozen=True)
class ObjectType:
    key: str
    category: str            # 'active' | 'debris' | 'rocket_body' (unchanged meaning)
    mass_kg: float
    area_m2: float           # average projected area, random orientation
    maneuverable: bool       # has propulsion / can keep its orbit
    source: str

    @property
    def radius_m(self) -> float:
        return math.sqrt(self.area_m2 / math.pi)


_LEGACY = "legacy estimate (previous three-category model), no specific data"

TYPES = {t.key: t for t in [
    # --- Starlink. Geometry: flat-panel bus + solar array(s).
    ObjectType("starlink_v1_0", "active", 260.0, tumbling_area(plates_m2=2.8 * 1.4 + 8.1 * 2.8), True,
               "mass: Gunter's Space Page (Starlink v1.0, ~260 kg); geometry estimated: flat bus "
               "2.8x1.4 m + one array 8.1x2.8 m (~11 m end to end, Spaceflight Now 2023-02-26)"),
    ObjectType("starlink_v1_5", "active", 300.0, tumbling_area(plates_m2=2.8 * 1.4 + 8.1 * 2.8), True,
               "mass: Gunter's Space Page (Starlink v1.5, ~300 kg); geometry as v1.0"),
    ObjectType("starlink_v2_mini", "active", 800.0, tumbling_area(plates_m2=116.0 + 4.1 * 2.7), True,
               "Spaceflight Now 2023-02-26: ~800 kg, two arrays with 116 m^2 in total, body 4.1 m wide "
               "(body length 2.7 m estimated)"),
    ObjectType("starlink_v2_mini_opt", "active", 525.0, tumbling_area(plates_m2=116.0 + 4.1 * 2.7), True,
               "mass: Gunter's Space Page (v2-Mini improved versions, ~525 kg); geometry assumed as v2 Mini"),
    # --- other constellations
    ObjectType("oneweb", "active", 150.0, tumbling_area(plates_m2=2 * 1.0 * 2.0, box_m=(1.0, 1.0, 1.3)), True,
               "eoPortal: ~150 kg, body ~1x1x1.3 m, xenon electric propulsion; two arrays ~1x2 m estimated"),
    ObjectType("kuiper", "active", 600.0, 15.0, True,
               "estimate: Atlas V 551 (~18.8 t to LEO) launched 27 satellites; area estimated; "
               "Hall thrusters (Wikipedia)"),
    ObjectType("qianfan", "active", 267.0, 10.0, True,
               "mass: newspace.im (first generation 267 kg); area estimated (flat-panel design)"),
    ObjectType("guowang", "active", 800.0, 15.0, True,
               "mass: china-in-space.com estimate 695-1000 kg; area estimated"),
    ObjectType("iridium_next", "active", 860.0, 10.0, True,
               "mass: Gunter's Space Page (860 kg); area estimated (bus + 2 arrays)"),
    # --- CubeSats without propulsion (passive: drag from the observed decay)
    ObjectType("cubesat_flock", "active", 5.0, tumbling_area(box_m=(0.1, 0.1, 0.34)), False,
               "eoPortal (Planet Flock): ~5 kg, 10x10x34 cm, no propulsion"),
    ObjectType("cubesat_lemur", "active", 4.0,
               tumbling_area(plates_m2=2 * 2 * 0.1 * 0.34, box_m=(0.1, 0.1, 0.34)), False,
               "Gunter's Space Page (LEMUR-2): 4 kg, 3U, two 2-segment solar panels, no propulsion"),
    # --- large single objects
    ObjectType("station_iss", "active", 420000.0, 1500.0, True,
               "approximate public figures: ~420 t; area estimated from ~2500 m^2 of arrays "
               "(half of it on average) plus modules; whole complex incl. docked vehicles"),
    ObjectType("station_css", "active", 100000.0, 300.0, True,
               "approximate: three ~22 t modules plus docked Shenzhou/Tianzhou; area estimated"),
    ObjectType("hst", "active", 11110.0, tumbling_area(plates_m2=2 * 7.1 * 2.6, cylinder_m=(13.2, 4.2)), False,
               "NASA public figures: 11 110 kg, 13.2 m x 4.2 m, two 7.1x2.6 m arrays; no propulsion"),
    # --- defaults and rocket bodies
    ObjectType("payload_unknown", "active", 500.0, math.pi * 1.5 ** 2, True, _LEGACY),
    ObjectType("rocket_body_sl16", "rocket_body", 8900.0, tumbling_area(cylinder_m=(11.0, 3.9)), False,
               "McKnight et al., SDC8 2021: SL-16 R/B 8900 kg; ~11 m x 3.9 m"),
    ObjectType("rocket_body_unknown", "rocket_body", 1500.0, math.pi * 2.5 ** 2, False, _LEGACY),
]}

# Station complexes: other catalogue entries flying with the primary object (modules,
# docked vehicles) are the same physical object and are merged into it.
STATION_PRIMARIES = {25544: "station_iss", 48274: "station_css"}
STATION_MERGE_DISTANCE_KM = 5.0
STATION_MERGE_SPEED_KMS = 0.01

_NAME_RULES = [
    (re.compile(r"^ONEWEB"), "oneweb"),
    (re.compile(r"^KUIPER"), "kuiper"),
    (re.compile(r"^QIANFAN"), "qianfan"),
    (re.compile(r"^HULIANWANG"), "guowang"),
    (re.compile(r"^IRIDIUM \d"), "iridium_next"),
    (re.compile(r"^FLOCK"), "cubesat_flock"),
    (re.compile(r"^LEMUR"), "cubesat_lemur"),
    (re.compile(r"^HST$"), "hst"),
]

_ROCKET_RULES = [
    (re.compile(r"\bSL-16 R/B"), "rocket_body_sl16"),
]

# Starlink: v1.0 until May 2021 (first v1.5 on 2021-059, Transporter-2), v2 Mini from
# 2023-02-27 (group 6-1, 21 satellites per launch); in 2023 both flew, told apart by the
# launch batch size (v1.5: 46-53 per launch, v2 Mini: 21-23). From 2025 the lighter
# "improved" v2 Mini (24-29 per launch).
STARLINK_V2_BATCH_MAX = 30


def cospar_launch(line1: str) -> tuple[int, int] | None:
    """(year, launch number) from the international designator of TLE line 1."""
    field = line1[9:17].strip()
    if len(field) < 5 or not field[:5].isdigit():
        return None
    yy, number = int(field[:2]), int(field[2:5])
    year = 1900 + yy if yy >= 57 else 2000 + yy
    return year, number


def starlink_type(launch: tuple[int, int] | None, batch_count: int) -> str:
    if launch is None:
        return "starlink_v2_mini"
    year, number = launch
    if year < 2021 or (year == 2021 and number < 59):
        return "starlink_v1_0"
    if year < 2023:
        return "starlink_v1_5"
    if year == 2023:
        return "starlink_v1_5" if batch_count > STARLINK_V2_BATCH_MAX else "starlink_v2_mini"
    if year == 2024:
        return "starlink_v2_mini"
    return "starlink_v2_mini_opt"


def is_debris(name: str, source_group: str) -> bool:
    return "DEB" in name.upper() or "debris" in source_group


def classify(name: str, source_group: str, launch=None, starlink_batch: int = 0) -> str:
    """Object type key for an intact object; 'debris' for a debris piece."""
    upper = name.upper().strip()
    if "R/B" in upper or "ROCKET" in upper:
        for pattern, key in _ROCKET_RULES:
            if pattern.search(upper):
                return key
        return "rocket_body_unknown"
    if is_debris(upper, source_group):
        return "debris"
    if upper.startswith("STARLINK"):
        return starlink_type(launch, starlink_batch)
    for pattern, key in _NAME_RULES:
        if pattern.search(upper):
            return key
    return "payload_unknown"


# --- debris pieces ---------------------------------------------------------------

DEBRIS_L_MIN_M = 0.10        # tracking threshold in LEO, as the breakup model's default
DEBRIS_L_MAX_M = 1.0
REMNANT_LC_M = 1.0           # parent-name entries in debris groups (e.g. "COSMOS 2251")
AM_FIT_RANGE = (0.002, 1.0)  # m^2/kg: fitted A/M outside this range is not used
DEBRIS_SEED = 20261208

# Mass of the object each debris group comes from (same values as the historical
# scenarios in src/kessler_sim/scenarios; Cosmos 1408: public estimate for Tselina-D).
# The fragments of one cloud still tracked today cannot weigh more than their parent.
DEBRIS_PARENT_MASS_KG = {
    "iridium-33-debris": 560.0,
    "cosmos-2251-debris": 900.0,
    "fengyun-1c-debris": 880.0,
    "cosmos-1408-debris": 1750.0,
}


def debris_parameters(norad_id: int, name: str, am_fit: float | None):
    """(lc_m, area_m2, am_m2_per_kg, mass_kg, am_source) for a catalogued debris piece.

    Size: NASA SBM power law N(>Lc) ~ Lc^-1.71 between 10 cm and 1 m (A/M of catalogued
    fragments hardly depends on Lc in this range, so the size cannot be inferred from it);
    entries named after the parent (no "DEB") are the large remnants, Lc = 1 m.
    A/M: fitted to the observed decay if within AM_FIT_RANGE, else drawn from the SBM
    A/M distribution for that Lc. Deterministic for a given NORAD ID.
    """
    rng = np.random.default_rng([DEBRIS_SEED, int(norad_id)])
    if "DEB" in name.upper():
        lc = float(sbm.sample_lengths(1, DEBRIS_L_MIN_M, DEBRIS_L_MAX_M, rng)[0])
    else:
        lc = REMNANT_LC_M
    area = float(sbm.average_cross_section_area_m2(lc))
    if am_fit is not None and np.isfinite(am_fit) and AM_FIT_RANGE[0] <= am_fit <= AM_FIT_RANGE[1]:
        am, source = float(am_fit), "decay_fit"
    else:
        am = float(10.0 ** sbm.sample_log_area_to_mass(np.array([lc]), rng)[0])
        source = "sbm_distribution"
    return lc, area, am, area / am, source


def object_parameters(name: str, source_group: str, norad_id: int, launch=None,
                      starlink_batch: int = 0, am_fit: float | None = None) -> dict:
    """Fields written to the shared dataset for one object."""
    key = STATION_PRIMARIES.get(int(norad_id)) or classify(name, source_group, launch, starlink_batch)
    if key == "debris":
        lc, area, am, mass, am_source = debris_parameters(norad_id, name, am_fit)
        return {"category": "debris", "object_type": "debris" if "DEB" in name.upper() else "debris_remnant",
                "mass_kg": round(mass, 4), "radius_m": round(lc / 2.0, 4), "area_m2": round(area, 5),
                "am_m2_per_kg": round(am, 5), "maneuverable": False,
                "param_source": f"sbm_size+{am_source}"}
    t = TYPES[key]
    am, am_source = t.area_m2 / t.mass_kg, "type"
    passive = not t.maneuverable
    if passive and am_fit is not None and np.isfinite(am_fit) and AM_FIT_RANGE[0] <= am_fit <= AM_FIT_RANGE[1]:
        am, am_source = float(am_fit), "decay_fit"
    base = "default" if t.source == _LEGACY else "type"
    return {"category": t.category, "object_type": key, "mass_kg": t.mass_kg,
            "radius_m": round(t.radius_m, 4), "area_m2": round(t.area_m2, 4),
            "am_m2_per_kg": round(am, 6), "maneuverable": t.maneuverable,
            "param_source": base if base == "default" and am_source == "type" else f"{base}+{am_source}"}


def cap_cloud_masses(objects: list[dict]) -> dict[str, float]:
    """Scale debris masses of a cloud down to its parent's mass if they add up to more.

    A/M stays (it is fitted to the observed decay), so area and size shrink with the mass.
    Returns {source group: scale factor applied} for the clouds that were scaled.
    """
    factors = {}
    for group, parent_mass in DEBRIS_PARENT_MASS_KG.items():
        cloud = [o for o in objects if o.get("source_group") == group and o.get("category") == "debris"]
        total = sum(o["mass_kg"] for o in cloud)
        if total <= parent_mass:
            continue
        f = parent_mass / total
        factors[group] = f
        for o in cloud:
            mass = o["mass_kg"] * f
            area = mass * o["am_m2_per_kg"]
            lc = sbm.characteristic_length_from_area_m(area)
            o.update(mass_kg=round(mass, 4), area_m2=round(area, 5), radius_m=round(lc / 2.0, 4),
                     param_source=o["param_source"] + "+cloud_mass_cap")
    return factors


def station_complex_members(objects: list[dict]) -> dict[int, list[int]]:
    """Primary NORAD ID -> IDs of other entries co-located with it (same physical object)."""
    by_id = {o["norad_id"]: o for o in objects}
    members: dict[int, list[int]] = {}
    for primary in STATION_PRIMARIES:
        p = by_id.get(primary)
        if p is None:
            continue
        rp = np.array([p["position"][k] for k in "xyz"])
        vp = np.array([p["velocity"][k] for k in ("vx", "vy", "vz")])
        for o in objects:
            if o["norad_id"] == primary:
                continue
            r = np.array([o["position"][k] for k in "xyz"])
            v = np.array([o["velocity"][k] for k in ("vx", "vy", "vz")])
            if (np.linalg.norm(r - rp) < STATION_MERGE_DISTANCE_KM
                    and np.linalg.norm(v - vp) < STATION_MERGE_SPEED_KMS):
                members.setdefault(primary, []).append(o["norad_id"])
    return members
