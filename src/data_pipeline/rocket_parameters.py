"""Reference dry masses and approximate geometry for catalogued rocket bodies.

Exact normalized catalogue names only. These are family-level estimates, not
measurements of individual objects. See docs/ROCKET_PARAMETERS_PL.md.
"""
from dataclasses import dataclass
import math


@dataclass(frozen=True)
class RocketModel:
    key: str
    mass_kg: float
    length_m: float
    diameter_m: float
    reference: str
    # Several variants share these catalogue names; this is a representative stage.
    proxy: bool = False


EUCASS = "Anselmo and Pardini, EUCASS 2015, Table 1"
D4R = "ESA/TAS D4R final presentation, 2017, slide 15"
SOZ = "EUCASS 2015 mass; GMS NORAD 38347 geometry"
KICK = "Rocket Lab Electron payload guide, Kick Stage specifications"
MOLNIYA = "KeepTrack NORAD 13897, Blok-L/ML representative"

# Mass in kg, length and diameter in m. Do not equate different stages of the
# same launcher (e.g. Proton SOZ and Block DM). SL-16 already has a model in F7.
ROCKET_MODELS = {
    "SL-8 R/B": RocketModel("sl8", 1435, 6.0, 2.4, EUCASS),
    "SL-12 R/B(2)": RocketModel("sl12_dm", 2440, 6.3, 3.7, EUCASS, True),
    "SL-14 R/B": RocketModel("sl14", 1407, 2.58, 2.25, EUCASS),
    "BREEZE-M R/B": RocketModel("breeze_m", 2390, 2.65, 4.0, EUCASS),
    "ARIANE 5 R/B": RocketModel("ariane5_esc_proxy", 4540, 4.71, 5.4, D4R, True),
    "SL-6 R/B(2)": RocketModel("sl6_blok_l", 900, 3.3, 2.3, MOLNIYA, True),
    "SL-12 R/B(AUX MOTOR)": RocketModel("sl12_soz", 56, 1.1, 0.6, SOZ),
    "FREGAT R/B": RocketModel("fregat", 930, 1.5, 3.35, EUCASS, True),
    "CZ-4C R/B": RocketModel("cz4c", 2000, 6.24, 2.9, EUCASS),
    "SL-3 R/B": RocketModel("sl3", 1100, 2.84, 2.56, EUCASS),
    "ATLAS 5 CENTAUR R/B": RocketModel("atlas5_centaur", 2243, 12.7, 3.05, D4R, True),
    "FALCON 9 R/B": RocketModel("falcon9_stage2_proxy", 3100, 10.0, 3.66, D4R, True),
    "ELECTRON KICK STAGE R/B": RocketModel("electron_kick", 40, .405, 1.2, KICK, True),
    "BLOCK DM-SL R/B": RocketModel("block_dm_sl", 2720, 5.6, 3.7, EUCASS, True),
    "PSLV R/B": RocketModel("pslv", 920, 2.6, 1.34, EUCASS, True),
    "CZ-3B R/B": RocketModel("cz3b", 2800, 12.38, 3.0, EUCASS),
    "TITAN 3C TRANSTAGE R/B": RocketModel("titan_transtage", 1950, 4.57, 3.05, EUCASS),
    "CZ-2C R/B": RocketModel("cz2c", 4000, 7.5, 3.35, EUCASS, True),
    "DELTA 4 R/B": RocketModel("delta4_dcss4_proxy", 2850, 12.0, 4.0, EUCASS, True),
    "ATLAS CENTAUR R/B": RocketModel("atlas_centaur_d_proxy", 2631, 9.6, 3.05, EUCASS, True),
    "CZ-4B R/B": RocketModel("cz4b", 2000, 6.24, 2.9, EUCASS),
    "H-2A R/B": RocketModel("h2a", 3000, 9.2, 4.0, EUCASS, True),
    "PEGASUS R/B": RocketModel("pegasus", 203, 2.08, .97, EUCASS, True),
    "IUS R/B(2)": RocketModel("ius2", 300, 1.98, 1.6, EUCASS),
    "IUS R/B(1)": RocketModel("ius1", 700, 3.15, 2.34, EUCASS),
    "CZ-2D R/B": RocketModel("cz2d", 4000, 10.41, 3.35, EUCASS),
    "THOR BURNER 2 R/B": RocketModel("thor_burner2", 116, .8, .7, EUCASS),
    "BREEZE-KM R/B": RocketModel("breeze_km", 1600, 1.3, 2.5, EUCASS),
    "SL-24 R/B": RocketModel("sl24", 2360, 1.0, 3.0, EUCASS),
    "THOR ABLESTAR R/B": RocketModel("thor_ablestar", 590, 5.9, 1.4, EUCASS),
}


def rocket_parameters(name: str, am_fit: float | None = None) -> dict | None:
    """Return a family model, or None to retain the F7 fallback.

    Call only after GP/SATCAT has classified the object as a rocket body.
    The mean projected area is S/4 for a closed, randomly tumbling cylinder.
    The effective drag A/M may differ from the geometric value (F7 convention).
    """
    model = ROCKET_MODELS.get(" ".join(name.upper().split()))
    if model is None:
        return None
    d, length = model.diameter_m, model.length_m
    area = math.pi * d * (length + d / 2) / 4
    geometric_am = area / model.mass_kg
    # The caller already screened the fit with the shared F7 AM_FIT_RANGE.
    fitted = am_fit is not None and math.isfinite(am_fit) and am_fit > 0
    am = am_fit if fitted else geometric_am
    return dict(category="rocket_body", object_type="rocket_body_" + model.key,
                mass_kg=model.mass_kg, radius_m=round(math.sqrt(area / math.pi), 4),
                area_m2=round(area, 4), am_m2_per_kg=round(am, 6),
                maneuverable=False,
                param_source=("rocket_family_proxy" if model.proxy else "rocket_family")
                             + ("+decay_fit" if fitted else "+geometry"),
                physical_reference=model.reference,
                geometric_am_m2_per_kg=round(geometric_am, 8))
