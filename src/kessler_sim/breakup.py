"""Turning a collision into new orbiting objects.

Uses the NASA Standard Breakup Model from ``collision_physics.fragmentation`` for the
fragment count, sizes, masses and velocity kicks (dv), then:

* Catastrophic collision: each fragment is assigned to one of the two parents (largest
  fragments first, to the parent with sufficient unassigned mass). The sampled kicks
  are re-centred per cloud. The two bulk velocities are contracted towards the centre
  of mass to pay for the kicks from the available relative kinetic energy. Untracked
  mass moves with its cloud. Total momentum is conserved; parent momenta may change.
* Non-catastrophic collision: fragments are ejected around the centre-of-mass velocity
  (practically the target's velocity) and the target survives as a new "remnant" object
  carrying the remaining mass.
* All fragments start at the heavier object's position. For a pair taken from the
  close-approach list at its TCA, the two objects are within a few km of each other;
  for an arbitrary "what if" pair, ``separation_km`` in the event shows how artificial
  the setup is.
* Fragments whose perigee is below the re-entry altitude, or that are not on a bound
  orbit, are counted but not added (crude drag model).
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from collision_physics import fragmentation as fr

from . import orbits
from .state import FRAGMENT_CATEGORY, ObjectTable
from .residual_remnants import plan_remnants

FRAGMENT_ID_BASE = 1_000_000
FRAGMENT_IDS_PER_EVENT = 100_000


@dataclass
class BreakupConfig:
    seed: int = 42
    l_min_m: float = fr.L_MIN_DEFAULT_M
    max_fragments: int = 5000
    reentry_altitude_km: float = 150.0
    hypervelocity_threshold_kms: float | None = fr.HYPERVELOCITY_THRESHOLD_KMS
    am_model: str = "legacy"  # opt-in homogeneous or parental sensitivity mode
    track_residual_remnants: bool = False  # experimental; opt in for new comparisons
    max_proxy_fraction: float = 1.0
    am_laws: dict | None = None  # experimental {parent id: AMLaw parameters}
    dv_law: dict | None = None  # experimental DeltaVLaw parameters; None is the NASA SBM
    velocity_cap: str = "common"  # "per_fragment" is the V3 velocity limit

    def __post_init__(self):
        for law in (self.am_laws or {}).values():
            fr.AMLaw(**law)
        if self.dv_law is not None:
            fr.DeltaVLaw(**self.dv_law)          # fail early on unknown or invalid values
        if self.velocity_cap not in fr.VELOCITY_CAPS:
            raise ValueError(f"velocity_cap must be one of {fr.VELOCITY_CAPS}")
        if not 0 <= self.max_proxy_fraction <= 1:
            raise ValueError("max_proxy_fraction must lie in [0,1]")


@dataclass
class BreakupParams:
    """Optional per-breakup overrides ("what if" settings)."""

    mass_a_kg: float | None = None
    mass_b_kg: float | None = None
    impact_speed_kms: float | None = None
    l_min_m: float | None = None
    max_fragments: int | None = None
    seed: int | None = None
    hypervelocity_threshold_kms: float | None = None


@dataclass
class BreakupEvent:
    event_id: int
    t: float
    id_a: int
    id_b: int
    name_a: str
    name_b: str
    mass_a_kg: float
    mass_b_kg: float
    position_km: np.ndarray
    separation_km: float
    v_rel_kms: float
    v_cm_kms: np.ndarray
    catastrophic: bool
    energy_j: float
    emr_jg: float
    l_min_m: float
    n_expected: int
    seed: int
    fragment_ids: np.ndarray = field(repr=False)
    fragment_origin_ids: np.ndarray = field(repr=False)   # parent each fragment belongs to
    fragment_dv_kms: np.ndarray = field(repr=False)       # velocity relative to its parent / CM
    fragment_mass_kg: np.ndarray = field(repr=False)
    fragment_lc_m: np.ndarray = field(repr=False)
    survivor_id: int | None
    tracked_mass_kg: float
    untracked_mass_kg: float
    reentered_count: int
    escaped_count: int
    lost_mass_kg: float          # mass of fragments that re-entered or escaped
    cm_energy_before_j: float    # available relative kinetic energy, not projectile-frame EMR energy
    cm_energy_after_j: float     # all fragments + untracked mass/remnant, before orbit filtering
    cloud_bulk_scale: float | None
    untracked_parent_mass_kg: tuple[float, float] | None
    untracked_parent_velocity_kms: np.ndarray | None = field(repr=False)
    assignment_untracked_count: int
    cm_momentum_error_kg_kms: float
    delta_v_diagnostics: dict = field(default_factory=dict)
    # Mass bookkeeping for V4; not part of summary(), so V1-V3 reports are unchanged.
    survivor_mass_kg: float = 0.0
    reentered_mass_kg: float = 0.0
    escaped_mass_kg: float = 0.0

    @property
    def n_fragments(self) -> int:
        return len(self.fragment_ids)

    @property
    def created_ids(self) -> list[int]:
        ids = self.fragment_ids.tolist()
        return ids + ([self.survivor_id] if self.survivor_id is not None else [])

    def summary(self) -> dict:
        """JSON-friendly summary (no per-fragment arrays)."""
        largest = int(np.argmax(self.fragment_mass_kg)) if self.n_fragments else None
        per_parent = {
            int(pid): int(np.sum(self.fragment_origin_ids == pid)) for pid in (self.id_a, self.id_b)
        }
        return {
            "event_id": self.event_id, "t": self.t,
            "id_a": self.id_a, "id_b": self.id_b, "name_a": self.name_a, "name_b": self.name_b,
            "mass_a_kg": self.mass_a_kg, "mass_b_kg": self.mass_b_kg,
            "position_km": self.position_km.tolist(),
            "altitude_km": float(np.linalg.norm(self.position_km) - orbits.R_MEAN),
            "separation_km": self.separation_km, "v_rel_kms": self.v_rel_kms,
            "catastrophic": self.catastrophic, "energy_j": self.energy_j, "emr_jg": self.emr_jg,
            "l_min_m": self.l_min_m, "n_expected": self.n_expected, "n_fragments": self.n_fragments,
            "fragments_per_parent": per_parent,
            "survivor_id": self.survivor_id,
            "tracked_mass_kg": self.tracked_mass_kg, "untracked_mass_kg": self.untracked_mass_kg,
            "reentered_count": self.reentered_count, "escaped_count": self.escaped_count,
            "lost_mass_kg": self.lost_mass_kg,
            "cm_energy_before_j": self.cm_energy_before_j,
            "cm_energy_after_j": self.cm_energy_after_j,
            "cloud_bulk_scale": self.cloud_bulk_scale,
            "assignment_untracked_count": self.assignment_untracked_count,
            "cm_momentum_error_kg_kms": self.cm_momentum_error_kg_kms,
            "delta_v_diagnostics": self.delta_v_diagnostics,
            "largest_fragment_mass_kg": float(self.fragment_mass_kg[largest]) if largest is not None else None,
            "largest_fragment_lc_m": float(self.fragment_lc_m[largest]) if largest is not None else None,
            "seed": self.seed,
        }


def fragment_ids_for(event_id: int, count: int) -> np.ndarray:
    if count >= FRAGMENT_IDS_PER_EVENT:
        raise ValueError(f"too many fragments for one event ({count})")
    return FRAGMENT_ID_BASE + event_id * FRAGMENT_IDS_PER_EVENT + np.arange(count, dtype=np.int64)


def survivor_id_for(event_id: int) -> int:
    return FRAGMENT_ID_BASE + event_id * FRAGMENT_IDS_PER_EVENT + FRAGMENT_IDS_PER_EVENT - 1


def capped_l_min(m_a, m_b, v_rel_kms, l_min_m, max_fragments):
    """Raise the minimum fragment size so the expected count does not exceed the cap."""
    m_t, m_p = max(m_a, m_b), min(m_a, m_b)
    _, _, cata = fr.collision_energetics(m_t, m_p, v_rel_kms)
    m_inv = fr.mass_involved(m_t, m_p, v_rel_kms, cata)
    if m_inv <= 0 or fr.expected_fragment_count(m_inv, l_min_m) <= max_fragments:
        return l_min_m
    return (max_fragments / (fr.N_COEFF * m_inv ** fr.N_MASS_EXP)) ** (-1.0 / fr.N_SIZE_EXP)


def _assign_to_parents(masses, budget_a, budget_b):
    """Greedy split without exceeding either parent budget; -1 means untracked."""
    remaining = np.array([budget_a, budget_b], dtype=float)
    owner = np.full(len(masses), -1, dtype=np.int64)
    for k in np.argsort(masses)[::-1]:
        side = int(remaining[1] > remaining[0])
        if masses[k] <= remaining[side]:
            owner[k] = side
            remaining[side] -= masses[k]
    return owner, remaining


def _kinetic_j(masses, relative_velocity_kms):
    return 0.5e6 * float(np.sum(masses * np.sum(relative_velocity_kms ** 2, axis=1)))


def _speed_statistics(vectors_kms, masses_kg):
    """Compact speed distribution in m/s, including a mass-weighted RMS."""
    vectors = np.asarray(vectors_kms, dtype=float)
    masses = np.asarray(masses_kg, dtype=float)
    speeds = np.linalg.norm(vectors, axis=1) * 1000.0
    if not len(speeds):
        return {"count": 0, "p50_mps": None, "p90_mps": None, "p95_mps": None,
                "p99_mps": None, "max_mps": None, "mass_weighted_rms_mps": None}
    q50, q90, q95, q99 = np.quantile(speeds, [0.50, 0.90, 0.95, 0.99])
    weighted_rms = float(np.sqrt(np.average(speeds ** 2, weights=masses))) if masses.sum() > 0 else None
    return {"count": int(len(speeds)), "p50_mps": float(q50), "p90_mps": float(q90),
            "p95_mps": float(q95), "p99_mps": float(q99), "max_mps": float(speeds.max()),
            "mass_weighted_rms_mps": weighted_rms}



def _direction_resultant(vectors_kms):
    """Length of the mean unit direction vector; 0 is isotropic-like, 1 aligned."""
    vectors = np.asarray(vectors_kms, dtype=float)
    speeds = np.linalg.norm(vectors, axis=1)
    positive = speeds > 0.0
    if not positive.any():
        return None
    directions = vectors[positive] / speeds[positive, None]
    return float(np.linalg.norm(np.mean(directions, axis=0)))


def _direction_tensor_diagnostics(vectors_kms):
    """Second-moment direction tensor; isotropy gives eigenvalues near 1/3."""
    vectors = np.asarray(vectors_kms, dtype=float)
    speeds = np.linalg.norm(vectors, axis=1)
    positive = speeds > 0.0
    if not positive.any():
        return {"count": 0, "tensor": None, "eigenvalues": None,
                "anisotropy_frobenius": None}
    directions = vectors[positive] / speeds[positive, None]
    tensor = directions.T @ directions / len(directions)
    eigenvalues = np.linalg.eigvalsh(tensor)
    anisotropy = float(np.linalg.norm(tensor - np.eye(3) / 3.0, ord="fro"))
    return {"count": int(len(directions)), "tensor": tensor.tolist(),
            "eigenvalues": eigenvalues.tolist(),
            "anisotropy_frobenius": anisotropy}


def _cm_frame_diagnostics(fragment_velocity_kms, v_cm_kms, masses_kg,
                          energy_cm_j, cap_kms=None, *,
                          reservoir_velocity_kms=None, reservoir_mass_kg=None):
    """Audit the complete post-breakup state in the pre-impact system CM frame.

    Tracked fragments and the untracked mass reservoir are both included in the
    cap check. Fragment-only speed, momentum and energy statistics remain
    explicitly labelled as tracked-fragment quantities.
    """
    velocities = np.asarray(fragment_velocity_kms, dtype=float)
    v_cm = np.asarray(v_cm_kms, dtype=float)
    masses = np.asarray(masses_kg, dtype=float)
    relative = velocities - v_cm
    speeds = np.linalg.norm(relative, axis=1)
    momentum = (
        np.sum(masses[:, None] * relative, axis=0)
        if len(masses) else np.zeros(3, dtype=float)
    )
    kinetic_energy = _kinetic_j(masses, relative)

    if reservoir_velocity_kms is None:
        reservoir_relative = np.empty((0, 3), dtype=float)
        reservoir_masses = np.empty(0, dtype=float)
    else:
        reservoir_relative = np.asarray(reservoir_velocity_kms, dtype=float) - v_cm
        reservoir_masses = np.asarray(reservoir_mass_kg, dtype=float)
    reservoir_speeds = np.linalg.norm(reservoir_relative, axis=1)
    cap_max_speed = max(
        float(speeds.max()) if len(speeds) else 0.0,
        float(reservoir_speeds.max()) if len(reservoir_speeds) else 0.0,
    )
    tolerance = max(1e-12, abs(float(cap_kms)) * 1e-12) if cap_kms is not None else None
    violation = (
        bool(cap_max_speed > float(cap_kms) + tolerance)
        if cap_kms is not None else None
    )
    return {
        "cm_frame_velocity_definition": (
            "final_velocity_kms - pre_impact_two_parent_v_cm_kms"
        ),
        "cm_frame_fragment_speed_mps": _speed_statistics(relative, masses),
        "cm_frame_fragment_direction_resultant": _direction_resultant(relative),
        "cm_frame_fragment_direction_tensor": _direction_tensor_diagnostics(relative),
        "cm_frame_tracked_fragment_kinetic_energy_j": float(kinetic_energy),
        "cm_frame_tracked_fragment_energy_fraction_of_available_cm": (
            float(kinetic_energy / energy_cm_j) if energy_cm_j > 0.0 else 0.0
        ),
        "cm_frame_tracked_fragment_momentum_kg_kms": momentum.tolist(),
        "cm_frame_tracked_fragment_momentum_norm_kg_kms": float(
            np.linalg.norm(momentum)
        ),
        "cm_frame_reservoir_speed_mps": _speed_statistics(
            reservoir_relative, reservoir_masses
        ),
        "cm_frame_hypervelocity_cap_kms": (
            float(cap_kms) if cap_kms is not None else None
        ),
        "cm_frame_hypervelocity_cap_max_speed_kms": cap_max_speed,
        "cm_frame_hypervelocity_cap_violation": violation,
        "cm_frame_hypervelocity_cap_margin_kms": (
            float(cap_kms) - cap_max_speed if cap_kms is not None else None
        ),
        "cm_frame_hypervelocity_cap_tolerance_kms": tolerance,
    }


def _delta_v_diagnostics(kicks_kms, fragment_delta_v_kms, masses_kg, am_m2_per_kg,
                         energy_cm_j, sbm_energy_scale, *, catastrophic):
    """Summarise post-adjustment kicks without serialising per-fragment arrays.

    ``kicks_kms`` is measured relative to each fragment cloud's bulk centre.
    ``fragment_delta_v_kms`` preserves the event's established wire semantics:
    relative to the original parent for catastrophic events, and to the CM for
    non-catastrophic events.
    """
    kicks = np.asarray(kicks_kms, dtype=float)
    delta_v = np.asarray(fragment_delta_v_kms, dtype=float)
    masses = np.asarray(masses_kg, dtype=float)
    am = np.asarray(am_m2_per_kg, dtype=float)
    speed_kms = np.linalg.norm(kicks, axis=1)
    positive = speed_kms > 0
    if positive.any():
        chi = np.log10(am[positive])
        residual = ((np.log10(speed_kms[positive] * 1000.0)
                     - (fr.DV_MU_SLOPE * chi + fr.DV_MU_OFFSET)) / fr.DV_SIGMA)
        directions = kicks[positive] / speed_kms[positive, None]
        residual_summary = {"count": int(len(residual)), "mean": float(np.mean(residual)),
                            "std": float(np.std(residual)), "p05": float(np.quantile(residual, .05)),
                            "p50": float(np.quantile(residual, .50)),
                            "p95": float(np.quantile(residual, .95))}
        direction_resultant = float(np.linalg.norm(np.mean(directions, axis=0)))
    else:
        residual_summary = {"count": 0, "mean": None, "std": None,
                            "p05": None, "p50": None, "p95": None}
        direction_resultant = None
    kick_energy = _kinetic_j(masses, kicks)
    return {
        "kick_definition": "post-cloud-centering and post-energy-budget velocity relative to cloud centre",
        "fragment_delta_v_reference": "parent velocity" if catastrophic else "centre-of-mass velocity",
        "evaluated_fragments": int(len(masses)),
        "kick_speed_mps": _speed_statistics(kicks, masses),
        "fragment_delta_v_mps": _speed_statistics(delta_v, masses),
        "sbm_standardized_log10_residual": residual_summary,
        "kick_direction_resultant": direction_resultant,
        "kick_energy_fraction_of_cm": float(kick_energy / energy_cm_j) if energy_cm_j > 0 else 0.0,
        "sbm_energy_scale": float(sbm_energy_scale),
    }


def _cloud_velocities(masses, kicks, owner, parent_masses, parent_velocities, v_cm, energy_cm,
                      max_cm_delta_v_kms=None, return_cap_scale=False,
                      clipped=None):
    """Reconstruct two fragment clouds within the CM energy and velocity limits.

    Per-cloud centring makes each kick cloud's mass-weighted momentum zero. The
    same bulk scale applies to both clouds and their untracked reservoirs. The
    final hypervelocity envelope is applied in the *global pre-impact CM frame*:
    reduce the mass-centred local kicks first, keeping the cloud centres fixed.
    Only if the centres themselves are outside the envelope (possible for an
    artificially tight cap) fall back to contracting the complete CM state.
    Both operations preserve total momentum and cannot increase CM energy.

    ``clipped`` (a list) selects the V3 rule instead: only fragments above the
    envelope are limited, cloud by cloud, and their number is appended to it. The
    energy budget above stays a common scale in both rules.
    """
    kicks = kicks.copy()
    for side in range(2):
        sel = owner == side
        if sel.any():
            kicks[sel] -= np.sum(masses[sel, None] * kicks[sel], axis=0) / masses[sel].sum()
    kick_energy = _kinetic_j(masses, kicks)
    # F9.1 already caps the raw CM kicks; this second check protects the
    # reconstructed two-cloud state in the same global CM reference frame.
    budget = energy_cm * (1.0 - 1e-12)
    if kick_energy > budget:
        kicks *= np.sqrt(budget / kick_energy)
        kick_energy = _kinetic_j(masses, kicks)
    bulk = parent_velocities - v_cm
    bulk_energy = _kinetic_j(parent_masses, bulk)
    scale = (min(1.0, np.sqrt(max(0.0, budget - kick_energy) / bulk_energy))
             if bulk_energy > 0 else 1.0)
    centres = v_cm + scale * bulk
    velocity = centres[owner] + kicks
    cap_scale = 1.0
    if max_cm_delta_v_kms is not None:
        max_fragment_speed = (
            float(np.linalg.norm(velocity - v_cm, axis=1).max()) if len(masses) else 0.0
        )
        max_reservoir_speed = (
            float(np.linalg.norm(centres - v_cm, axis=1).max()) if len(centres) else 0.0
        )
        max_cm_speed = max(max_fragment_speed, max_reservoir_speed)
        if max_cm_speed > max_cm_delta_v_kms:
            if max_reservoir_speed > max_cm_delta_v_kms:
                # A local-kick contraction alone cannot make the centres feasible.
                # Keep the conservative global fallback for arbitrary tight caps.
                cap_scale = max_cm_delta_v_kms / max_cm_speed
                velocity = v_cm + cap_scale * (velocity - v_cm)
                centres = v_cm + cap_scale * (centres - v_cm)
            elif clipped is not None:
                for side in range(2):
                    sel = owner == side
                    if sel.any():
                        kicks[sel], count = fr.limit_kicks(
                            kicks[sel], masses[sel], centres[side] - v_cm, max_cm_delta_v_kms)
                        clipped.append(count)
                velocity = centres[owner] + kicks
            else:
                # Each cloud's local kicks have zero mass-weighted sum. Scaling
                # them by a common factor leaves both cloud momenta unchanged.
                # The CM energy is the bulk energy plus the local kick energy,
                # so the latter can only decrease. With feasible centres, the
                # convex CM speed envelope admits an interval starting at zero.
                # Find the largest feasible local-kick scale by bisection.
                centre_relative = centres[owner] - v_cm
                lo, hi = 0.0, 1.0
                for _ in range(45):
                    mid = (lo + hi) / 2.0
                    speeds = np.linalg.norm(centre_relative + mid * kicks, axis=1)
                    if np.all(speeds <= max_cm_delta_v_kms):
                        lo = mid
                    else:
                        hi = mid
                cap_scale = lo
                velocity = centres[owner] + cap_scale * kicks
    if return_cap_scale:
        return velocity, centres, float(scale), float(cap_scale)
    return velocity, centres, float(scale)


def apply_breakup(table: ObjectTable, event_id: int, id_a: int, id_b: int, t: float,
                  config: BreakupConfig, params: BreakupParams | None = None) -> BreakupEvent:
    params = params or BreakupParams()
    if int(id_a) == int(id_b):
        raise ValueError("an object cannot collide with itself")
    row_a, row_b = table.row(id_a), table.row(id_b)
    for oid, row in ((id_a, row_a), (id_b, row_b)):
        if not table.is_alive(row, t):
            raise ValueError(f"object {oid} does not exist at t = {t:.1f} s")

    (r_a, r_b), (v_a, v_b) = table.states(t, [row_a, row_b])
    m_a = float(params.mass_a_kg if params.mass_a_kg is not None else table.mass_kg[row_a])
    m_b = float(params.mass_b_kg if params.mass_b_kg is not None else table.mass_kg[row_b])
    if m_a <= 0 or m_b <= 0:
        raise ValueError("masses must be positive")

    # heavier object = target; its position is the collision point
    a_is_target = m_a >= m_b
    r_t = r_a if a_is_target else r_b
    v_t, v_p = (v_a, v_b) if a_is_target else (v_b, v_a)
    if params.impact_speed_kms is not None:
        rel = v_p - v_t
        norm = np.linalg.norm(rel)
        direction = rel / norm if norm > 0 else np.array([1.0, 0.0, 0.0])
        v_p = v_t + direction * float(params.impact_speed_kms)
        if a_is_target:
            v_b = v_p
        else:
            v_a = v_p
    v_rel = float(np.linalg.norm(v_a - v_b))

    l_min = float(params.l_min_m if params.l_min_m is not None else config.l_min_m)
    cap = int(params.max_fragments if params.max_fragments is not None else config.max_fragments)
    cap = min(cap, FRAGMENT_IDS_PER_EVENT - 1)
    # Reserve up to two slots for structural proxies in catastrophic events.
    # For very small caps, retain the original limit and report unavailable slots.
    catastrophic = fr.collision_energetics(m_a, m_b, v_rel)[2]
    sample_cap = cap - 2 if config.track_residual_remnants and catastrophic and cap > 2 else cap
    l_min = capped_l_min(m_a, m_b, v_rel, l_min, sample_cap)

    hypervelocity_threshold = (
        params.hypervelocity_threshold_kms
        if params.hypervelocity_threshold_kms is not None
        else config.hypervelocity_threshold_kms
    )
    if hypervelocity_threshold is not None:
        hypervelocity_threshold = float(hypervelocity_threshold)
        if not np.isfinite(hypervelocity_threshold) or hypervelocity_threshold <= 0.0:
            raise ValueError("hypervelocity_threshold_kms must be positive and finite, or None")

    seed = int(params.seed) if params.seed is not None else int(
        np.random.SeedSequence([config.seed, event_id]).generate_state(1)[0])
    body_a = fr.Body(m_a, float(table.radius_m[row_a]), tuple(v_a), table.am_parent_type[row_a])
    body_b = fr.Body(m_b, float(table.radius_m[row_b]), tuple(v_b), table.am_parent_type[row_b])
    for body, row in ((body_a, row_a), (body_b, row_b)):
        law = (config.am_laws or {}).get(int(table.ids[row]))
        if law is not None:
            body.am_law = fr.AMLaw(**law)
    res = fr.simulate_collision(
        body_a, body_b, l_min_m=l_min, seed=seed,
        hypervelocity_threshold_kms=hypervelocity_threshold, am_model=config.am_model,
        velocity_cap=config.velocity_cap,
        dv_law=None if config.dv_law is None else fr.DeltaVLaw(**config.dv_law))

    v_cm = res.v_cm_kms
    parent_masses = np.array([m_a, m_b])
    parent_velocities = np.array([v_a, v_b])
    energy_cm = 0.5e6 * (m_a * m_b / (m_a + m_b)) * v_rel ** 2
    sampled_fragment_count = res.n_fragments
    untracked = res.remnant_mass_kg
    survivor = None
    bulk_scale = None
    remaining = None
    cm_cap_scale = 1.0
    clipped = [] if config.velocity_cap == "per_fragment" else None
    centres = None
    assignment_rejected = 0
    proxy_audit = []
    proxy_count = 0
    # SBM-sampled kicks in the initial two-parent CM frame, after the SBM cap
    # and energy-budget scaling but before the two-cloud reconstruction.
    raw_sbm_cm_kicks = np.asarray(res.velocity_kms - v_cm, dtype=float)

    if res.catastrophic:
        if res.fragment_parent_index is None:
            owner, remaining = _assign_to_parents(res.mass_kg, m_a, m_b)
        else:
            owner = res.fragment_parent_index.copy()
            assigned_mass = np.array([res.mass_kg[owner == side].sum() for side in range(2)])
            remaining = parent_masses - assigned_mass
            if np.any(remaining < -1e-9):
                raise ValueError("parental sampling exceeded a parent mass budget")
            remaining = np.maximum(remaining, 0.)
        accepted = owner >= 0
        assignment_rejected = int(np.sum(~accepted))
        owner = owner[accepted]
        raw_sbm_cm_kicks = raw_sbm_cm_kicks[accepted]
        # A sampled piece that cannot fit either parent is represented by the
        # untracked reservoir, not by a negative mass or an impossible attribution.
        for attr in ("mass_kg", "lc_m", "am_m2_per_kg", "velocity_kms"):
            setattr(res, attr, getattr(res, attr)[accepted])
        velocity, centres, bulk_scale, cm_cap_scale = _cloud_velocities(
            res.mass_kg, res.velocity_kms - v_cm, owner, parent_masses,
            parent_velocities, v_cm, energy_cm, max_cm_delta_v_kms=res.dv_cap_kms,
            return_cap_scale=True, clipped=clipped)
        kick_vectors = velocity - centres[owner]
        origin = np.array([id_a, id_b], dtype=np.int64)[owner]
        # Wire semantics: actual velocity change relative to original parent.
        dv = velocity - parent_velocities[owner]
        # Save SBM-only data before promoting any residual mass. A proxy moves
        # at the already computed reservoir velocity, so the complete CM state
        # has exactly the same momentum and kinetic energy as before promotion.
        sampled_masses = res.mass_kg.copy()
        if config.track_residual_remnants:
            proxies, proxy_audit = plan_remnants(
                parent_masses, table.radius_m[[row_a, row_b]],
                # Preserve the parent's estimated area even when a what-if mass
                # overrides the original catalogue mass.
                table.am_m2_per_kg[[row_a, row_b]] * table.mass_kg[[row_a, row_b]] / parent_masses,
                [body_a.am_type, body_b.am_type],
                remaining, l_min, max(0, cap - res.n_fragments),
                max_fraction=config.max_proxy_fraction)
            if proxies:
                sides = np.array([p[0] for p in proxies], dtype=int)
                masses = np.array([p[1] for p in proxies])
                proxy_count = len(proxies)
                remaining[sides] -= masses
                res.mass_kg = np.concatenate([res.mass_kg, masses])
                res.lc_m = np.concatenate([res.lc_m, [p[2] for p in proxies]])
                res.am_m2_per_kg = np.concatenate([res.am_m2_per_kg, [p[3] for p in proxies]])
                velocity = np.concatenate([velocity, centres[sides]])
                kick_vectors = np.concatenate([kick_vectors, np.zeros((proxy_count, 3))])
                origin = np.concatenate([origin, np.array([id_a, id_b], dtype=np.int64)[sides]])
                dv = np.concatenate([dv, centres[sides] - parent_velocities[sides]])
        untracked = float(remaining.sum())
        reservoir_mass, reservoir_velocity = remaining, centres
    else:
        sampled_masses = res.mass_kg
        velocity = res.velocity_kms
        kick_vectors = velocity - v_cm
        dv = velocity - v_cm
        origin = np.full(res.n_fragments, int(id_a if a_is_target else id_b), dtype=np.int64)
        reservoir_mass = np.array([res.remnant_mass_kg])
        reservoir_velocity = v_cm[None, :]

    n = res.n_fragments
    is_proxy = np.arange(n) >= n - proxy_count
    # Audit all generated mass, before removing escaping/re-entering fragments.
    relative = velocity - v_cm
    reservoir_relative = reservoir_velocity - v_cm
    energy_after = (_kinetic_j(res.mass_kg, relative)
                    + _kinetic_j(reservoir_mass, reservoir_relative))
    momentum_error = float(np.linalg.norm(
        np.sum(res.mass_kg[:, None] * relative, axis=0)
        + np.sum(reservoir_mass[:, None] * reservoir_relative, axis=0)))

    # fragments -> orbits; drop the ones that re-enter or escape
    positions = np.broadcast_to(r_t, (n, 3))
    el, bound = orbits.state_to_elements(positions, velocity) if n else (orbits.Elements.empty(), np.empty(0, bool))
    perigee_ok = orbits.perigee_radius(el) > orbits.R_MEAN + config.reentry_altitude_km if n else bound
    keep = bound & perigee_ok
    escaped = int(np.sum(~bound))
    reentered = int(np.sum(bound & ~perigee_ok))

    kept = np.flatnonzero(keep)
    frag_ids = fragment_ids_for(event_id, len(kept))
    if len(kept):
        name_of = {int(id_a): str(table.names[row_a]), int(id_b): str(table.names[row_b])}
        table.add(
            frag_ids,
            names=[f"{name_of[int(origin[j])]} {'[STRUCTURAL PROXY]' if is_proxy[j] else 'DEB'} #{k + 1}"
                   for k, j in enumerate(kept)],
            category=FRAGMENT_CATEGORY,
            mass_kg=res.mass_kg[kept], radius_m=res.lc_m[kept] / 2.0,
            elements=el.take(kept), t_ref=t, t_created=t,
            parent_event=event_id, parent_ids=(int(id_a), int(id_b)),
            am_m2_per_kg=res.am_m2_per_kg[kept],
            maneuverable=~is_proxy[kept],
            source_class="debris",
            source_kind=["proxy" if is_proxy[j] else "sbm_fragment" for j in kept],
            mass_source=["proxy" if is_proxy[j] else "sbm" for j in kept],
        )

    if not res.catastrophic:
        target_row = row_a if a_is_target else row_b
        survivor = survivor_id_for(event_id)
        s_el, _ = orbits.state_to_elements(r_t, v_cm)
        table.add(
            [survivor], names=f"{table.names[target_row]} [REMNANT]",
            category=table.category[target_row], mass_kg=res.remnant_mass_kg,
            am_parent_type=table.am_parent_type[target_row],
            radius_m=table.radius_m[target_row], elements=s_el, t_ref=t, t_created=t,
            parent_event=event_id, parent_ids=(int(id_a), int(id_b)),
            source_class=table.source_class[target_row], source_kind="survivor",
            mass_source="survivor",
        )
        untracked = 0.0

    delta_v_diagnostics = _delta_v_diagnostics(
        kick_vectors, dv, res.mass_kg, res.am_m2_per_kg, energy_cm,
        res.dv_energy_scale, catastrophic=bool(res.catastrophic))
    delta_v_diagnostics.update(_cm_frame_diagnostics(
        velocity, v_cm, res.mass_kg, energy_cm, cap_kms=res.dv_cap_kms,
        reservoir_velocity_kms=reservoir_velocity,
        reservoir_mass_kg=reservoir_mass,
    ))
    delta_v_diagnostics.update({
        "sbm_sampled_cm_kick_speed_mps": _speed_statistics(
            raw_sbm_cm_kicks, sampled_masses
        ),
        "sbm_sampled_cm_kick_direction_resultant": _direction_resultant(
            raw_sbm_cm_kicks
        ),
        "sbm_sampled_cm_kick_direction_tensor": _direction_tensor_diagnostics(
            raw_sbm_cm_kicks
        ),
        "post_cloud_local_kick_direction_resultant": _direction_resultant(
            kick_vectors
        ),
        "post_cloud_local_kick_direction_tensor": _direction_tensor_diagnostics(
            kick_vectors
        ),
        "parent_relative_delta_v_direction_resultant": _direction_resultant(dv),
    })
    cap_applicable = res.dv_cap_kms is not None
    cap_applied = bool(res.dv_cap_applied or cm_cap_scale < 1.0 or (clipped and sum(clipped)))
    final_max_delta_v_kms = float(np.linalg.norm(relative, axis=1).max()) if len(relative) else 0.0
    final_max_parent_relative_delta_v_kms = (
        float(np.linalg.norm(dv, axis=1).max()) if res.catastrophic and len(dv) else
        (0.0 if res.catastrophic else None)
    )
    cap_tolerance_kms = (
        max(1e-12, abs(float(res.dv_cap_kms)) * 1e-12)
        if cap_applicable else None
    )
    final_max_cm_frame_state_speed_kms = float(
        delta_v_diagnostics["cm_frame_hypervelocity_cap_max_speed_kms"]
    )
    cap_violation = bool(
        cap_applicable and delta_v_diagnostics["cm_frame_hypervelocity_cap_violation"]
    )
    if hypervelocity_threshold is None:
        cap_status = "disabled"
    elif not cap_applicable:
        cap_status = "not_applicable_below_threshold"
    elif cap_applied:
        cap_status = "applied"
    else:
        cap_status = "not_needed"

    delta_v_diagnostics.update({
        "am_model": config.am_model,
        "am_model_effective": res.am_model_effective,
        "am_parent_types": [body_a.am_type, body_b.am_type],
        "sampled_count_above_cap_before": res.dv_count_above_cap_before,
        "sampled_fraction_above_cap_before": (
            res.dv_count_above_cap_before / sampled_fragment_count if sampled_fragment_count else 0.0
        ),
        "hypervelocity_cap_kms": float(res.dv_cap_kms) if cap_applicable else None,
        "hypervelocity_cap_applicable": bool(cap_applicable),
        "hypervelocity_cap_status": cap_status,
        "hypervelocity_cap_applicability_basis": (
            "v_rel_kms > hypervelocity_threshold_kms"
        ),
        "hypervelocity_cap_applied": cap_applied,
        "hypervelocity_cap_violation": cap_violation,
        "hypervelocity_cap_tolerance_kms": cap_tolerance_kms,
        "hypervelocity_cap_margin_kms": (
            delta_v_diagnostics["cm_frame_hypervelocity_cap_margin_kms"]
            if cap_applicable else None
        ),
        "cloud_cm_frame_cap_scale": float(cm_cap_scale),
        "cloud_cm_frame_cap_policy": "local_kicks_first" if res.catastrophic else None,
        "hypervelocity_threshold_kms": hypervelocity_threshold,
        "sampled_max_delta_v_before_cap_kms": float(res.dv_max_before_cap_kms),
        "sampled_max_delta_v_after_sbm_cap_kms": float(res.dv_max_after_cap_kms),
        "hypervelocity_cap_factor": float(fr.HYPERVELOCITY_DV_CAP_FACTOR),
        "hypervelocity_cap_reference": "pre-impact two-parent centre-of-mass velocity",
        "final_max_delta_v_kms": final_max_delta_v_kms,
        "final_max_cm_frame_state_speed_kms": final_max_cm_frame_state_speed_kms,
        "final_max_parent_relative_delta_v_kms": final_max_parent_relative_delta_v_kms,
    })
    if config.am_laws:
        delta_v_diagnostics["am_laws_experimental"] = {
            str(k): dict(v) for k, v in config.am_laws.items()}
    if config.dv_law is not None:
        delta_v_diagnostics["dv_law_experimental"] = dict(config.dv_law)
    if clipped is not None:     # V3 only, so V1/V2 reports stay unchanged
        delta_v_diagnostics.update({
            "velocity_cap_policy": config.velocity_cap,
            "cloud_cm_frame_fragments_limited": int(sum(clipped)),
            "cloud_cm_frame_cap_policy": "per_fragment_projection" if res.catastrophic else None,
        })
    delta_v_diagnostics.update({
        "residual_remnants": {
            "enabled": config.track_residual_remnants,
            "max_proxy_fraction": config.max_proxy_fraction,
            "applicable": bool(res.catastrophic),
            "model": "self_similar_parent_proxy_v1",
            "parents": proxy_audit,
            "created_count": proxy_count,
            "created_mass_kg": float(res.mass_kg[is_proxy].sum()),
            "retained_ids": frag_ids[is_proxy[kept]].tolist(),
            "retained_mass_kg": float(res.mass_kg[is_proxy & keep].sum()),
            "reentered_count": int(np.sum(is_proxy & bound & ~perigee_ok)),
            "escaped_count": int(np.sum(is_proxy & ~bound)),
            "lost_mass_kg": float(res.mass_kg[is_proxy & ~keep].sum()),
        },
        "sampled_fragments": int(sampled_fragment_count),
        "assigned_sbm_fragments": int(n - proxy_count),
        "assigned_fragments": int(n),
        "assignment_untracked_count": int(assignment_rejected),
        "retained_in_orbit": int(len(kept)),
        "reentered": reentered,
        "escaped": escaped,
    })

    table.destroy([row_a, row_b], t)

    return BreakupEvent(
        event_id=event_id, t=float(t), id_a=int(id_a), id_b=int(id_b),
        name_a=str(table.names[row_a]), name_b=str(table.names[row_b]),
        mass_a_kg=m_a, mass_b_kg=m_b,
        position_km=np.array(r_t), separation_km=float(np.linalg.norm(r_a - r_b)),
        v_rel_kms=v_rel, v_cm_kms=np.array(v_cm),
        catastrophic=bool(res.catastrophic), energy_j=float(res.energy_j), emr_jg=float(res.emr_jg),
        l_min_m=l_min, n_expected=int(res.n_expected), seed=seed,
        fragment_ids=frag_ids, fragment_origin_ids=origin[kept],
        fragment_dv_kms=dv[kept], fragment_mass_kg=res.mass_kg[kept], fragment_lc_m=res.lc_m[kept],
        survivor_id=survivor,
        tracked_mass_kg=float(res.mass_kg[kept].sum()),
        untracked_mass_kg=float(untracked),
        reentered_count=reentered, escaped_count=escaped,
        lost_mass_kg=float(res.mass_kg[~keep].sum()) if n else 0.0,
        cm_energy_before_j=float(energy_cm), cm_energy_after_j=energy_after,
        cloud_bulk_scale=bulk_scale,
        untracked_parent_mass_kg=tuple(map(float, remaining)) if remaining is not None else None,
        untracked_parent_velocity_kms=centres,
        assignment_untracked_count=assignment_rejected,
        cm_momentum_error_kg_kms=momentum_error,
        delta_v_diagnostics=delta_v_diagnostics,
        survivor_mass_kg=float(res.remnant_mass_kg) if survivor is not None else 0.0,
        reentered_mass_kg=float(res.mass_kg[bound & ~perigee_ok].sum()) if n else 0.0,
        escaped_mass_kg=float(res.mass_kg[~bound].sum()) if n else 0.0,
    )
