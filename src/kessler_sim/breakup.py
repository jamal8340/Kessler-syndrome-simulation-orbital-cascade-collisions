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

FRAGMENT_ID_BASE = 1_000_000
FRAGMENT_IDS_PER_EVENT = 100_000


@dataclass
class BreakupConfig:
    seed: int = 42
    l_min_m: float = fr.L_MIN_DEFAULT_M
    max_fragments: int = 5000
    reentry_altitude_km: float = 150.0
    hypervelocity_threshold_kms: float | None = fr.HYPERVELOCITY_THRESHOLD_KMS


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
                      max_delta_v_kms=None, return_cap_scale=False):
    """Keep the SBM kick dispersion when possible, paying for it from bulk energy.

    Per-cloud centring makes the kick/bulk cross term zero. The same bulk scale
    applies to both clouds, including their untracked mass, preserving total momentum.
    The model does not resolve material heating, fracture work or ejecta below L_min.
    """
    kicks = kicks.copy()
    for side in range(2):
        sel = owner == side
        if sel.any():
            kicks[sel] -= np.sum(masses[sel, None] * kicks[sel], axis=0) / masses[sel].sum()
    kick_energy = _kinetic_j(masses, kicks)
    # F9.1 already caps the raw CM kicks; the second check also protects this helper.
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
    if max_delta_v_kms is not None and len(masses):
        parent_delta_v = velocity - parent_velocities[owner]
        max_parent_delta_v = float(np.linalg.norm(parent_delta_v, axis=1).max())
        if max_parent_delta_v > max_delta_v_kms:
            cap_scale = max_delta_v_kms / max_parent_delta_v
            # Contract each complete cloud (tracked fragments and its reservoir)
            # toward its original parent velocity. Since this interpolates between
            # two globally momentum-conserving states, total momentum is preserved
            # and CM kinetic energy cannot exceed the pre-impact budget.
            velocity = parent_velocities[owner] + cap_scale * parent_delta_v
            centres = parent_velocities + cap_scale * (centres - parent_velocities)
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
    l_min = capped_l_min(m_a, m_b, v_rel, l_min, min(cap, FRAGMENT_IDS_PER_EVENT - 1))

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
    body_a = fr.Body(m_a, float(table.radius_m[row_a]), tuple(v_a))
    body_b = fr.Body(m_b, float(table.radius_m[row_b]), tuple(v_b))
    res = fr.simulate_collision(
        body_a, body_b, l_min_m=l_min, seed=seed,
        hypervelocity_threshold_kms=hypervelocity_threshold)

    v_cm = res.v_cm_kms
    parent_masses = np.array([m_a, m_b])
    parent_velocities = np.array([v_a, v_b])
    energy_cm = 0.5e6 * (m_a * m_b / (m_a + m_b)) * v_rel ** 2
    sampled_fragment_count = res.n_fragments
    untracked = res.remnant_mass_kg
    survivor = None
    bulk_scale = None
    remaining = None
    cloud_cap_scale = 1.0
    centres = None
    assignment_rejected = 0

    if res.catastrophic:
        owner, remaining = _assign_to_parents(res.mass_kg, m_a, m_b)
        accepted = owner >= 0
        assignment_rejected = int(np.sum(~accepted))
        owner = owner[accepted]
        # A sampled piece that cannot fit either parent is represented by the
        # untracked reservoir, not by a negative mass or an impossible attribution.
        for attr in ("mass_kg", "lc_m", "am_m2_per_kg", "velocity_kms"):
            setattr(res, attr, getattr(res, attr)[accepted])
        velocity, centres, bulk_scale, cloud_cap_scale = _cloud_velocities(
            res.mass_kg, res.velocity_kms - v_cm, owner, parent_masses,
            parent_velocities, v_cm, energy_cm, max_delta_v_kms=res.dv_cap_kms,
            return_cap_scale=True)
        kick_vectors = velocity - centres[owner]
        origin = np.array([id_a, id_b], dtype=np.int64)[owner]
        # Wire semantics: actual velocity change relative to original parent.
        dv = velocity - parent_velocities[owner]
        untracked = float(remaining.sum())
        reservoir_mass, reservoir_velocity = remaining, centres
    else:
        velocity = res.velocity_kms
        kick_vectors = velocity - v_cm
        dv = velocity - v_cm
        origin = np.full(res.n_fragments, int(id_a if a_is_target else id_b), dtype=np.int64)
        reservoir_mass = np.array([res.remnant_mass_kg])
        reservoir_velocity = v_cm[None, :]

    n = res.n_fragments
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
            names=[f"{name_of[int(o)]} DEB #{k + 1}" for k, o in enumerate(origin[kept])],
            category=FRAGMENT_CATEGORY,
            mass_kg=res.mass_kg[kept], radius_m=res.lc_m[kept] / 2.0,
            elements=el.take(kept), t_ref=t, t_created=t,
            parent_event=event_id, parent_ids=(int(id_a), int(id_b)),
            am_m2_per_kg=res.am_m2_per_kg[kept],
        )

    if not res.catastrophic:
        target_row = row_a if a_is_target else row_b
        survivor = survivor_id_for(event_id)
        s_el, _ = orbits.state_to_elements(r_t, v_cm)
        table.add(
            [survivor], names=f"{table.names[target_row]} [REMNANT]",
            category=table.category[target_row], mass_kg=res.remnant_mass_kg,
            radius_m=table.radius_m[target_row], elements=s_el, t_ref=t, t_created=t,
            parent_event=event_id, parent_ids=(int(id_a), int(id_b)),
        )
        untracked = 0.0

    delta_v_diagnostics = _delta_v_diagnostics(
        kick_vectors, dv, res.mass_kg, res.am_m2_per_kg, energy_cm,
        res.dv_energy_scale, catastrophic=bool(res.catastrophic))
    cap_applicable = res.dv_cap_kms is not None
    cap_applied = bool(res.dv_cap_applied or cloud_cap_scale < 1.0)
    final_max_delta_v_kms = float(np.linalg.norm(dv, axis=1).max()) if len(dv) else 0.0
    cap_tolerance_kms = (
        max(1e-12, abs(float(res.dv_cap_kms)) * 1e-12)
        if cap_applicable else None
    )
    cap_violation = bool(
        cap_applicable
        and final_max_delta_v_kms > float(res.dv_cap_kms) + cap_tolerance_kms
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
            float(res.dv_cap_kms) - final_max_delta_v_kms if cap_applicable else None
        ),
        "cloud_parent_relative_cap_scale": float(cloud_cap_scale),
        "hypervelocity_threshold_kms": hypervelocity_threshold,
        "sampled_max_delta_v_before_cap_kms": float(res.dv_max_before_cap_kms),
        "sampled_max_delta_v_after_sbm_cap_kms": float(res.dv_max_after_cap_kms),
        "hypervelocity_cap_factor": float(fr.HYPERVELOCITY_DV_CAP_FACTOR),
        "hypervelocity_cap_reference": (
            "original parent velocity" if res.catastrophic else "centre-of-mass velocity"
        ),
        "final_max_delta_v_kms": final_max_delta_v_kms,
        "final_max_parent_relative_delta_v_kms": (
            final_max_delta_v_kms
            if res.catastrophic else None
        ),
    })
    delta_v_diagnostics.update({
        "sampled_fragments": int(sampled_fragment_count),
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
    )
