"""Finite LEO service, disposal and hypothetical launches used only by the study."""
from dataclasses import dataclass

import numpy as np

from . import orbits
from .breakup import FRAGMENT_ID_BASE
from .failures import failure_times, YEAR


@dataclass(frozen=True)
class Missions:
    lifetime: float = 7.
    disposal: float = .90
    annual_failure: float = .01
    launches: int = 0
    launch_years: int = 10

    def __post_init__(self):
        if not np.isfinite(self.lifetime) or self.lifetime <= 0:
            raise ValueError("invalid lifetime")
        if not 0 <= self.disposal <= 1 or not 0 <= self.annual_failure <= 1:
            raise ValueError("invalid probability")
        if any(not isinstance(x, int) or x < 0 for x in (self.launches, self.launch_years)):
            raise ValueError("invalid launch schedule")


def schedule(sim, policy, seed, start):
    """Residual lifetime U(0,L) for incumbents. New deployments in annual midyear cohorts."""
    if sim.drag_config is not None:
        raise ValueError("schedule missions before drag")
    tb = sim.table
    initial = np.flatnonzero(tb.alive_mask(start) & tb.controlled(start))
    el = tb.elements_at(start, initial)
    initial = initial[(el.a <= orbits.R_MEAN+2000) &
                      (orbits.perigee_radius(el) > orbits.R_MEAN+sim.config.reentry_altitude_km)]
    def stream(index):
        return np.random.default_rng(np.random.SeedSequence(seed, spawn_key=(index,)))
    age, disposal, template, angles = (stream(k) for k in range(5,9))
    n = policy.launches*policy.launch_years
    if n and not len(initial):
        raise ValueError("no controlled LEO templates")
    if n > FRAGMENT_ID_BASE-1:
        raise ValueError("too many new satellites for the reserved ID space")
    births = start + YEAR * np.repeat(np.arange(policy.launch_years)+.5, policy.launches)
    new = np.array([], dtype=int)
    if n:
        ids = np.arange(FRAGMENT_ID_BASE-1, 0, -1, dtype=np.int64)
        ids = ids[~np.isin(ids, tb.ids)][:n]
        if len(ids) != n:
            raise ValueError("insufficient free satellite IDs")
        selected = template.choice(initial, n)
        orbit = tb.elements_at(start,selected)
        orbit.raan, orbit.m = angles.uniform(0.,2*np.pi,(2,n))
        orbit.ndot[:] = 0
        new = tb.add(ids, [f'SYNTHETIC-{oid}' for oid in ids], 'active', tb.mass_kg[selected],
                     tb.radius_m[selected], orbit, t_ref=births, t_created=births,
                     am_m2_per_kg=tb.am_m2_per_kg[selected], am_parent_type='SC',
                     source_class='active_payload', source_kind='launch',
                     mass_source=tb.mass_source[selected])
    rows = np.r_[initial, new]
    starts = np.r_[np.full(len(initial),start),births]
    ends = np.r_[start+age.random(len(initial))*policy.lifetime*YEAR,
                 births+policy.lifetime*YEAR]
    failures = starts + failure_times(len(rows), policy.annual_failure, stream(4))
    failed = failures < ends
    u_disposal = disposal.random(len(rows))
    removed = (~failed) & (u_disposal < policy.disposal)
    abandoned = (~failed) & ~removed
    tb.t_failure[rows[failed]] = failures[failed]
    tb.t_retired[rows[abandoned]] = ends[abandoned]
    tb.destroy(rows[removed], ends[removed])
    sim.failure_config = dict(annual_probability=policy.annual_failure, seed=seed,
                              start_s=start, satellites=len(rows), scope="controlled LEO incl. deployments")
    # Record of the draws for the V4 mission outcomes; nothing is drawn again.
    sim.mission_plan = dict(
        id=tb.ids[rows].copy(), start=starts, planned_end=ends, failure=failures, u_disposal=u_disposal,
        cohort=np.r_[np.full(len(initial), -1), np.repeat(np.arange(policy.launch_years), policy.launches)],
        disposal=policy.disposal)
    # Keep planned disposal times separate so earlier collisions are never counted as disposals.
    return new, rows[removed], ends[removed], rows[abandoned]


# ---------------------------------------------------------------- active debris removal (V4)
ADR_PERIGEE_KM, ADR_APOGEE_KM = 150., 2000.


def select_adr_targets(tb, t, k, *, excluded_ids=()):
    """The k heaviest passive original rocket bodies wholly in LEO at time t.

    Uses the state at t only, no random draws. Returns (rows in rank order, pool size,
    rocket bodies excluded for a missing or non-positive mass).
    """
    rows = tb.alive_rows(t)
    rows = rows[(tb.source_kind[rows] == 'catalogue') & (tb.source_class[rows] == 'rocket_body')
                & (tb.parent_event[rows] == -1) & ~tb.controlled(t, rows)]
    if len(excluded_ids):
        rows = rows[~np.isin(tb.ids[rows], np.asarray(excluded_ids))]
    if len(rows):
        el = tb.elements_at(t, rows)
        rows = rows[(orbits.perigee_radius(el) - orbits.R_MEAN > ADR_PERIGEE_KM)
                    & (orbits.apogee_radius(el) - orbits.R_MEAN <= ADR_APOGEE_KM)]
    mass = tb.mass_kg[rows]
    usable = np.isfinite(mass) & (mass > 0)
    pool = rows[usable]
    ranked = pool[np.lexsort((tb.ids[pool], -tb.mass_kg[pool]))]
    return ranked[:k], len(pool), int(np.sum(~usable))


def apply_adr(sim, t, k, *, year):
    """Remove the targets at t: no fragments, no re-entry record; log each removal."""
    tb = sim.table
    plan = getattr(sim, 'mission_plan', None)
    planned = () if plan is None else plan['id']
    rows, pool, without_mass = select_adr_targets(tb, t, k, excluded_ids=planned)
    el = tb.elements_at(t, rows) if len(rows) else None
    entry = dict(year=int(year), t=float(t), requested=int(k), pool=int(pool),
                 missing_slots=int(k - len(rows)), excluded_without_mass=without_mass,
                 unknown_class=int(np.sum((tb.source_class[tb.alive_rows(t)] == 'unknown'))),
                 targets=[dict(rank=n + 1, id=int(tb.ids[row]), source_class=str(tb.source_class[row]),
                               mass_source=str(tb.mass_source[row]), mass_kg=float(tb.mass_kg[row]),
                               a_km=float(el.a[n]), e=float(el.e[n]), i_rad=float(el.i[n]))
                          for n, row in enumerate(rows)])
    if len(rows):
        tb.destroy(rows, t)
    if not hasattr(sim, 'adr_log'):
        sim.adr_log = []
    sim.adr_log.append(entry)
    return entry
