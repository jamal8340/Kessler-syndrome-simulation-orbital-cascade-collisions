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
                     am_m2_per_kg=tb.am_m2_per_kg[selected], am_parent_type='SC')
    rows = np.r_[initial, new]
    starts = np.r_[np.full(len(initial),start),births]
    ends = np.r_[start+age.random(len(initial))*policy.lifetime*YEAR,
                 births+policy.lifetime*YEAR]
    failures = starts + failure_times(len(rows), policy.annual_failure, stream(4))
    failed = failures < ends
    removed = (~failed) & (disposal.random(len(rows)) < policy.disposal)
    abandoned = (~failed) & ~removed
    tb.t_failure[rows[failed]] = failures[failed]
    tb.t_retired[rows[abandoned]] = ends[abandoned]
    tb.destroy(rows[removed], ends[removed])
    sim.failure_config = dict(annual_probability=policy.annual_failure, seed=seed,
                              start_s=start, satellites=len(rows), scope="controlled LEO incl. deployments")
    # Keep planned disposal times separate so earlier collisions are never counted as disposals.
    return new, rows[removed], ends[removed], rows[abandoned]
