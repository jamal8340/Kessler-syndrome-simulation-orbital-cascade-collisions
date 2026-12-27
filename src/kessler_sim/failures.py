"""Loss of control of active satellites: the failure-rate axis of the experiments.

A controlled satellite (``ObjectTable.controlled``: intact, category active, with propulsion,
not failed yet) keeps its orbit (ideal station keeping) and takes part in collision avoidance.
Each one loses control independently with an annual probability p: the time to failure is
exponential with rate -ln(1 - p) per year, counted from the start of the run, so a fraction
p of the satellites fails within each year. p = 1 is a global failure at the start. From its
failure on, a satellite is passive: drag lowers its orbit and it no longer avoids collisions.

Constant rate, no ageing, no repairs, no replacement launches.
"""
from __future__ import annotations

import numpy as np

YEAR = 365.25 * 86400.0
# Random stream 4 of the run seed (streams 0-3 belong to cascade.CascadeSampler).
_STREAM = 4


def failure_times(n: int, annual_probability: float, rng, start_s: float = 0.0) -> np.ndarray:
    """Times [s] at which n satellites lose control; inf for never."""
    p = float(annual_probability)
    if not np.isfinite(p) or not 0.0 <= p <= 1.0:
        raise ValueError("annual failure probability must be within 0-1")
    if p == 0.0:
        return np.full(n, np.inf)
    if p == 1.0:
        return np.full(n, float(start_s))
    mean_s = YEAR / -np.log1p(-p)
    return float(start_s) + rng.exponential(mean_s, n)


def schedule_failures(sim, annual_probability: float, *, seed: int, start_s: float = 0.0) -> dict:
    """Draw failure times of the satellites controlled at start_s; call before enable_drag.

    Reproducible for a given seed and catalogue. Returns (and stores as sim.failure_config)
    the settings and the number of satellites concerned.
    """
    if sim.drag_config is not None:
        raise ValueError("schedule failures before enabling drag (station keeping ends at failure)")
    if not isinstance(seed, (int, np.integer)) or seed < 0:
        raise ValueError("seed must be a nonnegative integer")
    tb = sim.table
    rows = np.flatnonzero(tb.alive_mask(start_s) & tb.controlled(start_s))
    rng = np.random.default_rng(np.random.SeedSequence(int(seed), spawn_key=(_STREAM,)))
    tb.t_failure[rows] = failure_times(len(rows), annual_probability, rng, start_s)
    tb.version += 1
    sim.failure_config = dict(annual_probability=float(annual_probability), seed=int(seed),
                              start_s=float(start_s), satellites=int(len(rows)))
    return sim.failure_config


def failed_by(table, t: float) -> int:
    """Satellites that lost control by time t while still in orbit (not destroyed before)."""
    return int(np.count_nonzero((table.t_failure <= t) & (table.t_failure < table.t_destroyed)))
