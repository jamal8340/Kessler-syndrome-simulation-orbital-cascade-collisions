"""Read-only orbit diagnostics and bounded prediction in the model's own dynamics."""
from __future__ import annotations
import numpy as np
from . import orbits, drag
from .earth import earth_rotation_at


def _ellipse(tb, row, t):
    if not tb.is_alive(row, t):
        return []
    el = tb.elements_at(t, [row])
    if not (np.isfinite(el.a[0]) and el.a[0] > 0 and 0 <= el.e[0] < 1
            and orbits.perigee_radius(el)[0] >= orbits.R_MEAN):
        return []
    n = 257
    repeated = el.take(np.zeros(n, dtype=int))
    repeated.m = el.m[0] + np.linspace(0, 2*np.pi, n)
    points, _ = orbits.elements_to_state(repeated, 0., with_j2=False)
    return points.tolist()


def _elements_at_times(tb, row, times):
    """Vectorised propagation for a single row across prepared history segments."""
    times = np.asarray(times, dtype=float)
    el = orbits.rebase(tb.elements.take(np.full(len(times), row, dtype=int)),
                       times - tb.t_ref[row])
    if np.isfinite(tb.orbit_history.latest[row, drag.START]):
        rows = np.array([row], dtype=int)
        segments = np.array([tb.orbit_history.at(tb.ids, rows, t)[0] for t in times])
        use = np.isfinite(segments[:, drag.START])
        if use.any():
            current = drag.segment_elements(segments[use], times[use])
            for field in orbits.Elements.FIELDS:
                getattr(el, field)[use] = getattr(current, field)
    return el


def _states_at(tb, row, times):
    # With no drag segments use the original epoch, preserving legacy ndot phase.
    if not np.isfinite(tb.orbit_history.latest[row, drag.START]):
        el = tb.elements.take(np.full(len(times), row, dtype=int))
        return orbits.elements_to_state(el, times - tb.t_ref[row])[0]
    return orbits.elements_to_state(_elements_at_times(tb, row, times), 0.)[0]


def _history(tb, row, start, stop):
    if stop < start or not tb.is_alive(row, start):
        return []
    times = np.linspace(start, stop, 65) if stop > start else np.array([start])
    e = _elements_at_times(tb, row, times)
    return np.column_stack((times, orbits.perigee_radius(e) - orbits.R_MEAN,
                            orbits.apogee_radius(e) - orbits.R_MEAN)).tolist()


def _termination(sim, row, oid):
    """Subpoint of model removal, not a prediction of surface impact."""
    t = sim.reentries.get(oid)
    if t is None:
        return None
    result = {"t_s": float(t), "kind": "perigee_threshold", "lat_deg": None,
              "lon_deg": None, "altitude_km": None, "earth_fixed_unit": None,
              "threshold_km": float(sim.drag_config.reentry_altitude_km)}
    before = np.nextafter(t, -np.inf)
    if before < 0 or not sim.table.is_alive(row, before):
        return result  # no valid pre-removal state (e.g. immediate loss at epoch)
    r = sim.table.states(before, [row])[0][0]
    norm = np.linalg.norm(r)
    if not np.isfinite(norm) or norm <= 0:
        return result
    x, y, z = r / norm
    angle = earth_rotation_at(sim, t)
    c, s = np.cos(angle), np.sin(angle)
    fixed = np.array([c*x+s*y, -s*x+c*y, z])
    result.update(lat_deg=float(np.degrees(np.arctan2(fixed[2], np.hypot(*fixed[:2])))),
                  lon_deg=float(np.degrees(np.arctan2(fixed[1], fixed[0]))),
                  altitude_km=float(norm-orbits.R_MEAN), earth_fixed_unit=fixed.tolist())
    return result


def diagnostics(sim, oid: int, t: float, forecast_orbits=1) -> dict:
    if not np.isfinite(t) or t < 0:
        raise ValueError("QA time must be finite and nonnegative")
    if forecast_orbits not in (1, 3, 6) or isinstance(forecast_orbits, bool):
        raise ValueError("qa_orbits must be 1, 3 or 6")
    tb = sim.table
    row = tb.row(oid)
    start = max(0., tb.t_created[row])
    result = {"t_s": float(t), "earth_radius_km": orbits.R_MEAN,
              "orbit_points_km": _ellipse(tb, row, t), "history": [],
              "initial_orbit_points_km": _ellipse(tb, row, start) if start <= t else [],
              "forecast_points_km": [], "forecast_end_s": None, "forecast_history": [],
              "forecast_orbits": int(forecast_orbits),
              "forecast_model": "drag_history" if sim.drag_config is not None else "analytic_no_explicit_drag",
              "reentry": _termination(sim, row, oid)}
    stop = min(t, np.nextafter(tb.t_destroyed[row], -np.inf))
    result["history"] = _history(tb, row, start, stop)
    if tb.is_alive(row, t):
        period = float(orbits.period(tb.elements_at(t, [row]))[0])
        end = min(t + forecast_orbits * period, np.nextafter(tb.t_destroyed[row], -np.inf))
        if sim.drag_time is not None:
            end = min(end, sim.drag_time)
            long_end = min(sim.drag_time, np.nextafter(tb.t_destroyed[row], -np.inf))
            if long_end > t:
                result["forecast_history"] = _history(tb, row, t, long_end)
        if np.isfinite(end) and end > t and period > 0:
            n = max(2, min(385, int(np.ceil((end-t)/period*64))+1))
            times = np.linspace(t, end, n)
            points = _states_at(tb, row, times)
            if np.isfinite(points).all():
                result["forecast_points_km"] = points.tolist()
                result["forecast_end_s"] = float(end)
    return result
