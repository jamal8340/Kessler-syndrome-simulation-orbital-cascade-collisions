# F1 — long-term atmospheric drag

## Model and scope

The optional drag model is intended for the statistical cascade (F2 onward), not precise orbit prediction. Existing scenarios and the server retain the legacy model by default. Enable drag only after the last preloaded breakup. No collision radii, fragment model, or protocol format are changed.

For a spherical, non-rotating atmosphere, define B = Cd A/m and drag acceleration = -0.5 rho B |v| v. Cd = 2.2 by default. Fragment A/m comes from the breakup model; when absent, use pi r^2/m from the existing category estimates. For a bound Kepler orbit with semimajor axis a, eccentricity e, and true anomaly nu, energy and angular momentum give:

- da/dt = -B rho v^3 a^2 / mu (all quantities in SI, converted back to km/s in code).
- de/dt = -B rho v (e + cos nu).

The secular rates are time-averaged using 48-point Gauss-Legendre quadrature over eccentric anomaly E in [0, pi], exploiting symmetry and weighting by dM/dE = 1 - e cos E. Circular orbits stay circular. A constant nominal density profile is log-linearly interpolated between tabulated heights from 150–1000 km, clamped below 150 km, extrapolated above 1000 km with the final interval slope. The tabulated densities follow Vallado, *Fundamentals of Astrodynamics and Applications*, 4th ed. (2013); independently accessible numerical reference: https://github.com/lcx366/ATMOS/blob/master/pyatmos/standardatmos/expo.py . The interpolation is our own continuous approximation. The `density_scale` parameter allows sensitivity analysis, not fitting to historical results.

Solar activity (optional): `DragConfig(f107=...)` replaces the static profile with NRLMSIS 2.1 global-mean densities at the same heights for a constant F10.7 of 70–250 sfu (log-density interpolated linearly in F10.7). `DragConfig(solar_cycle="low" | "nominal" | "high")` takes F10.7 at each segment's start and midpoint time from NASA MSFC's prediction (5th/50th/95th percentile, `data/raw/solar/`), anchored in calendar time by the simulation epoch, which `enable_drag` stores in `DragConfig.epoch_jd`. The static table matches roughly 150 sfu; over the next 10 years the nominal cycle is about half as dense at 400–600 km. Comparison with NRLMSIS, sources and lifetimes: [ORBIT_VALIDATION.md](ORBIT_VALIDATION.md). CLI: `--f107` and `--solar-cycle` in `cascade`, `drag_demo` and `drag_preview`; `--density-scale` in `cascade` and `drag_demo`.

Only bound orbits with perigee <= 2000 km are subject to the new model (including eccentric LEO-crossing orbits). Orbits already at or below the re-entry threshold are marked destroyed at activation/birth. Above the scope, passive objects retain the original orbital model. Controlled satellites are handled separately by station keeping. Managed objects replace the legacy catalogue `ndot` at activation, preserving their initial phase. The initial elements and t_ref are never overwritten.

## Ideal station keeping (default)

`DragConfig(stationkeeping=True)` assumes that controlled satellites (intact objects with category `active`, `parent_event == -1` and propulsion, `ObjectTable.controlled`) compensate all atmospheric drag until they fail (`--failure-rate`, [EXPERIMENTS.md](EXPERIMENTS.md); without failures: indefinitely). Their semimajor axis and eccentricity stay constant, legacy `ndot` is disabled at activation, and J2 phase propagation continues. A single open-ended orbital segment preserves the earlier history without repeated computation. The re-entry threshold still takes precedence. This policy also covers active objects outside the drag altitude range; passive objects outside that range retain legacy propagation.

Fragments and remnants created by collisions are always passive, even if a remnant retains the `active` display category. `DragConfig(stationkeeping=False)` restores the original all-passive F1 experiment. A satellite that fails, or has no propulsion (`maneuverable` false in the dataset), becomes passive from that moment. No actual manoeuvres, retirements or replacement launches are modelled. Category `active` with the type table's propulsion flag is a proxy for operational capability, not verified propulsion status. This is an idealized maintained-population experiment, not a 50-year forecast.

## Segments and API

`DragConfig` defaults: 90-day maximum segment, 5 km maximum semimajor axis change, maximum eccentricity change 0.002, and 150 km re-entry threshold. Each packed segment stores start/end time, six mean elements, two constant decay rates, and three secular J2 phase rates at the segment midpoint. Midpoint drag rates are estimated from the preceding rates; the step is shortened as needed. Elements vary continuously across boundaries. The perigee crossing is located by bisection within the linear segment. Position is continuous; velocity is the instantaneous Kepler velocity, not a derivative of the secular interpolation. This is not a high-fidelity trajectory integrator.

```python
from kessler_sim import Simulation, DragConfig, BreakupParams

sim = Simulation.from_catalogue()
sim.enable_drag(DragConfig(), t=0.)
sim.advance_drag(3600.)  # before collision sampling at 3600 s
# event = sim.trigger_breakup(id_a, id_b, 3600., BreakupParams())
sim.advance_drag(86400.)
old = sim.state(0.)      # read-only seek
sim.truncate_after(3600.) # discard future history and re-entries
```

`advance_drag(t)` advances the committed horizon monotonically and returns newly committed `(object_id, time)` re-entries in chronological order. `sim.reentries` maps IDs to committed times (not immediate losses in breakup events). New fragments get segments on the next advance; segments can predict beyond the committed horizon, but predictions do not destroy objects. Always advance drag before using a later time for physics; querying beyond the committed horizon is only a preview and may extrapolate the final planned orbit. `trigger_breakup` rejects future times beyond that horizon. Rewinding with `state`/`object_info` is read-only, whereas `truncate_after` removes later segments and re-entries, revives objects, and removes later breakups. Rewriting before activation disables drag; enable it again explicitly. Drag segment storage is indexed by stable object ID, with vectorized latest-segment access and compact historical arrays. `ObjectTable.elements_at(t, rows)` is the time-aware element accessor.

The server is not yet wired to advance drag or constrain its clock to a computed horizon. Replay/persistence and the batch runner are F3, Unity controls F5. Do not enable drag on the existing live server until those stages are integrated.

## Verification and limitations

```bash
uv run pytest tests/test_drag.py tests/test_stationkeeping.py tests/test_orbit_validation.py -q
uv run pytest
uv run python -m kessler_sim.drag_demo --years 50
uv run python -m kessler_sim.drag_demo --years 50 --solar-cycle nominal
uv run python -m kessler_sim.drag_demo --scenario catalogue --years 10
uv run python -m kessler_sim.drag_demo --scenario catalogue --years 10 --no-stationkeeping
```

Reference fragments: circular at 400 and 800 km, A/m=0.02 m²/kg, Cd=2.2. Nominal 400 km re-entry around 70 days; 800 km survives 50 years. Actual lifetimes depend strongly on solar/geomagnetic activity, altitude, attitude and A/m. The default static atmosphere neglects solar activity (use the optional F10.7 or solar-cycle atmosphere above); all modes neglect the day-night and latitude structure of the atmosphere, storms, winds, atmospheric rotation, actual station-keeping manoeuvres, mission lifetimes, launches, and solar radiation pressure. The catalogue estimates can cause substantial attrition when no station keeping or replacements are modelled; do not interpret drag-only population decline as a forecast. The quadrature and segment tolerances should be checked for sensitivity, especially very eccentric orbits and rapid decay near re-entry where orbit averaging is least reliable. Long-term orbital phase is approximate. The decay of five objects with known mass and area is reproduced within 0.87–1.61× (ISS and Hubble within 6 %) with the solar-activity atmosphere ([ORBIT_VALIDATION.md](ORBIT_VALIDATION.md)); no hindcast of debris lifetimes or cascade collision-rate validation is claimed yet.

## F1-QA.2: orbital tracking and prediction

Both `server` and `drag_preview` accept `object_info` with optional `qa: true`
and `qa_orbits` (1, 3 or 6, default 1). Clients that omit QA receive the original
response. All trajectory calculations remain in Python; the binary state format
is unchanged and diagnostics do not mutate the simulation.

The `qa` object contains:

- `t_s`, `earth_radius_km`, `orbit_points_km` and `initial_orbit_points_km`: a
  timestamp, the spherical radius, and frozen mean ellipses (257 TEME km points)
  at the requested time and at epoch/creation. An ellipse is omitted if absent
  or intersecting the mean Earth.
- `history`: up to 65 `[t_s, perigee_alt_km, apogee_alt_km]` samples since
  epoch/creation, ending at the requested time or just before destruction.
- `forecast_points_km`, `forecast_end_s`, `forecast_orbits`: a propagated track
  starting at the requested time, sampled at up to 64 intervals per nominal
  period (385 points maximum), clipped before known destruction and at the
  committed drag horizon. This is a real propagation in the current model,
  including J2 and the original ndot phase in the ordinary server, or prepared
  drag segments in drag preview. It cannot predict unscheduled collisions.
- `forecast_history`: up to 65 future altitude samples to the committed drag
  horizon or just before destruction. Empty without prepared drag history.
- `forecast_model`: `analytic_no_explicit_drag` or `drag_history`.
- `reentry`: null unless the model has recorded a drag-removal time. Otherwise
  includes `t_s`, `kind: perigee_threshold`, `threshold_km`, `altitude_km`,
  `lat_deg`, `lon_deg` and `earth_fixed_unit`. The last valid TEME position
  is rotated using GMST at removal, yielding a geocentric geographic subpoint
  on the spherical Earth. For immediate removal without a valid prior state,
  the geographic fields are null. This is not the actual point of crossing
  150 km: an eccentric object may be above that altitude when its *perigee*
  reaches the threshold. It is not an atmospheric breakup or impact prediction.

The Unity panel shows the latest diagnostic timestamp (about one selected-object
request per real second). Lines remain snapshots during fast playback. Pause to
compare raw frame and rendered altitudes; exaggerated cloud view suppresses lines
and altitude comparison. For very long decay experiments use the altitude chart
rather than drawing thousands of under-sampled revolutions. Earth-centering,
scale, arc interpolation and marker-size limits are rendering-only corrections.
The ordinary live server does not integrate explicit atmospheric drag or predict
new collisions; use `drag_preview` with a named scenario for long-term drag.

Verification: `uv run pytest tests/test_orbit_qa.py tests/test_orbit_prediction.py -q`.
Tests check analytic and drag propagation, original ndot phase, horizon and
lifetime clipping, future history, model-removal rotation, read-only operation,
and the optional JSON contract on both real WebSocket servers. This is internal
consistency verification, not empirical re-entry validation or exact long-term
orbital-phase certification. The Unity texture/longitude calibration should be
checked in the scene before using the map marker geographically.
