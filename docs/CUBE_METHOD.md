# F2 — Cube-method statistical collision sampling

## Model

This batch runner implements PLAN.md step F2. It does not require Unity.
Positions and velocities come from the existing mean-element/J2 propagator with
optional orbit-averaged drag (enabled in the CLI). Real catalogue/fragment radii
are used, never visual marker sizes. For every unordered eligible pair in a cube
of side L (km), the dimensionless exposure is

```
lambda = |v_a-v_b| [km/s] * pi * ((r_a+r_b) [m] / 1000)^2 * dt [s] / L^3 [km^3]
P_linear = min(1, lambda)
P_poisson = -expm1(-lambda)
```

Linear is the PLAN.md reference; Poisson is an optional comparison, not a cure
for undersampling. `saturated_pairs` counts lambda >= 1 in both modes. If large
exposures are frequent, decrease the step and investigate. `expected_intensity`
is the sum of lambda; `expected_collisions` sums probabilities before resolving
competing hits. Neither is an observed collision count.

## Sampling and chronology

- Default `random`: one uniform sample time within each disjoint time interval,
  weighted by that interval's duration (including the final partial interval).
  Alive-at-sample is the integrand's eligibility indicator; no extra lifetime
  weighting. This estimates the integrated instantaneous pair rate, not exact
  contacts. No claim of unbiased simulated cascades after nonlinear clipping,
  conflict resolution or delayed newborn participation.
- Default `random` grid: translate the entire grid independently by a uniform
  vector in [0,L)^3 on each sample, then group by floor((r+offset)/L). This
  mitigates fixed boundary/phase bias without counting neighbor pairs twice.
  It does not remove all spatial smoothing or sampling bias.
- Compare with `--sampling endpoint --grid fixed` (legacy-style right endpoint;
  endpoint mode excludes births after the interval start). It is not guaranteed
  to reproduce the superseded F2.0's RNG sequence.
- Independent seeded NumPy streams for time, grid, pair draws/conflict order,
  and breakup seeds. Sort by object ID within cells; one Bernoulli draw per pair.
  Disjoint accepted pairs are chosen in random order: no object collides twice in
  one sample. Record raw draws and conflict rejections. This approximates competing
  risks; it is not a continuous-time event simulation.
- Advance drag only up to the sample time; apply ordinary `trigger_breakup`
  there; then advance drag to the end of the interval. Do not rewind committed
  history. Newborns from this sample are not tested until a later interval.
- Default one-day sibling cooldown: same nonnegative parent_event and either
  age below 86400 s excludes the pair. This includes remnants, not original
  catalogue objects. After expiry the pair becomes eligible. `--include-siblings`
  or `--sibling-cooldown-s 0` disables the filter. The one-day value is a provisional
  numerical assumption for correlated young clouds, not a calibrated dispersal time.
- A hit is statistical: the existing breakup engine locates it at the heavier
  parent's position even if the parents were kilometres apart at the sample.
  Report origin=statistical_cube, separation, exposure and conditional probability.

## CLI

```sh
uv run python -m kessler_sim.cascade --scenario catalogue --years 0.1 --seed 1 --output results/f2-smoke.json
uv run python -m kessler_sim.cascade --scenario catalogue --years 1 --step-s 21600 --cube-km 10 --seed 2 --output results/f2-6h.json
uv run python -m kessler_sim.cascade --scenario catalogue --years 10 --seed 1 --output results/f2-10y.json
uv run pytest tests/test_cascade.py -v
```

| Flag | Default | Meaning |
|---|---|---|
| --years | 1 | Julian years (365.25 days) from drag start |
| --scenario | catalogue | Existing scenario name/path; start after its last preloaded breakup, or at zero |
| --seed | 1 | F2 randomness; preloaded scenario breakups retain their own seed |
| --cube-km | 10 | Cube side (not a radius) |
| --step-s | 86400 | Interval width, not an integration step of the orbit propagator |
| --sampling | random | random or endpoint |
| --grid | random | random or fixed |
| --probability | linear | linear or poisson |
| --sibling-cooldown-s | 86400 | Temporary same-event exclusion |
| --include-siblings | off | Ignore sibling exclusion |
| --no-stationkeeping | off | Disable ideal maintenance of controlled satellites (intact, active, with propulsion) |
| --failure-rate | 0 | Annual probability that a controlled satellite loses control (no station keeping, no avoidance from then on); 1 = global failure at the start ([EXPERIMENTS.md](EXPERIMENTS.md)) |
| --solar-cycle | none (static table) | low, nominal or high: F10.7 over time from NASA's prediction with NRLMSIS 2.1 densities (ORBIT_VALIDATION.md); recommended `nominal` for multi-year runs |
| --f107 | none (static table) | Constant F10.7, 70–250 sfu, with NRLMSIS 2.1 densities; not with --solar-cycle |
| --density-scale | 1 | Multiply atmospheric density (sensitivity runs) |
| --min-fragment-size-m | scenario default (catalogue 0.1) | Override requested lower fragment size for new sampled events only |
| --max-fragments | scenario default (catalogue 5000) | Override expected fragment-count cap; existing SBM can raise effective minimum; not a hard exact count |
| --progress-every-days | 30 | Status on stderr at tick boundaries, 0 disables |
| --record-every-days | 30 | Report samples at tick boundaries, plus initial/final states |
| --max-objects | 100000 | Stop if live population reaches limit before end (0 disables) |
| --max-catalogue | 250000 | Stop if total historical table rows reach limit before end (0 disables) |
| --output | none | JSON report file, including history and new event summaries |

Limits are **soft stops** checked at tick boundaries, not hard memory bounds;
a busy tick can overshoot them. Exit 2 and `completed=false` indicate a partial
run (initial/final time and reason recorded). No objects are discarded to satisfy
a population limit. Dense cells may still be expensive (quadratic in occupancy);
keep short runs and modest fragment limits while testing. Interruptions/errors
before report completion do not produce a checkpoint. The summary on stdout
stays compact; progress on stderr does not corrupt JSON.

The report includes requested and achieved horizons, seed/config, epoch, drag
parameters, live and total counts, peak live count at tick boundaries, category
counts/mass, collision/re-entry totals, draws/conflicts/exclusions/saturation,
runtime (after sampler setup), history and each new sampled event summary. Initial
alive is after initial drag cleanup; drag_reentries includes that cleanup, but not
immediate breakup losses (reported separately in events). The event list is not a
complete replay: F3 must serialize the catalogue, lifespans, orbit history and
normal breakup events with their fragment arrays. No server/Unity change yet.

## Scientific limitations and validation plan

This implements statistical sampling, not exact conjunction detection. Fixed
or randomly shifted cells, sparse sampling, large exposure, correlation between
fragments, uncertain masses/radii and fragment cap can bias the result. No
collision avoidance, finite mission lifetimes or launches; solar-cycle variation
only with `--solar-cycle`.
Station keeping is not collision avoidance. No empirical calibration is claimed.
Do not tune inputs to force a cascade.

Before interpreting results, compare ensembles at cube sides 5/10/20 km and
steps 1h/6h/1d (optionally 5d as a coarse sensitivity run); vary sibling cooldown,
fragment thresholds, seed and probability model. Compare both means and spread
of collisions, population and mass, check saturation/conflict counts, runtime,
and stopped runs separately. The PLAN.md 10-year full-catalogue benchmark remains
an acceptance target, not guaranteed feasible for every configuration.
