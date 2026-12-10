# F3: controlled cascade and Unity playback

## Run

```sh
uv run python -m kessler_sim.cascade --years 0.1 --seed 1 --replay --pause-at-events --output results/cascade-demo.json
uv run python -m kessler_sim.cascade --years 1 --initial-impact --seed 1 --replay --pause-at-events --output results/cascade-impact.json
```

The same Cube/drag batch computation runs first. `--replay` then serves the
computed history in memory, using the F1 preview protocol plus optional cascade
metadata. Unity can seek in either direction. Stop the previous server first;
start Unity after the `Replay ready` message. Do not use the normal server to
view this run. Playback is read-only. The existing F1 client is compatible;
the F3 Unity patch adds generation labels, accurate time-dependent collision
counts, next-event navigation, partial-run labels and lazy pooled views.

Playback defaults to paused, one simulated day per real second and five binary
frames per second; `--speed`, `--rate`, `--play` and `--pause-at-events` affect
only playback, not collision sampling. Pause-at-events stops on forward clock
advance at each distinct event time; seeking does not pause at intervening
collisions. Resume moves on. In Unity's Statistics tab select an event and use
`Przed (−1 min)` then Start to watch it at a slower speed, or seek directly to
its time. Long jumps are not intended to show every explosion animation.

The report JSON contains statistics and event summaries, not a complete saved
replay. At present closing Python discards the in-memory playback; rerun the
same command and seed to reproduce it on the same catalogue/code/environment.
An independently loadable, versioned archive is the next F3 step.

## Controlled initial collision

`--initial-impact` adds two synthetic objects to a fresh full catalogue, on
intersecting circular orbits at the specified altitude; they collide at t=600 s.
Their actual velocities at the crossing determine the relative speed. No real
satellite is selected as a target; this is a hypothetical experiment. The
simulation applies drag from the impact time, as for other preloaded scenarios.
`--years` counts from that time. Replay includes the preceding ten minutes.

Default masses 9000/1000 kg, radii 2.5/1.5 m, altitude 800 km, relative speed
10 km/s, independent impact seed 42. Change via `--impact-mass-a-kg`,
`--impact-mass-b-kg`, `--impact-radius-a-m`, `--impact-radius-b-m`,
`--impact-altitude-km`, `--impact-speed-kms`, `--impact-seed`. Fragment size
and expected cap use the existing `--min-fragment-size-m` and `--max-fragments`
options for both the initial and subsequent events. The cap may increase the
effective size floor; it is not a hard realized count cap.

## Interpretation

G1 = two original objects, G2+ = at least one collision-created object
(fragment or remnant), with generation one plus maximum parent-event generation.
`descendant_collisions` counts sampled events involving collision-created
objects; `initial_descendant_collisions` counts those causally descended from a
preloaded event. `secondary_collisions` retains its F2 meaning: all sampled hits,
not just descendant events. `initial_event_details` stores the initial events.
A statistical hit is not an exact conjunction: the existing fragmentation model
places fragments at the heavier parent's position at the sample time. Separation
is reported and the Unity patch labels this explicitly.

`--active-pair-avoidance` (default 0.9 for CLI, range 0..1) is an **uncalibrated sensitivity
parameter**: multiplies the Cube intensity of a pair of two controlled
satellites (intact, active, with propulsion, not failed: `ObjectTable.controlled`)
by (1 - value). It neither models actual maneuvers nor changes the
orbits; active/debris and passive pairs are unchanged. At 0 the F2 collision
model is unchanged. The reported expected intensity/probability is after the
factor. Do not interpret 0.9 as a measured operational avoidance rate. Use a
baseline and a sweep of assumptions, and validate by category and altitude.
Station keeping is separate. Satellites can lose control with `--failure-rate`
(annual probability, [EXPERIMENTS.md](EXPERIMENTS.md)); no new launches or
mission ends are simulated. The initial catalogue masses/radii remain estimates.

## Performance and limits

Start with 0.1 or 1 year, 24-hour sampling and a 10 km cube. A daily step is a
statistical quadrature interval, not physical movement or a rendering frame.
Use multiple seeds and compare smaller steps before drawing conclusions. Limits
`--max-objects` and `--max-catalogue` stop after a tick rather than deleting
objects. Partial playback is bounded by the actual end time. Use `--rate 2`
if rendering or transport is slow; this does not change physics. The F3 Unity
patch pools visible views, omits shadows for satellite dots and avoids redundant
position updates; it does not reduce the simulated population. GPU instancing,
archive compression, and profiling with real Unity are still needed for much
larger runs.

### Interactive launcher

Run `uv run python -m kessler_sim.launcher` and select a mode. Stop the
previous backend first; Ctrl+C during playback returns to the menu. Unity
reconnects on the same port. The CLI default is now 0.9 for intact active pairs;
use `--active-pair-avoidance 0` to reproduce F2/F3 baseline experiments. The
low-level `CubeConfig()` default remains zero for API compatibility. The menu
uses 40,000 live / 70,000 historical object limits and marks partial runs.
