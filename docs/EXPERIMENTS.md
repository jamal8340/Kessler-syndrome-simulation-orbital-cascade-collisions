# Experiments: series of runs over seeds and parameters

`kessler_sim.ensemble` runs many `kessler_sim.cascade` simulations (a grid of option
values × a list of seeds), saves every run and writes one table of results and the
standard plots. It also holds the presets of the planned experiments E1–E5.

> **Status:** the cascade model is not calibrated yet (cube settings and the avoidance
> factor are being verified, see `CUBE_METHOD.md`). Until then series are tests of the
> tools, not results. Put `--note "..."` on such plots.

## Quick start

```bash
# Plan presets: E1 reference, E2 avoidance, E3 failure rate, E4 solar activity, E5 synthetic collision
uv run python -m kessler_sim.ensemble --experiment e3 --seeds 1-10 --workers 4
# The list of runs without computing anything
uv run python -m kessler_sim.ensemble --experiment e5 --seeds 1-10 --dry-run
# Own grid: every combination of the --vary values, each with every seed
uv run python -m kessler_sim.ensemble --name failures_low_sun --seeds 1-5 \
    --vary failure-rate=0,0.05,0.2 --vary solar-cycle=low,high --years 10
# Rebuild tables and plots (e.g. after copying runs from other computers into runs/)
uv run python -m kessler_sim.ensemble --experiment e3 --report-only
```

- Every option that is not the runner's own (above: `--years`) is passed unchanged to
  every run; `uv run python -m kessler_sim.cascade --help` lists them.
- `--vary NAME=V1,V2,...` takes a cascade option without the dashes. `none` leaves the
  option out (its default), switches take `on`/`off`. Several `--vary` make a grid. With a
  preset, `--vary` of the same option replaces the preset values, and other options
  override the preset ones (e.g. `--experiment e1 --years 2`).
- `--seeds 1-10` (default) or `1,4,7`. The seed drives all random draws of a run: collision
  sampling, breakups, failure times and, with `--initial-impact`, the initial breakup
  (`--impact-seed` follows the seed unless given or varied).
- `--workers N` runs N simulations in parallel (default: half the CPUs, at most 4). Each
  run is a separate process; memory: up to ~1.3 GB per run.
- Saved runs are reused: an interrupted series continues where it stopped, and adding
  seeds computes only the new runs. A saved run computed with other options stops the
  series with an error (choose another `--name`, or `--force` to recompute everything).
- Series can be split between computers: each runs some seeds (`--seeds 1-5`,
  `--seeds 6-10`) with the same options, then all `runs/*.json.gz` go into one folder and
  `--report-only` builds the common tables. Runs with different fixed options are refused.

## Presets of the plan

All presets: catalogue scenario, 10 years, fragments from 10 cm (breakup default,
at most 5000 fragments per collision), time-varying nominal solar activity
(`--solar-cycle nominal`, NASA MSFC prediction), daily cube sampling with the cascade
defaults (10 km cube, avoidance factor 0.9), station keeping of controlled satellites,
no failures. Unless stated otherwise, 10–20 seeds per setting are planned.

| Preset | Varied option | Values | Question |
|---|---|---|---|
| `e1` | none | | Reference: collisions, fragments, objects in 10 years |
| `e2` | `active-pair-avoidance` | 0, 0.5, 0.9, 0.99, 0.999 | How much does collision avoidance matter? |
| `e3` | `failure-rate` | 0, 0.01, 0.05, 0.2, 1 | Satellites losing control (1 = global failure) |
| `e4` | `solar-cycle` | low, nominal, high | Orbital conditions: atmosphere density through solar activity |
| `e5` | `impact-altitude-km` × `impact-mass-a-kg` | 500, 700, 800, 1000 × 1000, 9000 | Critical point: one synthetic collision (`--initial-impact`) |

E4 replaces the planned density ×0.5/×1/×2 with the 5th/50th/95th percentile of the solar
cycle prediction (density ratio up to ~10 at 500–800 km, see `ORBIT_VALIDATION.md`);
`--density-scale` remains available for a plain factor.

## Satellite failures (`--failure-rate`)

A satellite is **controlled** (`ObjectTable.controlled`) when it is intact (not a fragment or
a remnant), of category `active`, has propulsion (`maneuverable` in the dataset) and has not
failed yet. Only controlled satellites keep their orbit (ideal station keeping) and take part
in collision avoidance (`--active-pair-avoidance` lowers the collision probability of a pair
of two controlled satellites).

`--failure-rate p` is the annual probability that a controlled satellite loses control. Each
one gets an exponential time to failure with rate −ln(1−p) per year from the start of the
run, so a fraction p fails within each year (p = 0.2: 20 % in the first year, 36 % within
two). p = 1 is a global failure at the start: no station keeping and no avoidance at all.
From its failure on, a satellite is passive: drag lowers its orbit until re-entry (above the
drag model, e.g. in GEO, it keeps its orbit) and it no longer avoids collisions. Failure
times come from their own random stream of the seed, so the same seed gives the same
failures. Constant rate: no ageing, repairs, end-of-life disposal or replacement launches.

Satellites without propulsion (184 Flock and LEMUR CubeSats and the Hubble telescope in the
current dataset, `PHYSICAL_PARAMETERS.md`) are passive from the start, also with
`--failure-rate 0`.

## Output

Folder `results/experiments/<name>/` (or `--out`):

| File | Content |
|---|---|
| `runs/<run>.json.gz` | Full report of one run (as `cascade --output`, gzip), plus its series settings |
| `runs.csv` | One row per run (columns below) |
| `summary.csv` | One row per setting: `runs`, `completed_runs`, `stopped_runs`, and for each metric `_mean`, `_ci95` (half-width of the 95 % confidence interval of the mean, Student t), `_sd`, `_min`, `_median`, `_max` over the seeds |
| `summary.json` | The same with the series settings (fixed options, varied values, seeds) |
| `timeseries.csv` | The curves of the plots: mean, 10th and 90th percentile over the runs and the number of runs at each time |
| `plots/*.png` | Objects ≥ 10 cm over time, cumulative collisions, cumulative G2+ collisions, collisions per year, population by mean altitude at the end, altitudes of the collisions, and the main results against the varied option |

Columns of `runs.csv` (one simulation each):

| Column | Meaning |
|---|---|
| `status`, `completed` | `completed`, or the limit that stopped the run (`max_objects`: 100,000 objects in orbit, `max_catalogue`: 250,000 table rows); `years_to_limit` then gives when |
| `collisions`, `collisions_per_year` | Statistical (cube) collisions during the run; a preloaded collision (`--initial-impact`) is not counted |
| `collisions_first_year`, `collisions_last_year` | Collisions in the first and in the last year: growth of the collision rate |
| `catastrophic` | Collisions that destroyed both objects (energy above 40 J/g, NASA SBM) |
| `g2plus`, `g2plus_share` | Generation 2+: collisions with at least one fragment or remnant of an earlier collision, and their share of all collisions |
| `initial_descendants` | Collisions descending from the preloaded collision (any generation) |
| `children_of_initial` | Collisions directly involving fragments of the preloaded collision: its offspring within the run |
| `children_per_collision` | Mean number of direct offspring per collision within the run. A cascade sustains itself when a collision causes on average at least one more (R ≥ 1); collisions late in the run have had little time, so this is a lower bound |
| `max_generation` | Longest chain of collisions |
| `fragments_created` | Fragments ≥ the minimum size put in orbit by the collisions |
| `initial_alive`, `final_alive`, `peak_alive`, `final_10cm` | Objects in orbit at the start, at the end, the maximum, and those with a characteristic size of at least 10 cm at the end (all of them with the default minimum fragment size) |
| `final_fragments`, `final_active` | Collision fragments and objects of category `active` in orbit at the end |
| `controlled_initial`, `controlled_final`, `failed_by_end` | Controlled satellites at the start and at the end, and satellites that failed while in orbit |
| `reentries` | Objects that re-entered because of drag |
| `expected_collisions` | Sum of the collision probabilities of all sampled pairs (cube method): the expected number, with less noise than the drawn collisions |
| `collision_altitude_median_km` | Median altitude of the collisions |
| `elapsed_min` | Computing time |

The plots show the mean of the runs of a setting with a band from the 10th to the 90th
percentile of the runs (spread between seeds, not uncertainty of the mean), or the mean with
its 95 % confidence interval. After a run stops at a limit it no longer counts towards the
mean; the legend gives the number of stopped runs.

## Performance

A 10-year reference run (catalogue of 18,500 objects, nominal solar cycle, avoidance 0.9,
~350 collisions, up to ~60,000 objects in orbit) takes 8–12 minutes when four runs share a
4-core computer (low solar activity: ~15 minutes), with up to ~1.3 GB of memory per run. Settings that shrink the population
(failures at low altitude, high avoidance) are faster; settings that grow fast (avoidance 0 or
0.5) reach the 100,000-object limit within 1–3 years and stop there. With 4 parallel runs,
10 seeds of all five presets take about 8 hours (E1 ~25 min, E2, E3 and E4 ~1.5 h each,
E5 ~3 h); several computers can share a series (see Quick start). Most of the time
goes to the drag model of the fragments near re-entry and to the positions of all objects
every day.

Point 5 sped the run up without changing any result (event lists and histories identical bit
for bit, compared on one-year runs, which became 13 % faster with the static atmosphere and
29 % faster with the solar cycle): drag segments are re-planned only for the objects whose
segment expired, the solar-activity density uses only the two tabulated activity levels around
F10.7, the Kepler solver stops iterating elements that reached a fixed point, and positions at
the elements' own time skip the secular rates.

## Limitations

- Not calibrated yet: the avoidance factor (0.9) and the cube settings are assumptions until
  the verification of the cube method; results are relative comparisons between settings.
- Avoidance is a probability factor for pairs of two controlled satellites only; satellites
  do not avoid tracked debris in the model.
- The catalogue lacks inactive payloads, rocket bodies and most debris (only active
  satellites and four debris clouds, `PHYSICAL_PARAMETERS.md`): absolute collision rates are
  lower than in the real environment.
- No launches, end-of-life disposal or replacement satellites; constant failure rate.
- A statistical collision is not an exact conjunction (`CUBE_METHOD.md`); fragments below the
  minimum size (10 cm) are not simulated.
