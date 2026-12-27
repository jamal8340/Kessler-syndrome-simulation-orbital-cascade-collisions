# Validation of orbit propagation and atmospheric drag

```bash
uv run pytest tests/test_orbit_validation.py -v                       # the checks below
uv run python -m kessler_sim.drag_demo --years 50 --solar-cycle nominal   # lifetimes, section 3
uv run --no-project --python 3.12 --with pymsis python tools/msis_density_table.py   # section 2 table
```

Three questions: does the analytic propagator follow the reference orbit model (SGP4)?
Is the drag atmosphere right, and for which solar activity? Does the drag model reproduce
the observed decay of objects whose mass and area are known? Each answer led to a change
in the model, described in its section.

## 1. Propagation compared with SGP4

**Method.** Every catalogue object in low Earth orbit (perigee below 2,000 km, e < 0.1:
17,739 objects) is propagated 1, 7 and 30 days with our model and with SGP4 from the same
TLE. Compared: the position difference and the difference of the mean right ascension of
the ascending node (RAAN), the angle that J2 turns the orbit plane by.

**Finding.** With first-order J2 only, the node drifted away from SGP4 by about 0.003° per
day above 600 km, which after 30 days moved the satellites ~30 km from their SGP4 position.
SGP4's secular rates also contain the second-order J2² terms and the J4 zonal harmonic.
`orbits.secular_rates` now uses the same terms (Kozai/Brouwer mean-element rates, as in
SGP4's initialisation, with SGP4's J4 = −1.65597·10⁻⁶).

| Perigee band | Objects | 30 days, J2 only: median (95th pct.) | 30 days, J2 + J2² + J4 | Node difference, J2 only → now |
|---|---|---|---|---|
| 1,000–2,000 km | 1,188 | 29.7 km (48) | 11.8 km (17) | 0.017° → 0.000° |
| 800–1,000 km | 887 | 28.5 km (48) | 11.9 km (16) | 0.082° → 0.001° |
| 600–800 km | 2,683 | 32.0 km (56) | 11.3 km (23) | 0.085° → 0.004° |
| 400–600 km | 11,850 | 59.9 km (477) | 39.5 km (489) | 0.168° → 0.029° |
| 150–400 km | 1,131 | ~6,000 km | ~6,000 km | 1.0° → 0.96° |

After 1 day the difference is ~10 km in every band (median 10.2 km, 95th percentile 16 km),
the same as before: this is the short-period J2 motion, which a mean-element model leaves
out on purpose. It does not grow with time and is about the cube size of the collision
sampler. After 7 days it is 10–12 km above 400 km.

**Below 600 km** the remaining difference is drag. The analytic model keeps each object's
catalogue decay rate (`ndot`) constant, while SGP4 lets the orbit sink faster as it decays;
at 150–400 km the along-track positions then differ by thousands of kilometres after 30
days (SGP4 itself is not reliable there over such times). Long runs therefore use the drag
model (`Simulation.enable_drag`), which lowers the orbit in segments and recomputes the J2
rates on the way.

Checks in `tests/test_orbit_validation.py`: on 400 real objects above 600 km, median
position difference < 20 km and 95th percentile < 40 km after 30 days; median node
difference < 0.005°, at least 5× better than first-order J2; sun-synchronous rate at
800 km within 1 %. Molniya-type critical inclination and the ISS node rate are checked in
`tests/test_sim_orbits.py`.

## 2. Atmosphere compared with NRLMSIS 2.1

**Method.** NRLMSIS 2.1 (US Naval Research Laboratory empirical atmosphere, via `pymsis`)
gives the mass density for a date, place, height, solar flux F10.7 and geomagnetic index
Ap. Drag over months depends on the density averaged along many orbits, so the reference is
the global mean: average over latitude (cos-weighted), longitude at 12:00 UT (i.e. all
local times, day and night side) and the two equinoxes and two solstices. This was computed
at the 14 heights of the drag table for F10.7 = 70, 100, 150, 200 and 250 sfu (solar
minimum to a strong maximum), each with an Ap typical of that flux in NASA's prediction
(9, 13, 17, 21, 22). `tools/msis_density_table.py` reproduces the
table, which is stored in `drag.py`.

**Static table / NRLMSIS 2.1:**

| Height | 70 sfu | 100 sfu | 150 sfu | 200 sfu | 250 sfu |
|---|---|---|---|---|---|
| 300 km | 3.08 | 1.81 | 1.00 | 0.66 | 0.49 |
| 400 km | 5.03 | 2.25 | 0.94 | 0.52 | 0.35 |
| 500 km | 7.17 | 2.59 | 0.85 | 0.40 | 0.24 |
| 600 km | 7.71 | 2.66 | 0.73 | 0.31 | 0.17 |
| 800 km | 3.74 | 1.97 | 0.63 | 0.24 | 0.12 |
| 1000 km | 2.46 | 1.52 | 0.72 | 0.33 | 0.17 |

**Finding.** The static table (Vallado) is a moderate-activity atmosphere: within
0.63–1.21× of NRLMSIS at 150 sfu at all heights. But between solar minimum and maximum the
density at 500–800 km changes 30–45×, far more than any other uncertainty of the drag model
(drag coefficient, area). A static table overestimates drag up to ~8× at solar minimum and
underestimates it up to ~8× at maximum. The model therefore got an optional solar-activity
atmosphere (section 3). Global mean densities leave out the day–night bulge, latitude and
season (they average out over the many orbits of a long run) and geomagnetic storms; ±4 Ap
around these values changes the density by at most ~12 %.

## 3. Solar activity option

```python
DragConfig(f107=150)                    # constant F10.7 [70-250 sfu], NRLMSIS 2.1 table
DragConfig(solar_cycle="nominal")       # F10.7(t) from NASA's prediction: low | nominal | high
```

Command line: `--f107 150` or `--solar-cycle nominal` for `kessler_sim.cascade`,
`kessler_sim.drag_demo` and `kessler_sim.drag_preview`; `--density-scale` multiplies the
density in all modes (sensitivity runs). The default stays the static table, so earlier
results and tests are unchanged.

**Source.** NASA Marshall Space Flight Center (MSFC Space Environments Team) publishes a
monthly prediction of 13-month smoothed F10.7 and Ap with the 5th, 50th and 95th percentile
([Solar Cycle Progression and Forecast](https://www.nasa.gov/solar-cycle-progression-and-forecast/)).
The December 2026 table (rest of cycle 25 and a mean cycle 26, June 2026 – October 2041) is
in `data/raw/solar/msfc_solar_activity_dec2026.csv`; `low`, `nominal` and `high` are its
5th, 50th and 95th percentile curves. Density is interpolated between the NRLMSIS rows
(log-density, linear in F10.7; below 70 sfu it uses the 70 sfu row). Outside the table the
predicted cycle 26 (minimum in November 2030 to October 2041, 10.9 years) is repeated, for
long runs and for historical scenarios; this places February 2009 (Iridium 33 × Cosmos
2251) at the solar minimum, which was the case. The simulation's epoch (`Simulation.epoch_jd`)
anchors the curve in calendar time, so every scenario gets the activity of its own date.

F10.7 at the dataset epoch (2026-11-12) and then each year [sfu]:

| Years after epoch | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| low | 107 | 84 | 75 | 71 | 68 | 68 | 70 | 76 | 85 | 97 | 94 |
| nominal | 116 | 97 | 83 | 75 | 70 | 77 | 105 | 139 | 150 | 147 | 130 |
| high | 131 | 117 | 96 | 81 | 74 | 93 | 158 | 214 | 233 | 222 | 192 |

Observed: 123 sfu on 16 November 2026, 90-day mean 112 sfu (NOAA SWPC daily report,
[copy](https://www.spaceweatherlive.com/en/archive/2026/11/16/rsga.html)).

**Density averaged over the next 10 years, relative to the static table:**

| Curve (mean F10.7) | 300 km | 400 km | 500 km | 600 km | 800 km | 1000 km |
|---|---|---|---|---|---|---|
| low (79 sfu) | 0.39 | 0.27 | 0.21 | 0.20 | 0.34 | 0.48 |
| nominal (107 sfu) | 0.61 | 0.54 | 0.53 | 0.57 | 0.74 | 0.80 |
| high (145 sfu) | 0.99 | 1.13 | 1.38 | 1.79 | 2.44 | 1.88 |

So in multi-year runs the static table removes debris about twice as fast as the predicted
nominal cycle at 400–600 km.

**Lifetimes** of the reference fragments (A/M = 0.02 m²/kg, circular, Cd = 2.2), from
`drag_demo --years 50`:

| Atmosphere | Start at 400 km | Start at 800 km (after 50 years) |
|---|---|---|
| static table | 70 days | perigee 740 km |
| constant 70 sfu | 291 days | perigee 788 km |
| constant 150 sfu | 69 days | perigee 671 km |
| constant 250 sfu | 30 days | re-entry after 12.6 years |
| cycle `low` | 143 days | perigee 785 km |
| cycle `nominal` | 121 days | perigee 764 km |
| cycle `high` | 92 days | re-entry after 42.8 years |

**For experiments:** use `--solar-cycle nominal` as the baseline of multi-year runs and
`low` / `high` (or constant `--f107 70` / `250`) for the sensitivity to solar activity. The
choice matters already within a year: a 1-year catalogue cascade without collision
avoidance (seed 1) ended with 188 collisions and 89,000 objects with the nominal cycle,
against 128 collisions and 56,000 objects with the static table, because fragments stay in
orbit longer (with `--active-pair-avoidance 0.9`: 15 against 10 collisions). One seed only;
compare ensembles before drawing conclusions.

## 4. Decay of objects with known geometry

The catalogue gives each object's present decay rate (SGP4 over one day). For objects with
known mass and area, the drag model must reproduce it with A/M = area / mass:

| Object | Perigee | Decay at the epoch | Static table | NRLMSIS, 116 sfu (nominal at epoch) |
|---|---|---|---|---|
| ISS (420 t, 1,500 m²) | 421 km | 1.52 km/month | 2.52 km/month | 1.45 km/month |

The other way round, the A/M that reproduces the observed decay, compared with area / mass:

| Object | Perigee | Fitted / physical A/M, NRLMSIS 116 sfu | Static table |
|---|---|---|---|
| ISS | 421 km | 1.05 | 0.60 |
| CSS | 389 km | 1.46 | 0.86 |
| Hubble | 479 km | 1.06 | 0.59 |
| Flock (median of 92) | 470 km | 1.61 | 0.89 |
| LEMUR‑2 (median of 92) | 558 km | 0.87 | 0.49 |

With NRLMSIS at the epoch's solar activity the decay of ISS and Hubble is reproduced within
6 %, and the five objects scatter around 1 (0.87–1.61). With the static table all five came
out low (0.49–0.89), because it is denser than the atmosphere of November 2026. The
physical areas are average tumbling areas (`PHYSICAL_PARAMETERS.md`); Flock satellites
change their drag on purpose (differential-drag attitude control).

**Consequence for the dataset.** The A/M of debris and passive satellites is fitted to
their observed decay (`PHYSICAL_PARAMETERS.md`); the fit now uses this atmosphere (NRLMSIS
at the nominal F10.7 of the epoch) instead of the static table. Fitted A/M grew 1.4–1.8×
(debris median 0.078–0.125 m²/kg, close to the NASA breakup model's 0.09–0.14 m²/kg for
10 cm–1 m fragments), and debris masses fell accordingly. With `--solar-cycle nominal` the
simulation reproduces every fitted object's decay rate at the epoch; the static table makes
them decay 1.4–1.8× faster at first.

Checks in `tests/test_orbit_validation.py`: table nodes, monotonic in height and activity,
static table within 0.6–1.25× of 150 sfu, activity swing (below), default
unchanged, NASA file read (185 months, percentiles ordered, maximum 150.3 sfu in late 2034),
flux at the epoch 114–117 sfu, periodic extension, February 2009 at the minimum, option
validation, epoch anchoring, lifetimes ordered by activity, ISS and Hubble decay within 15 %;
the density is more than 10× higher at 250 than at 70 sfu at 400–800 km (more than 25× at
its peak).

## Limitations

- SGP4 is the reference orbit model of the TLEs, not the true orbit (TLE errors are ~1 km at
  epoch and grow by kilometres per day); the comparison checks our propagator, not reality.
- No Moon/Sun gravity or radiation pressure: irrelevant in LEO over these times, important
  for the few very elongated or geostationary orbits, which are out of scope.
- Global mean density, 13-month smoothed F10.7 (no 27-day solar rotation, no storms), fixed
  Ap per activity level, no atmospheric rotation or winds, constant Cd = 2.2.
- The solar prediction is uncertain: its 5–95 % band at the next maximum is 85–233 sfu.
  Cycles after 2041 repeat the mean cycle 26 and are a modelling assumption.
- The decay check covers five objects at 390–560 km at one solar-activity level. A
  hindcast of a historical debris cloud (e.g. Iridium 33 × Cosmos 2251 from 2009 to 2026
  with drag) would test the lifetimes directly; it needs the observed F10.7 of 2009–2026.
