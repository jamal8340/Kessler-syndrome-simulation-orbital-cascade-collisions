# Physical parameters of catalogue objects

Mass, size and area-to-mass ratio (A/M) of every catalogue object are set in the data
pipeline (`src/data_pipeline/object_parameters.py`, called by `process_TLE_to_json.py`)
and stored in `data/processed/satellites_state.json`. They decide the collision
cross-section (Cube method), whether an impact is catastrophic and how many fragments it
makes (NASA breakup model), and how fast a passive object decays (drag).

Before this change every object had one of three values: active satellite 500 kg /
r = 1.5 m, debris piece 1.5 kg / r = 0.15 m, rocket body 1500 kg / r = 2.5 m.

## Fields in the dataset

| Field | Meaning |
|---|---|
| `object_type` | Key of the type table below, or `debris` / `debris_remnant` |
| `mass_kg` | Mass |
| `area_m2` | Average projected area over random orientations |
| `radius_m` | Collision radius: `sqrt(area_m2 / pi)` for intact objects, Lc / 2 for debris (as for simulated fragments) |
| `am_m2_per_kg` | A/M used by the drag model (`kessler_sim.drag`); loaded by `kessler_sim.catalogue` |
| `maneuverable` | Has propulsion. Without it an `active` satellite neither keeps its orbit nor avoids collisions (`kessler_sim.failures`, `EXPERIMENTS.md`) |
| `param_source` | `type+type`, `type+decay_fit`, `sbm_size+decay_fit`, `sbm_size+sbm_distribution`, `default`, `default+decay_fit`; `+cloud_mass_cap` when scaled (below) |

`category` keeps its meaning (`active`, `debris`, `rocket_body`).

Average projected area: a thin plate (solar array, flat-panel bus) contributes half of its
one-sided area, a convex body a quarter of its surface (Cauchy's formula).

## Intact objects: type table

| Type | Mass [kg] | Area [m²] | Radius [m] | A/M [m²/kg] | Propulsion | In the dataset |
|---|---|---|---|---|---|---|
| `starlink_v1_0` | 260 | 13.3 | 2.06 | 0.051 | yes | 559 |
| `starlink_v1_5` | 300 | 13.3 | 2.06 | 0.044 | yes | 2,551 |
| `starlink_v2_mini` | 800 | 63.5 | 4.50 | 0.079 | yes | 2,675 |
| `starlink_v2_mini_opt` | 525 | 63.5 | 4.50 | 0.121 | yes | 4,829 |
| `oneweb` | 150 | 3.8 | 1.10 | 0.025 | yes | 651 |
| `kuiper` | 600 | 15 | 2.19 | 0.025 | yes | 391 |
| `qianfan` | 267 | 10 | 1.78 | 0.038 | yes | 238 |
| `guowang` | 800 | 15 | 2.19 | 0.019 | yes | 198 |
| `iridium_next` | 860 | 10 | 1.78 | 0.012 | yes | 80 |
| `cubesat_flock` | 5 | 0.04 | 0.11 | fitted | no | 92 |
| `cubesat_lemur` | 4 | 0.11 | 0.18 | fitted | no | 92 |
| `station_iss` | 420,000 | 1,500 | 21.9 | 0.0036 | yes | 1 |
| `station_css` | 100,000 | 300 | 9.8 | 0.0030 | yes | 1 |
| `hst` | 11,110 | 68.9 | 4.68 | fitted | no | 1 |
| `payload_unknown` | 500 | 7.07 | 1.50 | 0.014 | yes (assumed) | 3,505 |
| `rocket_body_sl16` | 8,900 | 39.7 | 3.55 | 0.0045 | no | 0 |
| `rocket_body_unknown` | 1,500 | 19.6 | 2.50 | fitted | no | 5 |

Sources (also in the code next to each value):

| Type | Source |
|---|---|
| Starlink v1.0, v1.5 | Mass: [Gunter's Space Page v1.0](https://space.skyrocket.de/doc_sdat/starlink-v1-0.htm) (~260 kg), [v1.5](https://space.skyrocket.de/doc_sdat/starlink-v1-5.htm) (~300 kg). Geometry estimated: flat bus 2.8 × 1.4 m, one array 8.1 × 2.8 m; ~11 m end to end and less than a quarter of the v2 Mini area per [Spaceflight Now](https://spaceflightnow.com/2023/02/26/spacex-unveils-first-batch-of-larger-upgraded-starlink-satellites/) |
| Starlink v2 Mini | [Spaceflight Now](https://spaceflightnow.com/2023/02/26/spacex-unveils-first-batch-of-larger-upgraded-starlink-satellites/): ~800 kg, two arrays with 116 m² in total, body 4.1 m wide (body length 2.7 m estimated) |
| Starlink v2 Mini, improved | Mass: [Gunter's Space Page](https://space.skyrocket.de/doc_sdat/starlink-v2-mini.htm) (~525 kg for improved versions); geometry assumed as v2 Mini |
| OneWeb | [eoPortal](https://eoportal.org/satellite-missions/oneweb): ~150 kg, body ~1 × 1 × 1.3 m, xenon electric propulsion; arrays (2 × 1 × 2 m) estimated |
| Kuiper | Estimate: an Atlas V 551 (~18.8 t to LEO) launched 27 satellites; area estimated; Hall thrusters ([Wikipedia](https://en.wikipedia.org/wiki/Kuiper_Systems)) |
| Qianfan | Mass: [newspace.im](https://www.newspace.im/constellations/g60-starlink) (first generation 267 kg); area estimated |
| Guowang | Mass: [China in Space](https://www.china-in-space.com/p/how-large-are-guowangs-mega-constellation) estimate 695–1,000 kg; area estimated |
| Iridium NEXT | Mass: [Gunter's Space Page](https://space.skyrocket.de/doc%5Fsdat/iridium-next.htm) (860 kg); area estimated |
| Flock | [eoPortal](https://www.eoportal.org/satellite-missions/planet): ~5 kg, 10 × 10 × 34 cm |
| LEMUR-2 | [Gunter's Space Page](https://space.skyrocket.de/doc_sdat/lemur-2.htm): 4 kg, 3U, two 2-segment panels, no propulsion |
| ISS, CSS, HST | Approximate public figures; ISS and CSS areas estimated |
| SL-16 R/B | McKnight et al., [SDC8 2021](https://conference.sdo.esoc.esa.int/proceedings/sdc8/paper/22/SDC8-paper22.pdf): 8,900 kg; ~11 × 3.9 m |
| `payload_unknown`, `rocket_body_unknown` | Previous three-category values, no specific data |

**Starlink generations.** Told apart by the launch (COSPAR ID in TLE line 1) and the
number of Starlinks from that launch still in the catalogue: v1.0 until May 2021 (first
v1.5 on launch 2021-059); v1.5 until 2022; in 2023 both flew, so launches with more than
30 Starlinks left are v1.5 (46–53 per launch) and the rest v2 Mini (21–23 per launch,
from 2023-02-27); 2024: v2 Mini; from 2025: improved v2 Mini (24–29 per launch).

**Station complexes.** ISS modules (Unity, Zvezda, Destiny, Poisk, Nauka), CSS modules
(Wentian, Mengtian) and docked vehicles (Progress MS‑34, Shenzhou‑23, Tianzhou‑10) are
separate catalogue entries of one physical object. Entries within 5 km and 0.01 km/s of
ISS (ZARYA) or CSS (TIANHE) at the epoch are merged into it (10 entries; the dataset has
18,548 objects instead of 18,558). The list is in the summary (`station_complexes`).

**A/M of passive objects** (no propulsion): fitted to the observed decay (below) when
the fit is within 0.002–1 m²/kg, otherwise area / mass. For satellites with propulsion
A/M = area / mass, used only if they stop keeping their orbit.

## Debris pieces

For the 2,679 objects of the four debris groups:

1. **Size**: drawn from the NASA breakup model's size distribution, N(>Lc) ∝ Lc^‑1.71,
   between 10 cm and 1 m, with a fixed seed per NORAD ID (the same object always gets
   the same size). Entries named after the parent (`COSMOS 2251`, `IRIDIUM 33`,
   `FENGYUN 1C`) are the largest remnants: Lc = 1 m. The NASA SBM area law is piecewise: `A = 0.540424 Lc²` for `Lc <= 1.67 mm`, and `A = 0.556945 Lc^2.004707` above that transition (so a 1 m remnant has `A ≈ 0.556945 m²`).
2. **A/M**: fitted to the object's observed decay; if the fit is unusable (21 objects),
   drawn from the breakup model's A/M distribution for that Lc. For catalogued sizes the
   model's A/M hardly depends on Lc, so the size cannot be inferred from A/M.
3. **Mass** = area / (A/M).
4. **Mass budget**: the tracked pieces of one cloud cannot weigh more than their parent
   (Iridium 33: 560 kg, Cosmos 2251: 900 kg, Fengyun‑1C: 880 kg, as in the historical
   scenarios; Cosmos 1408: 1,750 kg). A cloud above it would be scaled down, keeping A/M
   (area and size shrink with the mass). With the present fit no cloud exceeds its parent
   (Fengyun‑1C comes closest, 860 kg), so nothing is scaled.

Result: median mass 0.13–0.17 kg per cloud (previously 1.5 kg for every piece), total
tracked mass 860 kg (Fengyun‑1C), 380 kg (Cosmos 2251), 81 kg (Iridium 33). With the
old values the Fengyun‑1C pieces weighed 2,981 kg in total, more than three times the
satellite.

## A/M fitted to the observed decay

SGP4 is evaluated at the epoch and one day later (as in `kessler_sim.catalogue`); the
change of the mean motion gives the observed da/dt. The simulation's drag model gives
da/dt for A/M = 1 m²/kg in the same orbit (Cd = 2.2) in the atmosphere the decay was
observed in: NRLMSIS 2.1 at the NASA MSFC nominal F10.7 of the epoch, 116 sfu (observed
on 16 Nov 2026: 123 sfu, 90-day mean 112 sfu; see `ORBIT_VALIDATION.md`). So

```latex
(A/M)_{fit} = \frac{(da/dt)_{observed}}{(da/dt)_{model}(A/M = 1\,\mathrm{m^2/kg})}
```

This is the A/M with which our drag model reproduces the object's present decay rate
(exactly with `--solar-cycle nominal` at the epoch; the default static table, which
matches ~150 sfu, makes these objects decay 1.4–1.8× faster than observed at the epoch).
`tests/test_object_parameters.py` checks that the fit recovers a known A/M exactly.

**Check against objects of known geometry** (part of the drag validation): the fitted A/M
is 0.87–1.61 of the physical estimate, and within 6 % for ISS and HST. Fitted with the
static table instead, it was 0.49–0.89 (systematically low), because the static table is
denser than the atmosphere at the epoch's solar activity.

| Object | Perigee [km] | A/M fitted | A/M physical | Ratio | Ratio, static table |
|---|---|---|---|---|---|
| ISS | 421 | 0.0037 | 0.0036 | 1.05 | 0.60 |
| CSS | 389 | 0.0044 | 0.0030 | 1.46 | 0.86 |
| HST | 479 | 0.0066 | 0.0062 | 1.06 | 0.59 |
| Flock (median of 92) | 470 | 0.0126 | 0.0078 | 1.61 | 0.89 |
| LEMUR‑2 (median of 92) | 558 | 0.0232 | 0.0267 | 0.87 | 0.49 |

The Flock satellites can change their drag area on purpose (differential-drag attitude
control), which may explain their higher fitted value. Fitted A/M of the debris clouds
(median): Fengyun‑1C 0.125, Cosmos 2251 0.078, Iridium 33 0.093 m²/kg, close to the
breakup model's median A/M for 10 cm–1 m fragments (0.09–0.14 m²/kg). For maneuvering
satellites the fit is meaningless (station keeping, low-drag attitude) and is not used.

## Known gaps

- **The catalogue has no inactive payloads, no rocket bodies and no debris other than the
  four clouds.** `data/raw/tle/` holds CelesTrak's `active` group and four debris groups
  only. The massive derelicts that matter most for a cascade (e.g. SL‑16 and SL‑8 rocket
  bodies around 800–1,000 km) are missing. Fix: the full catalogue from Space-Track (free
  account), with `rocket_body_*` types extended for the most common stages.
- 3,505 payloads have no specific type and keep the old 500 kg / 1.5 m estimate. Next
  step: ESA DISCOS (free account: mass, dimensions, cross-section) or radar cross-section
  data for the largest groups.
- Areas of Kuiper, Qianfan, Guowang, Iridium NEXT, ISS and CSS are estimates.
- The average projected area assumes random orientation; operational satellites fly in a
  controlled attitude.
- `maneuverable` is a property of the type: CubeSats without propulsion (Flock, LEMUR) and
  the Hubble telescope are passive (drag, no avoidance); every other `active` payload,
  including the ~3,500 without a specific type, is assumed to have propulsion.

## Regenerating

```bash
uv run python src/data_pipeline/process_TLE_to_json.py --epoch 2026-11-12T22:50:04+00:00
uv run pytest tests/test_object_parameters.py
```

The same epoch reproduces the committed dataset exactly.
