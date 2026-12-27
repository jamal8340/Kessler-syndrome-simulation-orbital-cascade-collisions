"""Regenerate the solar-activity density table of kessler_sim.drag from NRLMSIS 2.1.

For each F10.7 level, the NRLMSIS 2.1 mass density at the drag table heights is averaged
over latitude (cos-weighted, -85..85 deg), longitude (0..345 deg, i.e. all local times at
12:00 UT) and four dates (equinoxes and solstices of 2026). Daily and 81-day F10.7 are
equal; Ap is paired with each level as the mean Ap at that F10.7 in the NASA MSFC
December 2026 prediction (data/raw/solar/msfc_solar_activity_dec2026.csv).

pymsis is not a project dependency. Run, for example:
    uv run --no-project --python 3.12 --with pymsis python tools/msis_density_table.py
Paste the printed rows into _MSIS_DENSITY in src/kessler_sim/drag.py.
"""
import numpy as np
import pymsis

HEIGHTS_KM = np.array([150, 180, 200, 250, 300, 350, 400, 450, 500, 600, 700, 800, 900, 1000.])
STATIC = np.array([2.070e-9, 5.464e-10, 2.789e-10, 7.248e-11, 2.418e-11, 9.518e-12, 3.725e-12,
                   1.585e-12, 6.967e-13, 1.454e-13, 3.614e-14, 1.170e-14, 5.245e-15, 3.019e-15])
LEVELS = ((70, 9), (100, 13), (150, 17), (200, 21), (250, 22))   # (F10.7 [sfu], Ap)
LATS = np.arange(-85, 90, 10.0)
LONS = np.arange(0, 360, 15.0)
DATES = np.array(["2026-03-20T12:00", "2026-06-21T12:00", "2026-09-22T12:00", "2026-12-21T12:00"],
                 dtype="datetime64[m]")


def global_mean_density(f107, ap):
    weights = np.cos(np.radians(LATS))[None, :, None]
    means = []
    for date in DATES:
        out = pymsis.calculate(date, LONS, LATS, HEIGHTS_KM, f107s=f107, f107as=f107,
                               aps=[[ap] * 7], version=2.1)
        rho = np.squeeze(out)[..., pymsis.Variable.MASS_DENSITY]       # (lon, lat, height)
        means.append((rho * weights).sum(axis=(0, 1)) / (weights.sum() * len(LONS)))
    return np.mean(means, axis=0)


def main():
    table = np.array([global_mean_density(f, ap) for f, ap in LEVELS])
    print("_MSIS_DENSITY = np.array([")
    for row in table:
        print("    [" + ", ".join(f"{x:.3e}" for x in row) + "],")
    print("])")
    print("\nStatic table / NRLMSIS 2.1 at each height:")
    print("h [km] " + " ".join(f"F{f:>4d}" for f, _ in LEVELS))
    for k, h in enumerate(HEIGHTS_KM):
        print(f"{h:6.0f} " + " ".join(f"{STATIC[k] / table[j, k]:5.2f}" for j in range(len(LEVELS))))


if __name__ == "__main__":
    main()
