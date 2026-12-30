"""Optional forward-only solar-cycle batch backend. Compile with python -m kessler_sim.fast_drag."""
import ctypes
from functools import lru_cache
import os
from pathlib import Path
import subprocess

import numpy as np

from . import drag, orbits

SOURCE = Path(__file__).with_suffix('.cpp')
LIBRARY = SOURCE.with_name("_fast_drag").with_suffix('.dll' if os.name == 'nt' else '.so')


@lru_cache(maxsize=1)
def _load():
    if not LIBRARY.exists() or LIBRARY.stat().st_mtime < SOURCE.stat().st_mtime:
        raise RuntimeError("Run python -m kessler_sim.fast_drag before --fast")
    lib = ctypes.CDLL(str(LIBRARY))
    arr = np.ctypeslib.ndpointer(np.float64, flags='C_CONTIGUOUS')
    lib.advance.argtypes = [ctypes.c_int, arr, arr, ctypes.c_double, arr, arr, ctypes.c_int]
    lib.advance.restype = ctypes.c_int
    lib.neighbours.argtypes = [ctypes.c_int, arr, ctypes.c_double, ctypes.c_int,
                               np.ctypeslib.ndpointer(np.int32, flags='C_CONTIGUOUS')]
    lib.neighbours.restype = ctypes.c_int
    return lib


def sphere_pairs(ids, positions, radius):
    r = np.ascontiguousarray(positions, dtype=np.float64)
    if r.shape != (len(ids), 3) or radius <= 0 or not np.isfinite(radius):
        raise ValueError("invalid native search arguments")
    pairs = np.empty((max(len(r), 32), 2), np.int32)
    count = _load().neighbours(len(r), r, radius, len(pairs), pairs)
    if count < 0:
        from .cascade import sphere_pairs as reference
        return reference(ids, r, radius)
    a, b = pairs[:count].T
    swap = ids[a] > ids[b]
    i, j = np.where(swap,b,a), np.where(swap,a,b)
    order = np.lexsort((ids[j], ids[i]))
    return i[order], j[order]


@lru_cache(maxsize=8)
def parameters(cfg):
    if cfg.solar_cycle not in drag.SOLAR_CYCLES or cfg.epoch_jd is None:
        raise ValueError("fast drag requires a forecast cycle with an epoch")
    years, curves = drag.solar_cycle_table()
    nominal = curves['nominal']
    first = years[np.argmin(nominal[:np.argmax(nominal)])]
    model = np.r_[drag.decimal_year(cfg.epoch_jd), first, cfg.cd, cfg.density_scale,
                  cfg.max_step_s, cfg.max_axis_change_km, orbits.R_MEAN+cfg.reentry_altitude_km,
                  orbits.R_MEAN+cfg.max_perigee_altitude_km, orbits.MU, orbits.R_MEAN,
                  orbits.R_EQ, orbits.J2, orbits.J4, drag._HEIGHT, drag._F107,
                  drag._MSIS_LOG_DENSITY.ravel(), drag._COS_E, drag._WEIGHTS, years, curves[cfg.solar_cycle]]
    if model.size != 198+2*len(years) or drag.WIDTH != 13:
        raise RuntimeError('drag table layout changed')
    return model, len(years)


def advance(sim, rows, t):
    tb = sim.table
    data = tb.orbit_history.latest[rows].copy(order='C')
    am = drag.area_to_mass(tb.am_m2_per_kg[rows], tb.radius_m[rows], tb.mass_kg[rows])
    deaths = np.full(len(rows), np.inf)
    if _load().advance(len(rows), data, am, t, deaths, *parameters(sim.drag_config)):
        raise ArithmeticError("invalid native drag segment")
    tb.orbit_history.latest[rows] = data
    reentered = np.isfinite(deaths)
    sim._record_reentries(rows[reentered], deaths[reentered])


if __name__ == '__main__':
    subprocess.run([os.environ.get('CXX', 'c++'), '-std=c++17', '-O3', '-ffp-contract=off',
                    '-fPIC', '-shared', str(SOURCE), '-o', str(LIBRARY)], check=True)
    print(LIBRARY)
