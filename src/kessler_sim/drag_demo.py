"""F1 smoke test and drag-only benchmark; no statistical collisions or Unity needed."""
from __future__ import annotations

import argparse
import json
import math
import time

import numpy as np

from . import DragConfig, Simulation, load_scenario, orbits
from .catalogue import DEFAULT_SUMMARY
from .drag import SOLAR_CYCLES

YEAR = 365.25 * 86400


def reference_fragments():
    # At the dataset epoch, so that a solar-cycle atmosphere has the activity of that date.
    epoch_jd = json.loads(DEFAULT_SUMMARY.read_text(encoding="utf-8"))["propagation_epoch_jd"]
    sim = Simulation(epoch_jd=epoch_jd, name="drag_reference")
    a = orbits.R_MEAN + np.array([400., 800.])
    z = np.zeros(2)
    sim.table.add([1, 2], ["400 km", "800 km"], "fragment", 1., .1,
                  orbits.Elements(a, z, z + .7, z, z, z), 0., am_m2_per_kg=.02)
    return sim


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scenario", default="reference", help="reference (two fragments) or existing scenario name")
    parser.add_argument("--years", type=float, default=50.)
    parser.add_argument("--density-scale", type=float, default=1.)
    parser.add_argument("--f107", type=float, default=None,
                        help="constant F10.7 [70-250 sfu] with the NRLMSIS 2.1 density table")
    parser.add_argument("--solar-cycle", choices=sorted(SOLAR_CYCLES), default=None,
                        help="NASA MSFC F10.7 prediction: low/nominal/high = 5th/50th/95th percentile")
    parser.add_argument("--no-stationkeeping", action="store_true",
                        help="treat all objects as passive (comparison run)")
    args = parser.parse_args()
    if not math.isfinite(args.years) or args.years <= 0:
        parser.error("--years must be finite and positive")
    try:
        options = dict(density_scale=args.density_scale, stationkeeping=not args.no_stationkeeping,
                       f107=args.f107, solar_cycle=args.solar_cycle)
        DragConfig(**options)
    except ValueError as exc:
        parser.error(str(exc))
    sim = reference_fragments() if args.scenario == "reference" else load_scenario(args.scenario)
    start = sim.events[-1].t if sim.events else 0.
    before = sim.state(start).r_km.copy()
    begin = time.perf_counter()
    sim.enable_drag(DragConfig(**options, reentry_altitude_km=sim.config.reentry_altitude_km), t=start)
    end = start + args.years * YEAR
    sim.advance_drag(end)
    elapsed = time.perf_counter() - begin
    print(f"Drag-only run: {args.scenario}, {args.years:g} years, {len(sim.table)} historical objects")
    cfg = sim.drag_config
    atmosphere = (f"solar cycle {cfg.solar_cycle}" if cfg.solar_cycle else
                  f"F10.7 = {cfg.f107:g}" if cfg.f107 is not None else "static table")
    print(f"Station keeping: {cfg.stationkeeping}; atmosphere: {atmosphere}, density x{cfg.density_scale:g}")
    print(f"Alive: {len(sim.state(end).ids)}, drag re-entries: {len(sim.reentries)}")
    alive = sim.table.alive_mask(end)
    for category in np.unique(sim.table.category):
        print(f"  {category}: {np.count_nonzero(alive & (sim.table.category == category))}")
    print(f"Segments: {sim.table.orbit_history.segment_count}; allocated history buffers: "
          f"{sim.table.orbit_history.nbytes / 2**20:.2f} MiB; wall time: {elapsed:.3f} s")
    if args.scenario == "reference":
        for oid in (1, 2):
            info = sim.object_info(oid, end)
            reentry = sim.reentries.get(oid)
            if reentry is None:
                print(f"{info['name']}: alive, perigee {info['orbit']['perigee_alt_km']:.2f} km")
            else:
                print(f"{info['name']}: re-entry after {(reentry-start)/86400:.2f} days")
        np.testing.assert_allclose(sim.state(start).r_km, before, atol=1e-8)
        print("Rewind check: original positions restored")


if __name__ == "__main__":
    main()
