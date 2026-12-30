"""Read-only WebSocket playback of a precomputed atmospheric-drag experiment."""
from __future__ import annotations

import argparse
import asyncio
import logging
import math

from . import orbits, protocol, orbit_qa
from .clock import Clock
from .drag import SOLAR_CYCLES, DragConfig, DAY
from .drag_demo import YEAR, reference_fragments
from .scenario import load_scenario
from .server import CommandError, SimulationServer, DEFAULT_PORT, DEFAULT_RATE_HZ


class PreviewClock(Clock):
    """Keep playback within the computed interval, including seeks and reverse play."""
    def __init__(self, end: float):
        super().__init__()
        self.max_t = end

    def set_speed(self, speed: float):
        if not math.isfinite(speed):
            raise ValueError("speed must be finite")
        super().set_speed(max(-YEAR, min(YEAR, speed)))
        if (self.t >= self.max_t and self.speed > 0) or (self.t <= self.min_t and self.speed < 0):
            self.pause()

    def seek(self, t: float) -> float:
        if not math.isfinite(t):
            raise ValueError("seek time must be finite")
        result = super().seek(min(self.max_t, t))
        if (result >= self.max_t and self.speed > 0) or (result <= self.min_t and self.speed < 0):
            self.pause()
        return result

    def play(self):
        if (self.t < self.max_t and self.speed > 0) or (self.t > self.min_t and self.speed < 0):
            super().play()


def prepare_preview(sim, years: float, *, stationkeeping: bool = True, f107: float | None = None,
                    solar_cycle: str | None = None):
    """Build complete drag history, after the last preloaded collision if any."""
    if not math.isfinite(years) or not 0 < years <= 50:
        raise ValueError("years must be in (0, 50]")
    start = sim.events[-1].t if sim.events else 0.
    sim.enable_drag(DragConfig(stationkeeping=stationkeeping, f107=f107, solar_cycle=solar_cycle,
                               reentry_altitude_km=sim.config.reentry_altitude_km), t=start)
    end = start + years * YEAR
    sim.advance_drag(end)
    sim.clock = PreviewClock(end)
    sim.take_changes()
    return sim


class DragPreviewServer(SimulationServer):
    """The existing binary protocol is unchanged; only optional JSON fields are added."""
    def __init__(self, sim, *args, **kwargs):
        if not isinstance(sim.clock, PreviewClock) or sim.drag_config is None:
            raise ValueError("prepare_preview must be called first")
        super().__init__(sim, *args, **kwargs)
        self.metadata = {
            "start_s": sim.drag_start,
            "end_s": sim.clock.max_t,
            "stationkeeping": sim.drag_config.stationkeeping,
            "reentry_times_s": sorted(sim.reentries.values()),
            "reentry_events": [{"id": int(oid), "t_s": float(t)}
                               for oid, t in sorted(sim.reentries.items(), key=lambda item: (item[1], item[0]))],
        }

    async def _cmd_hello(self, client, msg, request_id):
        session = protocol.session(self.sim, "hello", request_id)
        session["drag_preview"] = self.metadata
        client.send_json(session)
        client.send_frame(protocol.state_message(self.sim))

    async def _cmd_object_info(self, client, msg, request_id):
        sim = self.sim
        t = sim.clock.t if msg.get("t") is None else float(msg["t"])
        if not math.isfinite(t) or not 0 <= t <= sim.clock.max_t:
            raise CommandError("time is outside the drag preview")
        oid = int(msg["id"])
        info = sim.object_info(oid, t)
        info["drag_reentry_t"] = sim.reentries.get(oid)
        row = sim.table.row(oid)
        start = max(sim.drag_start, sim.table.t_created[row])
        if sim.table.is_alive(row, start) and start <= t:
            el = sim.table.elements_at(start, [row])
            perigee = float(orbits.perigee_radius(el)[0] - orbits.R_MEAN)
            info["initial_perigee_alt_km"] = perigee
            # Station keeping lasts until the satellite fails (failures.py), then drag acts.
            maintained = (sim.drag_config.stationkeeping and bool(sim.table.controlled(start, [row])[0])
                          and bool(sim.table.controlled(t, [row])[0]))
            info["drag_mode"] = ("stationkeeping" if maintained else "passive"
                                 if perigee <= sim.drag_config.max_perigee_altitude_km else "outside_model")
        else:
            info["drag_mode"] = "not_applicable"
        if msg.get("qa") is True:
            info["qa"] = orbit_qa.diagnostics(sim, oid, t, msg.get("qa_orbits", 1))
        client.send_json(protocol.message("object_info", request_id, **info))

    async def _cmd_trigger_breakup(self, client, msg, request_id):
        raise CommandError("Drag preview is read-only; use the normal server for new collisions.")

    async def _cmd_load_scenario(self, client, msg, request_id):
        raise CommandError("Restart drag_preview to change scenario or station keeping.")

    async def _cmd_list_close_approaches(self, client, msg, request_id):
        raise CommandError("Close-approach screening is disabled in drag-only playback.")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--scenario", default="catalogue", help="reference or an existing scenario name/path")
    ap.add_argument("--years", type=float, default=10.)
    ap.add_argument("--no-stationkeeping", action="store_true")
    ap.add_argument("--f107", type=float, default=None,
                    help="constant F10.7 [70-250 sfu] with the NRLMSIS 2.1 density table")
    ap.add_argument("--solar-cycle", choices=sorted(SOLAR_CYCLES), default=None,
                    help="NASA MSFC F10.7 prediction: low/nominal/high = 5th/50th/95th percentile")
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--port", type=int, default=DEFAULT_PORT)
    ap.add_argument("--rate", type=float, default=DEFAULT_RATE_HZ)
    ap.add_argument("--speed", type=float, default=30 * DAY)
    ap.add_argument("--play", action="store_true")
    args = ap.parse_args(argv)
    if not math.isfinite(args.years) or not 0 < args.years <= 50:
        ap.error("--years must be in (0, 50]")
    if not math.isfinite(args.rate) or args.rate <= 0 or not math.isfinite(args.speed):
        ap.error("rate must be positive and speed finite")
    try:
        DragConfig(f107=args.f107, solar_cycle=args.solar_cycle)
    except ValueError as exc:
        ap.error(str(exc))
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s", datefmt="%H:%M:%S")
    log = logging.getLogger("kessler_sim.drag_preview")
    log.info("Preparing %g years of drag history for %s (station keeping: %s)",
             args.years, args.scenario, not args.no_stationkeeping)
    sim = reference_fragments() if args.scenario == "reference" else load_scenario(args.scenario)
    prepare_preview(sim, args.years, stationkeeping=not args.no_stationkeeping, f107=args.f107,
                    solar_cycle=args.solar_cycle)
    sim.clock.set_speed(args.speed)
    if args.play:
        sim.clock.play()
    log.info("Prepared %d re-entries, %d objects alive at end", len(sim.reentries),
             len(sim.table.alive_rows(sim.clock.max_t)))
    try:
        asyncio.run(DragPreviewServer(sim, args.host, args.port, args.rate).serve_forever())
    except KeyboardInterrupt:
        log.info("Stopped")


if __name__ == "__main__":
    main()
