"""F3: controlled initial impact and read-only playback of the computed cascade."""
from __future__ import annotations

import math
from bisect import bisect_right
from collections import Counter
import numpy as np

from . import orbits, protocol
from .breakup import BreakupParams, FRAGMENT_ID_BASE
from .drag_preview import DragPreviewServer, PreviewClock


def initial_impact(sim, *, altitude_km=800., mass_a_kg=9000., mass_b_kg=1000.,
                   radius_a_m=2.5, radius_b_m=1.5, speed_kms=10., t=600.,
                   seed=1, l_min_m=None, max_fragments=None):
    """Add two synthetic bodies on intersecting circular orbits, then collide them.

    Their velocity vectors, not an independent speed override, set the impact
    energy. The bodies are present from the epoch. Use a fresh catalogue only.
    """
    if sim.events or sim.drag_config is not None:
        raise ValueError('initial impact requires a fresh simulation without existing breakups or drag')
    vals = (altitude_km, mass_a_kg, mass_b_kg, radius_a_m, radius_b_m, speed_kms, t)
    if not all(math.isfinite(x) and x > 0 for x in vals):
        raise ValueError('initial impact parameters must be finite and positive')
    if altitude_km <= max(sim.config.reentry_altitude_km, orbits.R_EQ-orbits.R_MEAN):
        raise ValueError('initial impact must be above the re-entry threshold and Earth')
    if altitude_km > 2000.:
        raise ValueError('initial impact is restricted to LEO (up to 2000 km)')
    r = orbits.R_MEAN + altitude_km
    vc = math.sqrt(orbits.MU / r)
    if not 0 < speed_kms <= 2*vc:
        raise ValueError(f'impact speed must be in (0, {2*vc:.3f}] km/s for two circular orbits')
    angle = 2*math.asin(speed_kms/(2*vc))
    # Two circular paths cross at +x, with different inclinations.
    inc = np.array([math.pi/2-angle/2, math.pi/2+angle/2])
    el = orbits.Elements(np.full(2,r), np.zeros(2), inc, np.zeros(2), np.zeros(2), np.zeros(2))
    ids = []
    for oid in range(FRAGMENT_ID_BASE-1, FRAGMENT_ID_BASE-100001, -1):
        if not sim.table.has(oid):
            ids.append(oid)
            if len(ids)==2:
                break
    if len(ids)!=2:
        raise ValueError('no free synthetic object IDs')
    sim.table.add(ids, ['SYNTHETIC ROCKET BODY', 'SYNTHETIC PAYLOAD'], ['rocket_body','active'],
                  [mass_a_kg,mass_b_kg], [radius_a_m,radius_b_m], el, t_ref=t,
                  am_parent_type=["RB", "SC"], maneuverable=[False, True],
                  source_class=["rocket_body", "active_payload"], source_kind="forcing",
                  mass_source="forcing")
    ev = sim.trigger_breakup(*ids, t, BreakupParams(seed=seed, l_min_m=l_min_m, max_fragments=max_fragments))
    sim.name = 'cascade_initial_impact'
    sim.description = 'Full catalogue plus two synthetic intersecting circular orbits; controlled initial collision.'
    return ev


def event_lineage(sim, initial_count):
    """Return causal ancestry, not just the ordinal number of a collision."""
    result = {}
    for ev in sim.events:
        parents = sorted({int(sim.table.parent_event[sim.table.row(oid)])
                          for oid in (ev.id_a,ev.id_b)} - {-1})
        if any(p not in result for p in parents):
            raise ValueError('event ancestry is inconsistent')
        generation = 1 + max((result[p]['generation'] for p in parents), default=0)
        descends = any(p < initial_count or result[p]['descends_from_initial'] for p in parents)
        result[ev.event_id] = dict(parent_event_ids=parents, generation=generation,
                                   descends_from_initial=descends,
                                   origin='preloaded' if ev.event_id < initial_count else 'statistical_cube')
    return result


def annotate_report(sim, report):
    lineage = event_lineage(sim, report['initial_events'])
    report['initial_event_details'] = [dict(ev.summary(), **lineage[ev.event_id])
                                       for ev in sim.events[:report['initial_events']]]
    for event in report['events']:
        event.update(lineage[event['event_id']])
    report['descendant_collisions'] = sum(bool(x['parent_event_ids']) for x in report['events'])
    report['initial_descendant_collisions'] = sum(x['descends_from_initial'] for x in report['events'])
    report['max_generation'] = max((x['generation'] for x in lineage.values()),default=0)
    # Offspring: collisions that directly involve fragments of an earlier collision. Counted
    # only within the run, so late collisions have had little time (lower bound of R).
    children = Counter(p for x in lineage.values() for p in x['parent_event_ids'])
    report['children_of_initial'] = sum(children[e] for e in range(report['initial_events']))
    report['children_per_collision'] = sum(children.values()) / len(lineage) if lineage else None
    return report


class CascadeClock(PreviewClock):
    """Optionally stop at each recorded event crossed during forward playback."""
    def __init__(self, end, event_times, pause_at_events=False):
        super().__init__(end)
        self.event_times = sorted(set(event_times))
        self.pause_at_events = pause_at_events

    def advance(self, wall_dt):
        if self.pause_at_events and self.running and self.speed > 0 and wall_dt > 0:
            idx = bisect_right(self.event_times, self.t)
            if idx < len(self.event_times) and self.event_times[idx] <= min(self.max_t, self.t + self.speed*wall_dt):
                self.seek(self.event_times[idx])
                self.pause()
                return self.t
        return super().advance(wall_dt)


class CascadePreviewServer(DragPreviewServer):
    """Reuse the existing binary frame format and object-info/QA protocol.

    All events and rows are announced once; lifespan gates playback in both
    directions. No new physics, collision search or mutation during playback.
    """
    def __init__(self, sim, report, *args, pause_at_events=False, **kwargs):
        if sim.drag_time != report['end_s'] or sim.drag_config is None:
            raise ValueError('cascade history must be computed before playback')
        sim.clock = CascadeClock(report['end_s'], [ev.t for ev in sim.events], pause_at_events)
        sim.take_changes()
        super().__init__(sim,*args,**kwargs)
        self.report = report
        self.lineage = event_lineage(sim,report['initial_events'])

    async def _cmd_hello(self, client, msg, request_id):
        session = protocol.session(self.sim,'hello',request_id)
        session['drag_preview'] = self.metadata  # backward compatibility with F1 client
        session['cascade_preview'] = {
            'status':self.report['status'], 'completed':self.report['completed'],
            'pause_at_events':self.sim.clock.pause_at_events,
            'end_s':self.report['end_s'], 'requested_end_s':self.report['requested_end_s'],
            'initial_events':self.report['initial_events'],
            'statistical_collisions':self.report['secondary_collisions'],
            'descendant_collisions':self.report['descendant_collisions'],
        }
        for event in session['events']:
            event.update(self.lineage[event['event_id']])
        client.send_json(session)
        client.send_frame(protocol.state_message(self.sim))
