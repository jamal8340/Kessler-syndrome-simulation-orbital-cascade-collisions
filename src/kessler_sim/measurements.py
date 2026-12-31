"""Passive instrumentation of collision sampling, with no draws or propagation."""
import numpy as np
from . import orbits
from .failures import YEAR

EDGES = (0, 300, 500, 700, 900, 1100, 1300, 2000)
FOLLOW = 20

def band(h):
    # Final bin includes everything at or above 2000 km for reconciliation.
    return np.searchsorted(EDGES[1:], h, side='right')


class Exposure:
    """Object years in each shell at the actual stratified sampling times."""
    def __init__(self):
        self.steps = []

    def __call__(self, t, dt, r, year=None):
        h = np.sqrt(np.einsum('ij,ij->i',r,r))-orbits.R_MEAN
        counts = np.bincount(band(h), minlength=len(EDGES))
        self.steps.append((float(t), dt/YEAR, counts.tolist(), year))

    def finish(self, sim, report):
        tb, start, end = sim.table, report['start_s'], report['end_s']
        years = report['simulated_years']
        # Actual fragment IDs exclude any separate non-catastrophic survivor.
        cohorts = []
        for ev in sim.events:
            rows = np.fromiter((tb.row(i) for i in ev.fragment_ids), dtype=int)
            deaths = tb.t_destroyed[rows]
            durations = (np.minimum(deaths, end)-ev.t)/YEAR
            if np.any(durations < 0):
                raise ValueError('negative observed duration')
            age = (end-ev.t)/YEAR
            cohorts.append(dict(event=int(ev.event_id), total=len(rows),
                life20_sum=float(np.minimum(durations, FOLLOW).sum()) if age>=FOLLOW else None,
                lost20=int(np.sum(deaths<=ev.t+FOLLOW*YEAR)) if age>=FOLLOW else None,
                remaining={str(y):int(np.sum(deaths>ev.t+y*YEAR)) for y in (1,10,20,25,50,100) if age>=y},
                final=int(np.sum(deaths>end)), years_observed=age,
                mean_observed=float(durations.mean()) if len(rows) else None))
        # The V4 clock names the year of each interval; a sample at its right end
        # still belongs to it. Older runs infer the year from the sample time.
        size = max([int(np.ceil(years))] + [y+1 for *_, y in self.steps if y is not None])
        shell_years = np.zeros((size,len(EDGES)))
        for t, weight, counts, year in self.steps:
            i = min(size-1, int((t-start)/YEAR)) if year is None else year
            shell_years[i] += np.array(counts)*weight
        report.update(shell_edges_km=EDGES, object_years_by_year=shell_years.tolist(),
                      cohorts=cohorts, follow_years=FOLLOW)
