"""F2: seeded statistical Cube-method collisions, independent of Unity.

A random time within each interval estimates the integral of the instantaneous
pair rate. A hit is a statistical encounter, not an exact conjunction.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
import numpy as np

from . import orbits
from .breakup import BreakupParams, FRAGMENT_IDS_PER_EVENT
from .failures import failed_by, schedule_failures

DAY = 86400.
YEAR = 365.25 * DAY
DEFAULT_ACTIVE_PAIR_AVOIDANCE = 0.9
# Mean altitude (a - mean Earth radius) bins of the population histograms in the report [km];
# objects above the last edge are counted separately.
ALTITUDE_BINS_KM = tuple(float(x) for x in range(150, 2001, 50))


@dataclass(frozen=True)
class CubeConfig:
    cube_km: float = 10.
    step_s: float = DAY
    seed: int = 1
    exclude_siblings: bool = True
    sampling: str = 'random'
    grid: str = 'random'
    probability: str = 'linear'
    sibling_cooldown_s: float = DAY
    min_fragment_size_m: float | None = None
    max_fragments: int | None = None
    active_pair_avoidance: float = 0.  # sensitivity only, not calibrated
    # None preserves the original Cube method. Explicit radius selects I-CUBE.
    encounter_radius_km: float | None = None
    # Experimental bound for deviations from the frozen mean ellipses, for
    # controlled-controlled pairs only. None disables the geometric screen.
    controlled_geometry_margin_km: float | None = None
    single_avoidance: float = 0.  # exactly one controlled object

    def __post_init__(self):
        if not np.isfinite(self.single_avoidance) or not 0 <= self.single_avoidance <= 1:
            raise ValueError("single avoidance must be in [0, 1]")
        if not np.isfinite(self.active_pair_avoidance) or not 0 <= self.active_pair_avoidance <= 1:
            raise ValueError("active pair avoidance must be in [0, 1]")
        if any(not np.isfinite(x) or x <= 0 for x in (self.cube_km, self.step_s)):
            raise ValueError('cube size and step must be finite and positive')
        if self.encounter_radius_km is not None and (not np.isfinite(self.encounter_radius_km) or self.encounter_radius_km <= 0):
            raise ValueError('encounter radius must be finite and positive')
        if self.controlled_geometry_margin_km is not None:
            if self.encounter_radius_km is None:
                raise ValueError('geometry screening requires an explicit encounter radius')
            if not np.isfinite(self.controlled_geometry_margin_km) or self.controlled_geometry_margin_km < 0:
                raise ValueError('controlled geometry margin must be finite and nonnegative')
        if not isinstance(self.seed, (int, np.integer)) or self.seed < 0:
            raise ValueError('seed must be a nonnegative integer')
        if self.sampling not in ('random', 'endpoint') or self.grid not in ('random', 'fixed') or self.probability not in ('linear', 'poisson'):
            raise ValueError('invalid sampling, grid or probability model')
        if not np.isfinite(self.sibling_cooldown_s) or self.sibling_cooldown_s < 0:
            raise ValueError('sibling cooldown must be finite and nonnegative')
        if self.min_fragment_size_m is not None and (not np.isfinite(self.min_fragment_size_m) or self.min_fragment_size_m <= 0):
            raise ValueError('minimum fragment size must be finite and positive')
        if self.max_fragments is not None and (not isinstance(self.max_fragments, (int, np.integer)) or not 0 < self.max_fragments < FRAGMENT_IDS_PER_EVENT):
            raise ValueError(f'max_fragments must be in [1, {FRAGMENT_IDS_PER_EVENT - 1}]')


def year_tick(start_s, year, j, k):
    """Node j of year `year` on the V4 clock; node k is the exact year boundary.

    Every node is computed from the start of its year, so rounding cannot accumulate
    into extra or missing ticks.
    """
    if j == k:
        return start_s + (year + 1) * YEAR
    return start_s + year * YEAR + j * YEAR / k


def step_slack(t_right):
    """Largest rounding excess of an interval over its nominal length [s]."""
    return 8. * np.spacing(max(1., abs(t_right)))


def sample_time(t0, t1, u):
    """Sample instant in (t0, t1] for a uniform number u in [0, 1)."""
    return float(min(t1, max(np.nextafter(t0, t1), t0 + (t1 - t0) * u)))


def collision_intensity(v_rel_kms, radius_a_m, radius_b_m, dt_s, cube_km):
    """Dimensionless exposure; real radii in metres, other distances in km."""
    v, a, b, dt, cube = np.broadcast_arrays(*[np.asarray(x, float) for x in (v_rel_kms, radius_a_m, radius_b_m, dt_s, cube_km)])
    if any(not np.isfinite(x).all() for x in (v, a, b, dt, cube)) or any((x < 0).any() for x in (v, a, b, dt)) or (cube <= 0).any():
        raise ValueError('invalid collision probability inputs')
    with np.errstate(over='ignore', divide='ignore', invalid='ignore', under='ignore'):
        lam = v * np.pi * ((a + b) / 1000.)**2 * dt / cube**3
    if not np.isfinite(lam).all():
        raise ValueError('collision intensity outside numerical range')
    return lam


def collision_probability(v_rel_kms, radius_a_m, radius_b_m, dt_s, cube_km, *, model='linear'):
    lam = collision_intensity(v_rel_kms, radius_a_m, radius_b_m, dt_s, cube_km)
    if model == 'linear':
        return np.minimum(1., lam)
    if model == 'poisson':
        return -np.expm1(-lam)
    raise ValueError('unknown probability model')


@dataclass(frozen=True)
class CubeSample:
    pairs: np.ndarray
    candidate_count: int
    expected_collisions: float
    saturated_count: int  # intensity >= 1, even for Poisson mode
    expected_intensity: float = 0.
    drawn_count: int = 0
    sibling_excluded_count: int = 0
    pair_intensities: tuple[float, ...] = ()
    geometry_excluded_count: int = 0


def sphere_pairs(ids, positions_km, radius_km):
    """All unordered pairs within a sphere, in stable object-ID order.

    Exact Euclidean query, including neighbouring cells and duplicate positions.
    A KD tree avoids an all-pairs distance matrix. No arbitrary grid enters
    the collision kernel. Caller validates unique IDs and finite states.
    """
    from scipy.spatial import cKDTree

    order = np.argsort(ids, kind='stable')
    pairs = cKDTree(np.asarray(positions_km, float)[order]).query_pairs(
        radius_km, eps=0., output_type='ndarray')
    if len(pairs):
        pairs = pairs[np.lexsort((pairs[:, 1], pairs[:, 0]))]
    return order[pairs[:, 0]], order[pairs[:, 1]]


def sphere_intensity(v_rel_kms, radius_a_m, radius_b_m, dt_s, encounter_radius_km):
    """I-CUBE exposure using sphere volume, not the bounding cube volume."""
    radius = np.asarray(encounter_radius_km, float)
    if not np.isfinite(radius).all() or (radius <= 0).any():
        raise ValueError('invalid encounter radius')
    return collision_intensity(v_rel_kms, radius_a_m, radius_b_m, dt_s,
                               np.cbrt(4. * np.pi / 3.) * radius)


def controlled_radial_exclusion(i, j, active, rp, ra, radii_m, margin_km):
    """Sufficient non-overlap condition for frozen nominal Kepler ellipses.

    The margin is a bound on *relative* radial deviations, not measured TLE
    uncertainty. Never apply this optional approximation to uncontrolled pairs.
    """
    gap = np.maximum(rp[i] - ra[j], rp[j] - ra[i])
    hard_body = (radii_m[i] + radii_m[j]) / 1000.
    return active[i] & active[j] & (gap > hard_body + margin_km)


def controlled_geometry_exclusion(i, j, active, r, v, rp, ra, radii_m, margin_km):
    """Conservative separation bound for two frozen nominal Kepler ellipses.

    If points on the two orbital planes can approach within D, each point
    must lie within asin(D / (rp * sin(I))) of a mutual node. Bound the
    radial intervals in both node neighbourhoods, and check opposite nodes
    using their projections along the node line. Degenerate/co-planar cases
    fall back to the radial-range bound. D includes hard-body radius and an
    *assumed bound on relative 3D position deviations*, not a covariance.
    No filtering of a pair involving an uncontrolled object.
    """
    # A small numerical guard makes exclusion conservative at equality.
    margin = margin_km + 1e-6
    excluded = controlled_radial_exclusion(i,j,active,rp,ra,radii_m,margin)
    selected = np.flatnonzero(active[i] & active[j] & ~excluded)
    if not len(selected):
        return excluded
    a,b = i[selected],j[selected]
    h1,h2 = np.cross(r[a],v[a]),np.cross(r[b],v[b])
    hmag1,hmag2 = np.linalg.norm(h1,axis=1),np.linalg.norm(h2,axis=1)
    rmag1,rmag2 = np.linalg.norm(r[a],axis=1),np.linalg.norm(r[b],axis=1)
    good = (hmag1>0)&(hmag2>0)&(rmag1>0)&(rmag2>0)
    n1 = h1/np.where(good,hmag1,1.)[:,None]
    n2 = h2/np.where(good,hmag2,1.)[:,None]
    e1 = np.cross(v[a],h1)/orbits.MU-r[a]/np.where(good,rmag1,1.)[:,None]
    e2 = np.cross(v[b],h2)/orbits.MU-r[b]/np.where(good,rmag2,1.)[:,None]
    p1,p2 = hmag1**2/orbits.MU,hmag2**2/orbits.MU
    em1,em2 = np.linalg.norm(e1,axis=1),np.linalg.norm(e2,axis=1)
    # Standalone callers can supply arbitrary states. Do not extrapolate a
    # node bound unless their supplied radial ranges agree with these conics.
    good &= (em1<1.)&(em2<1.)
    good &= np.isclose(p1,rp[a]*(1.+em1),rtol=1e-9,atol=1e-6)
    good &= np.isclose(p2,rp[b]*(1.+em2),rtol=1e-9,atol=1e-6)
    good &= np.isclose(p1,ra[a]*(1.-em1),rtol=1e-9,atol=1e-6)
    good &= np.isclose(p2,ra[b]*(1.-em2),rtol=1e-9,atol=1e-6)
    line = np.cross(n1,n2)
    sin_i = np.linalg.norm(line,axis=1)
    good &= sin_i>1e-8
    unit = line/np.where(good,sin_i,1.)[:,None]
    distance = (radii_m[a]+radii_m[b])/1000.+margin
    q1 = distance/(rp[a]*np.where(good,sin_i,1.))
    q2 = distance/(rp[b]*np.where(good,sin_i,1.))
    good &= (q1<1.)&(q2<1.)
    q1,q2 = np.minimum(q1,1.),np.minimum(q2,1.)
    c1,c2 = np.sqrt(1.-q1*q1),np.sqrt(1.-q2*q2)
    good &= rp[a]*c1+rp[b]*c2>distance  # opposite nodes cannot meet
    def intervals(e,n,p,q,c):
        dot = np.einsum('ij,ij->i',e,unit)
        tang = np.einsum('ij,ij->i',e,np.cross(n,unit))
        variation = np.abs(dot)*(1.-c)+np.abs(tang)*q
        # When a denominator bound is nonpositive, decline to screen.
        out=[]
        for sign in (-1.,1.):
            lo,hi = 1.+sign*dot-variation,1.+sign*dot+variation
            valid = (lo>0.)&(hi>0.)
            out.append((p/np.where(valid,hi,1.),p/np.where(valid,lo,1.),valid))
        return out
    for (lo1,hi1,ok1),(lo2,hi2,ok2) in zip(intervals(e1,n1,p1,q1,c1),intervals(e2,n2,p2,q2,c2)):
        good &= ok1&ok2&(np.maximum(lo1-hi2,lo2-hi1)>distance)
    excluded[selected[good]]=True
    return excluded


def _sample_sphere(ids, r, v, radii, parents, ages, active, cfg, rng, dt, radial_ranges_km, finder=sphere_pairs,
                   observe=None):
    i, j = finder(ids, r, cfg.encounter_radius_km)
    excluded = geometry_excluded = 0
    if cfg.exclude_siblings:
        young = ages < cfg.sibling_cooldown_s
        skip = (parents[i] >= 0) & (parents[i] == parents[j]) & (young[i] | young[j])
        excluded = int(skip.sum())
        i, j = i[~skip], j[~skip]
    if cfg.controlled_geometry_margin_km is not None:
        if radial_ranges_km is None:
            raise ValueError('geometry screening requires perigee/apogee radii')
        ranges = np.asarray(radial_ranges_km, float)
        if (ranges.shape != (len(ids), 2) or not np.isfinite(ranges).all()
                or (ranges[:, 0] <= 0).any() or (ranges[:, 1] < ranges[:, 0]).any()):
            raise ValueError('invalid radial ranges')
        skip = controlled_geometry_exclusion(i, j, active, r, v, ranges[:, 0], ranges[:, 1],
                                             radii, cfg.controlled_geometry_margin_km)
        geometry_excluded = int(skip.sum())
        i, j = i[~skip], j[~skip]
    lam = sphere_intensity(np.linalg.norm(v[i] - v[j], axis=1), radii[i], radii[j],
                           dt, cfg.encounter_radius_km)
    return _draw(ids, i, j, lam, active, cfg, rng, excluded, geometry_excluded, observe)


def pair_weights(i, j, active, cfg):
    """Avoidance factor of each pair: 1 - q2 for two controlled objects, 1 - q1 for one."""
    a, b = np.broadcast_arrays(active[i], active[j])
    return np.where(a & b, 1. - cfg.active_pair_avoidance,
                    np.where(a ^ b, 1. - cfg.single_avoidance, 1.))


def _draw(ids, i, j, lam, active, cfg, rng, excluded, geometry_excluded=0, observe=None):
    """`observe(i, j, x, lam, p, hit)` receives the pairs passively; x is before avoidance."""
    x = None if observe is None else lam.copy()
    lam *= pair_weights(i, j, active, cfg)
    p = np.minimum(1., lam) if cfg.probability == 'linear' else -np.expm1(-lam)
    uniform = rng.random(len(p))
    draw = np.flatnonzero(uniform < p)
    if observe is not None:
        observe(i, j, x, lam, p, uniform < p)
    chosen, chosen_intensities, used = [], [], set()
    for k in rng.permutation(draw):
        a, b = int(ids[i[k]]), int(ids[j[k]])
        if a not in used and b not in used:
            chosen.append((a, b))
            chosen_intensities.append(float(lam[k]))
            used.update((a, b))
    return CubeSample(np.asarray(chosen, dtype=np.int64).reshape(-1, 2), len(p),
                      float(p.sum()), int(np.count_nonzero(lam >= 1.)),
                      float(lam.sum()), len(draw), excluded, tuple(chosen_intensities),
                      geometry_excluded)


def sample_pairs(ids, positions_km, velocities_kms, radii_m, parent_events, config, rng, *,
                 dt_s=None, ages_s=None, grid_offset_km=None, intact_active=None, radial_ranges_km=None, finder=sphere_pairs,
                 dt_slack_s=0., observe=None):
    """One draw per unordered eligible pair. Ages are measured at the sample time.

    A shared parent_event is excluded only while either sibling is younger than
    the cooldown. For standalone calls without ages, assume newborn siblings.
    A common random grid translation avoids systematic fixed-boundary bias.
    """
    dt = config.step_s if dt_s is None else float(dt_s)
    ids = np.asarray(ids, dtype=np.int64)
    n = len(ids)
    r, v = np.asarray(positions_km, float), np.asarray(velocities_kms, float)
    radii, parents = np.asarray(radii_m, float), np.asarray(parent_events, np.int64)
    ages = np.zeros(n) if ages_s is None else np.asarray(ages_s, float)
    active = np.zeros(n, dtype=bool) if intact_active is None else np.asarray(intact_active, bool)
    if active.shape != (n,):
        raise ValueError("invalid intact_active shape")
    if (config.single_avoidance or config.active_pair_avoidance or config.controlled_geometry_margin_km is not None) and intact_active is None:
        raise ValueError("avoidance or geometry screening requires intact-active flags")
    if ids.shape != (n,) or r.shape != (n, 3) or v.shape != (n, 3) or radii.shape != (n,) or parents.shape != (n,) or ages.shape != (n,):
        raise ValueError('invalid sample shapes')
    if len(np.unique(ids)) != n or not np.isfinite(r).all() or not np.isfinite(v).all() or not np.isfinite(radii).all() or (radii < 0).any() or np.isnan(ages).any() or (ages < 0).any():
        raise ValueError('invalid sample values')
    if not np.isfinite(dt) or not 0 < dt <= config.step_s + dt_slack_s:
        raise ValueError('invalid sample interval')
    if config.encounter_radius_km is not None:
        # I-CUBE does not consume grid randomness and does not use cube_km.
        return _sample_sphere(ids, r, v, radii, parents, ages, active, config, rng,
                              dt, radial_ranges_km, finder, observe)
    if grid_offset_km is None:
        grid_offset_km = rng.uniform(0., config.cube_km, 3) if config.grid == 'random' else np.zeros(3)
    offset = np.asarray(grid_offset_km, float)
    if offset.shape != (3,) or not np.isfinite(offset).all() or (offset < 0).any() or (offset >= config.cube_km).any():
        raise ValueError('invalid grid translation')
    cells = np.floor((r + offset) / config.cube_km)
    if not np.isfinite(cells).all() or (np.abs(cells) >= 2**63).any():
        raise ValueError('cube index out of range')
    cells = cells.astype(np.int64)
    order = np.lexsort((ids, cells[:, 2], cells[:, 1], cells[:, 0]))
    ordered = cells[order]
    bounds = np.r_[0, np.flatnonzero(np.any(ordered[1:] != ordered[:-1], axis=1)) + 1, n]
    # Vectorise small cells without changing the order of pairs or random draws.
    # Retain the streaming path for dense cells (e.g. a newborn cloud).
    sizes = np.diff(bounds)
    if sizes.max(initial=0) <= 32:
        left = np.flatnonzero(np.all(ordered[1:] == ordered[:-1], axis=1))
        lengths = bounds[np.searchsorted(bounds, left, side='right')] - left - 1
        starts = np.cumsum(lengths) - lengths
        a = np.repeat(left, lengths)
        b = a + 1 + np.arange(len(a)) - np.repeat(starts, lengths)
        i, j = order[a], order[b]
        excluded = 0
        if config.exclude_siblings:
            skip = ((parents[i] >= 0) & (parents[i] == parents[j]) &
                    (np.minimum(ages[i], ages[j]) < config.sibling_cooldown_s))
            excluded = int(skip.sum())
            i, j = i[~skip], j[~skip]
        lam = collision_intensity(np.linalg.norm(v[j]-v[i], axis=1), radii[i], radii[j], dt, config.cube_km)
        return _draw(ids, i, j, lam, active, config, rng, excluded, observe=observe)
    hits = []
    count = saturated = excluded = 0
    expected = intensity = 0.
    young = ages < config.sibling_cooldown_s
    for group in np.flatnonzero(np.diff(bounds) > 1):
        idx = order[bounds[group]:bounds[group+1]]
        if config.exclude_siblings and parents[idx[0]] >= 0 and np.all(parents[idx] == parents[idx[0]]) and young[idx].all():
            excluded += len(idx) * (len(idx)-1) // 2
            continue
        for k, i in enumerate(idx[:-1]):
            j = idx[k+1:]
            if config.exclude_siblings and parents[i] >= 0:
                skip = (parents[j] == parents[i]) & (young[i] | young[j])
                excluded += int(np.count_nonzero(skip))
                j = j[~skip]
            if not len(j):
                continue
            lam = collision_intensity(np.linalg.norm(v[j]-v[i], axis=1), radii[i], radii[j], dt, config.cube_km)
            x = lam
            lam = lam * pair_weights(i, j, active, config)
            p = np.minimum(1., lam) if config.probability == 'linear' else -np.expm1(-lam)
            count += len(j)
            expected += float(p.sum())
            intensity += float(lam.sum())
            saturated += int(np.count_nonzero(lam >= 1.))
            mask = rng.random(len(j)) < p
            if observe is not None:
                observe(np.full(len(j), i), j, x, lam, p, mask)
            for other, pair_lam in zip(j[mask], lam[mask]):
                hits.append((int(ids[i]), int(ids[other]), float(pair_lam)))
    chosen, chosen_intensities, used = [], [], set()
    for k in rng.permutation(len(hits)):
        a, b, pair_lam = hits[k]
        if a not in used and b not in used:
            chosen.append((a, b))
            chosen_intensities.append(pair_lam)
            used.update((a, b))
    return CubeSample(np.asarray(chosen, dtype=np.int64).reshape(-1, 2), count, expected, saturated, intensity, len(hits), excluded, tuple(chosen_intensities))


class CascadeSampler:
    """Forward-only driver. One stratified time sample per interval."""
    def __init__(self, sim, config=CubeConfig(), *, start_s=0.):
        start = float(start_s)
        if not np.isfinite(start) or (sim.events and start < sim.events[-1].t):
            raise ValueError('start must not precede existing events')
        if sim.drag_time is not None and start < sim.drag_time:
            raise ValueError('start must not precede committed drag history')
        self.sim, self.config, self.time = sim, config, start
        streams = np.random.SeedSequence(config.seed).spawn(4)
        self.time_rng, self.grid_rng, self.rng, self.breakup_rng = [np.random.default_rng(s) for s in streams]
        self.observer = None
        self.pair_observer = None
        self.last_sample_time = None
        if sim.drag_time is not None:
            sim.advance_drag(start)

    def step(self, t, *, year=None):
        """Sample within (time,t], commit collisions there, then advance drag to t.

        The full interval is the quadrature weight. Alive-at-sample is the
        integrand indicator (including scheduled births/deaths); do not also
        multiply by partial lifetimes in random mode. Newborns from a hit can
        only be sampled in a later interval. Endpoint mode is a biased baseline.

        `year` (V4 clock only) is the index of the year the interval belongs to. The
        interval may then exceed step_s by rounding and is passed on unclipped.
        """
        t = float(t)
        dt = t - self.time
        slack = 0. if year is None else step_slack(t)
        if not np.isfinite(t) or not 0 < dt <= self.config.step_s + slack:
            raise ValueError('steps must advance by at most step_s')
        sim, cfg = self.sim, self.config
        if (sim.events and sim.events[-1].t > self.time) or (sim.drag_time is not None and sim.drag_time > self.time):
            raise ValueError('simulation was advanced externally')
        at = t if cfg.sampling == 'endpoint' else sample_time(self.time, t, self.time_rng.random())
        self.last_sample_time = at
        if sim.drag_time is not None:
            sim.advance_drag(at)
        tb = sim.table
        rows = tb.alive_rows(at)
        if cfg.sampling == 'endpoint':
            rows = rows[tb.t_created[rows] <= self.time]
        radial_ranges = None
        if cfg.controlled_geometry_margin_km is not None:
            el = tb.elements_at(at, rows)
            r, v = orbits.elements_to_state(el, 0.)
            radial_ranges = np.column_stack((orbits.perigee_radius(el), orbits.apogee_radius(el)))
        else:
            r, v = tb.states(at, rows)
        if self.observer is not None:
            if year is None:
                self.observer(at, dt, r)
            else:
                self.observer(at, dt, r, year=year)
        offset = self.grid_rng.uniform(0., cfg.cube_km, 3) if cfg.grid == 'random' else np.zeros(3)
        finder = sphere_pairs
        if sim.fast_forward:
            from .fast_drag import sphere_pairs as finder
        watch = self.pair_observer
        if watch is not None:
            watch.begin(sim, rows, at, dt, year, r, v, cfg)
        sample = sample_pairs(tb.ids[rows], r, v, tb.radius_m[rows], tb.parent_event[rows], cfg, self.rng,
                              dt_s=dt, ages_s=at-tb.t_created[rows], grid_offset_km=offset,
                              intact_active=tb.controlled(at, rows), radial_ranges_km=radial_ranges, finder=finder,
                              dt_slack_s=slack, observe=None if watch is None else watch.pairs)
        if watch is not None:
            watch.end(sim, sample)
        events = []
        for a, b in sample.pairs:
            seed = int(self.breakup_rng.integers(0, 2**32, dtype=np.uint64))
            events.append(sim.trigger_breakup(int(a), int(b), at, BreakupParams(seed=seed,
                          l_min_m=cfg.min_fragment_size_m, max_fragments=cfg.max_fragments)))
        if sim.drag_time is not None:
            sim.advance_drag(t)
        self.time = t
        return sample, events


def run_batch(sim, cfg, duration, *, start_s=0., max_objects=100_000, max_catalogue=250_000,
              progress_every_days=30., record_every_days=30., progress=None, observer=None,
              ticks_per_year=None, on_year_end=None, pair_observer=None):
    """Run and return JSON-compatible statistics; limits are checked after each tick.

    This is a report, not a serialized simulation/replay. Limit stops preserve
    all completed events; no objects are silently deleted to meet a limit.

    ticks_per_year selects the V4 clock: whole years only, exactly that many ticks per
    year, one history record at every year boundary (record_every_days is ignored) and
    the limits checked also after the last tick. on_year_end(sim, year, t) is called
    after the collisions, drag and limit check of year 1, 2, ..., before its record.
    """
    from time import perf_counter
    if not np.isfinite(duration) or duration <= 0 or not np.isfinite(start_s + duration) or start_s + duration <= start_s:
        raise ValueError('invalid duration')
    if any(not isinstance(x, (int, np.integer)) or x < 0 for x in (max_objects, max_catalogue)):
        raise ValueError('limits must be nonnegative integers (0 disables)')
    if not np.isfinite(progress_every_days) or progress_every_days < 0 or not np.isfinite(record_every_days) or record_every_days <= 0:
        raise ValueError('invalid reporting interval')
    k = ticks_per_year
    if k is None:
        if on_year_end is not None:
            raise ValueError('on_year_end needs ticks_per_year')
    else:
        if not isinstance(k, (int, np.integer)) or k <= 0:
            raise ValueError('ticks_per_year must be a positive integer')
        if abs(cfg.step_s - YEAR / k) > np.spacing(YEAR / k):
            raise ValueError('step_s must equal one year divided by ticks_per_year')
        horizon = int(round(duration / YEAR))
        if horizon < 1 or abs(duration - horizon * YEAR) > 1e-6:
            raise ValueError('the V4 clock runs whole years only')
    sampler = CascadeSampler(sim, cfg, start_s=start_s)
    sampler.observer = observer
    sampler.pair_observer = pair_observer
    initial_events = len(sim.events)
    began = perf_counter()
    count = saturated = ticks = drawn = excluded = conflicts = geometry_excluded = 0
    expected = intensity = 0.
    end = start_s + duration if k is None else year_tick(start_s, horizon - 1, k, k)
    initial_alive = len(sim.table.alive_rows(start_s))
    peak_alive = initial_alive
    history, events = [], []
    edges = np.asarray(ALTITUDE_BINS_KM)
    status = 'completed'
    next_record = start_s + record_every_days * DAY
    next_progress = start_s + progress_every_days * DAY if progress_every_days else np.inf

    def snapshot():
        tb, t = sim.table, sampler.time
        rows = tb.alive_rows(t)
        from collections import Counter
        categories = Counter(tb.category[rows])
        mean_alt = tb.elements_at(t, rows).a - orbits.R_MEAN
        fragment = tb.parent_event[rows] >= 0
        return dict(t=t, days=(t-start_s)/DAY, alive=len(rows),
                    catalogue_rows=len(tb), by_category=dict(categories),
                    expected_collisions=expected, expected_intensity=intensity, saturated_pairs=saturated,
                    fragments_alive=int(fragment.sum()),
                    leo_alive=int(np.count_nonzero(mean_alt <= 2000.)),
                    leo_10cm=int(np.count_nonzero((mean_alt <= 2000.) & (tb.radius_m[rows] >= .05))),
                    alive_mass_kg=float(tb.mass_kg[rows].sum()),
                    # characteristic size Lc = 2 * radius (fragments: NASA SBM Lc)
                    alive_10cm=int(np.count_nonzero(2. * tb.radius_m[rows] >= 0.1)),
                    controlled=int(np.count_nonzero(tb.controlled(t, rows))),
                    failed=failed_by(tb, t),
                    alt_hist=np.histogram(mean_alt, edges)[0].tolist(),
                    alt_hist_fragments=np.histogram(mean_alt[fragment], edges)[0].tolist(),
                    alt_above=int(np.count_nonzero(mean_alt > edges[-1])),
                    collisions=len(events), drag_reentries=len(sim.reentries))

    def limit_reason(alive):
        if max_objects and alive >= max_objects:
            return 'max_objects'
        if max_catalogue and len(sim.table) >= max_catalogue:
            return 'max_catalogue'
        return None

    history.append(snapshot())
    status = limit_reason(initial_alive) or 'completed'
    while status == 'completed' and sampler.time < end:
        if k is None:
            year, target = None, min(end, sampler.time + cfg.step_s)
            # Floating-point rounding can make (target-time) slightly larger than step_s.
            if target - sampler.time > cfg.step_s:
                target = np.nextafter(target, sampler.time)
        else:
            year, j = divmod(ticks, k)
            target = year_tick(start_s, year, j + 1, k)
        if target <= sampler.time:
            raise ValueError('time step too small to advance clock')
        sample, hits = sampler.step(target, year=year)
        ticks += 1
        count += sample.candidate_count
        expected += sample.expected_collisions
        intensity += sample.expected_intensity
        saturated += sample.saturated_count
        drawn += sample.drawn_count
        excluded += sample.sibling_excluded_count
        geometry_excluded += sample.geometry_excluded_count
        conflicts += sample.drawn_count-len(hits)
        for ev, pair_lam in zip(hits, sample.pair_intensities):
            summary = ev.summary()
            summary['origin'] = 'statistical_cube'
            pair_rows = [sim.table.row(oid) for oid in (ev.id_a,ev.id_b)]
            summary['controlled_count'] = int(sim.table.controlled(ev.t, pair_rows).sum())
            summary['encounter_kernel'] = 'sphere' if cfg.encounter_radius_km is not None else 'cube'
            summary['cube_intensity'] = pair_lam
            summary['cube_probability'] = float(min(1., pair_lam) if cfg.probability == 'linear' else -np.expm1(-pair_lam))
            events.append(summary)
        alive = len(sim.table.alive_rows(sampler.time))
        peak_alive = max(peak_alive, alive)
        if k is None:
            status = (limit_reason(alive) or 'completed') if sampler.time < end else 'completed'
            due = sampler.time >= next_record or sampler.time == end
        else:
            status = limit_reason(alive) or 'completed'
            due = ticks % k == 0
            if due and status == 'completed' and on_year_end is not None:
                on_year_end(sim, ticks // k, sampler.time)
        if due or status != 'completed':
            history.append(snapshot())
            next_record = start_s + (np.floor((sampler.time-start_s)/(record_every_days*DAY))+1)*record_every_days*DAY
        if sampler.time >= next_progress:
            if progress is not None:
                progress(snapshot())
            next_progress = start_s + (np.floor((sampler.time-start_s)/(progress_every_days*DAY))+1)*progress_every_days*DAY
    if history[-1]['t'] != sampler.time:
        history.append(snapshot())
    report = dict(status=status, completed=(status == 'completed' and sampler.time >= end),
                start_s=start_s, end_s=sampler.time, requested_end_s=end, years=duration/YEAR,
                simulated_years=(sampler.time-start_s)/YEAR, config=asdict(cfg),
                breakup_config=asdict(sim.config),
                seed=cfg.seed, step_s=cfg.step_s, cube_km=cfg.cube_km, exclude_siblings=cfg.exclude_siblings,
                max_objects=max_objects, max_catalogue=max_catalogue, record_every_days=record_every_days,
                stationkeeping=sim.drag_config.stationkeeping if sim.drag_config is not None else None,
                epoch_jd=sim.epoch_jd, drag_config=asdict(sim.drag_config) if sim.drag_config is not None else None,
                failures=sim.failure_config, controlled_initial=history[0]['controlled'],
                controlled_final=history[-1]['controlled'], failed_by_end=history[-1]['failed'],
                altitude_bins_km=list(ALTITUDE_BINS_KM),
                initial_events=initial_events, initial_alive=initial_alive, final_alive=history[-1]['alive'],
                peak_alive_at_tick=peak_alive, catalogue_rows=len(sim.table), ticks=ticks,
                secondary_collisions=len(events), drag_reentries=len(sim.reentries), candidate_pairs=count,
                expected_collisions=expected, expected_intensity=intensity, saturated_pairs=saturated,
                drawn_collisions=drawn, conflict_rejections=conflicts, sibling_excluded_pairs=excluded,
                geometry_excluded_pairs=geometry_excluded,
                encounter_kernel='sphere' if cfg.encounter_radius_km is not None else 'cube',
                elapsed_s=perf_counter()-began, history=history, events=events)
    if k is not None:
        report['ticks_per_year'] = int(k)
        if report['completed']:
            report['years'] = report['simulated_years'] = float(horizon)
    from .cascade_preview import annotate_report
    return annotate_report(sim, report)


def build_parser():
    """Command-line options of one cascade run (also used by kessler_sim.ensemble)."""
    import argparse
    from pathlib import Path
    from .drag import SOLAR_CYCLES

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scenario', default='catalogue')
    parser.add_argument('--years', type=float, default=1.)
    parser.add_argument('--step-s', type=float, default=DAY)
    parser.add_argument('--cube-km', type=float, default=10., help='legacy Cube cell width; ignored with --encounter-radius-km')
    parser.add_argument('--encounter-radius-km', type=float, default=None, help='experimental I-CUBE sphere radius; no grid dependence, physical smoothing scale remains uncalibrated')
    parser.add_argument('--controlled-geometry-margin-km', type=float, default=None, help='experimental frozen-ellipse radial/node screen for controlled pairs; assumed relative position bound in km; omitted = disabled')
    parser.add_argument('--seed', type=int, default=1)
    parser.add_argument('--sampling', choices=['random','endpoint'], default='random')
    parser.add_argument('--grid', choices=['random','fixed'], default='random')
    parser.add_argument('--probability', choices=['linear','poisson'], default='linear')
    parser.add_argument('--sibling-cooldown-s', type=float, default=DAY)
    parser.add_argument('--include-siblings', action='store_true')
    parser.add_argument('--no-stationkeeping', action='store_true')
    parser.add_argument('--density-scale', type=float, default=1., help='multiply atmospheric density (sensitivity runs), default 1')
    parser.add_argument('--f107', type=float, default=None, help='constant solar flux F10.7 [70-250 sfu]: NRLMSIS 2.1 density table instead of the static one')
    parser.add_argument('--solar-cycle', choices=sorted(SOLAR_CYCLES), default=None, help='time-varying F10.7 from the NASA MSFC prediction: low/nominal/high = 5th/50th/95th percentile')
    parser.add_argument('--failure-rate', type=float, default=0., help='annual probability that a controlled satellite loses control (stops keeping its orbit and avoiding collisions), 0..1; 1 = global failure at the start')
    parser.add_argument('--min-fragment-size-m', type=float, default=None, help='override scenario minimum for sampled collisions')
    parser.add_argument('--max-fragments', type=int, default=None, help='override scenario expected fragment cap for sampled collisions')
    parser.add_argument('--max-objects', type=int, default=100_000, help='stop after tick at this live population; 0 disables')
    parser.add_argument('--max-catalogue', type=int, default=250_000, help='stop after tick at this total table size; 0 disables')
    parser.add_argument('--progress-every-days', type=float, default=30., help='stderr progress, 0 disables')
    parser.add_argument('--record-every-days', type=float, default=30., help='minimum requested history cadence (at tick boundaries)')
    parser.add_argument('--output', type=Path, help='save report JSON (not a replay archive)')
    parser.add_argument('--active-pair-avoidance', type=float, default=DEFAULT_ACTIVE_PAIR_AVOIDANCE, help='experimental hazard reduction for two controlled satellites, 0..1; not calibrated')
    parser.add_argument('--single-avoidance', type=float, default=0., help='hazard reduction with exactly one controlled body, 0..1')
    parser.add_argument('--initial-impact', action='store_true', help='add controlled synthetic collision to fresh catalogue')
    parser.add_argument('--impact-altitude-km', type=float, default=800.)
    parser.add_argument('--impact-mass-a-kg', type=float, default=9000.)
    parser.add_argument('--impact-mass-b-kg', type=float, default=1000.)
    parser.add_argument('--impact-radius-a-m', type=float, default=2.5)
    parser.add_argument('--impact-radius-b-m', type=float, default=1.5)
    parser.add_argument('--impact-speed-kms', type=float, default=10.)
    parser.add_argument('--impact-seed', type=int, default=42)
    parser.add_argument('--replay', action='store_true', help='serve the computed history in Unity')
    parser.add_argument('--rate', type=float, default=5., help='playback state frames per real second')
    parser.add_argument('--speed', type=float, default=86400., help='playback simulated seconds per real second')
    parser.add_argument('--port', type=int, default=8765)
    parser.add_argument('--play', action='store_true', help='start playback immediately (default paused)')
    parser.add_argument('--pause-at-events', action='store_true', help='pause forward playback at each recorded collision')
    return parser


def check_args(args):
    """Validated (CubeConfig, DragConfig, duration [s]); ValueError for invalid options."""
    from .drag import DragConfig

    cfg = CubeConfig(args.cube_km, args.step_s, args.seed, not args.include_siblings,
                     args.sampling, args.grid, args.probability, args.sibling_cooldown_s,
                     args.min_fragment_size_m, args.max_fragments, args.active_pair_avoidance,
                     args.encounter_radius_km, args.controlled_geometry_margin_km, args.single_avoidance)
    drag_cfg = DragConfig(stationkeeping=not args.no_stationkeeping, density_scale=args.density_scale,
                          f107=args.f107, solar_cycle=args.solar_cycle)
    if not np.isfinite(args.failure_rate) or not 0 <= args.failure_rate <= 1:
        raise ValueError('--failure-rate must be within 0-1 (annual probability)')
    if args.initial_impact and args.scenario not in {'catalogue', 'catalogue_full', 'catalogue_full_remnants', 'catalogue_full_conservative', 'catalogue_full_uncapped'}:
        raise ValueError('--initial-impact requires catalogue or catalogue_full')
    if args.impact_seed < 0 or not np.isfinite(args.rate) or args.rate <= 0 or not np.isfinite(args.speed) or not 0 <= args.port <= 65535:
        raise ValueError('invalid impact seed or replay parameters')
    duration = args.years * YEAR
    if not np.isfinite(duration) or duration <= 0:
        raise ValueError('--years must be finite and positive')
    if min(args.max_objects, args.max_catalogue) < 0 or not np.isfinite(args.progress_every_days) or args.progress_every_days < 0 or not np.isfinite(args.record_every_days) or args.record_every_days <= 0:
        raise ValueError('invalid limit or reporting interval')
    return cfg, drag_cfg, duration


def build_simulation(args):
    """Simulation ready to run: scenario, optional initial impact, failure times, drag.

    Returns (sim, cfg, duration, start); ValueError for invalid options.
    """
    from dataclasses import replace
    from . import Simulation, load_scenario

    cfg, drag_cfg, duration = check_args(args)
    sim = Simulation.from_catalogue() if args.scenario == 'catalogue' else load_scenario(args.scenario)
    if args.initial_impact:
        from .cascade_preview import initial_impact
        initial_impact(sim, altitude_km=args.impact_altitude_km, mass_a_kg=args.impact_mass_a_kg,
                       mass_b_kg=args.impact_mass_b_kg, radius_a_m=args.impact_radius_a_m,
                       radius_b_m=args.impact_radius_b_m, speed_kms=args.impact_speed_kms,
                       seed=args.impact_seed, l_min_m=cfg.min_fragment_size_m, max_fragments=cfg.max_fragments)
    start = max(0., sim.events[-1].t if sim.events else 0.)
    # Failure times first: station keeping of each satellite ends at its failure.
    schedule_failures(sim, args.failure_rate, seed=args.seed, start_s=start)
    # A scenario with a refitted A/M is only valid with the atmosphere it was refitted to.
    sim.enable_drag(replace(drag_cfg, reentry_altitude_km=sim.config.reentry_altitude_km,
                            **getattr(sim, 'drag_options', {})), t=start)
    return sim, cfg, duration, start


def run_simulation(args, sim, cfg, duration, start, *, progress=None):
    """Run a prepared simulation; the report also records the options it came from."""
    report = run_batch(sim, cfg, duration, start_s=start, max_objects=args.max_objects,
                       max_catalogue=args.max_catalogue, progress_every_days=args.progress_every_days,
                       record_every_days=args.record_every_days, progress=progress)
    report['scenario'] = sim.name if args.initial_impact else args.scenario
    report['initial_impact'] = (dict(altitude_km=args.impact_altitude_km, mass_a_kg=args.impact_mass_a_kg,
                                    mass_b_kg=args.impact_mass_b_kg, radius_a_m=args.impact_radius_a_m,
                                    radius_b_m=args.impact_radius_b_m, speed_kms=args.impact_speed_kms,
                                    seed=args.impact_seed) if args.initial_impact else None)
    report['effective_min_fragment_size_m'] = cfg.min_fragment_size_m if cfg.min_fragment_size_m is not None else sim.config.l_min_m
    report['effective_max_fragments'] = cfg.max_fragments if cfg.max_fragments is not None else sim.config.max_fragments
    return report


def run_from_args(args, *, progress=None):
    """Build and run one simulation from parsed options; returns (sim, report)."""
    sim, cfg, duration, start = build_simulation(args)
    return sim, run_simulation(args, sim, cfg, duration, start, progress=progress)


def main(argv=None):
    import json
    import sys

    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        sim, cfg, duration, start = build_simulation(args)
    except ValueError as exc:
        parser.error(str(exc))
    def progress(s):
        print(f"day {s['days']:.1f}: alive={s['alive']} collisions={s['collisions']} reentries={s['drag_reentries']} rows={s['catalogue_rows']}", file=sys.stderr, flush=True)
    report = run_simulation(args, sim, cfg, duration, start, progress=progress)
    if args.output is not None:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    # Keep terminal output compact even for long experiments.
    print(json.dumps({k:v for k,v in report.items() if k not in ('history','events','initial_event_details')}, indent=2, allow_nan=False))
    if not report['completed']:
        print(f"Run stopped at a tick boundary: {report['status']}. Results are partial.", file=sys.stderr)
    if args.replay:
        import asyncio
        import logging
        from .cascade_preview import CascadePreviewServer
        logging.basicConfig(level=logging.INFO, format='%(asctime)s %(message)s', datefmt='%H:%M:%S')
        server = CascadePreviewServer(sim, report, port=args.port, rate_hz=args.rate, pause_at_events=args.pause_at_events)
        sim.clock.set_speed(args.speed)
        if args.play:
            sim.clock.play()
        print('Replay ready; connect Unity. Stop with Ctrl+C.', file=sys.stderr, flush=True)
        try:
            asyncio.run(server.serve_forever())
        except KeyboardInterrupt:
            pass
    return 0 if report['completed'] else 2


if __name__ == '__main__':
    raise SystemExit(main())
