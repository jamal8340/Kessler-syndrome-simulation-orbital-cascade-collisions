"""Passive instrumentation of collision sampling, with no draws or propagation."""
from collections import Counter

import numpy as np
from . import orbits
from .failures import YEAR
from .state import CONSTELLATION_PREFIXES
from collision_physics import fragmentation as fr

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


# ---------------------------------------------------------------------------------------
# V4 (package P2): passive observation of pairs, sources, missions and budgets.
# Nothing here draws random numbers or changes the simulation.
# ---------------------------------------------------------------------------------------
PAIR_SETS = ('all', 'catastrophic_leo')
PAIR_CLASSES = ('0', '1', '2_same', '2_different', '2_unknown')
PAIR_COLUMNS = ('pairs', 'sum_x', 'sum_lambda', 'sum_p', 'max_lambda', 'lambda_ge_0_1', 'lambda_ge_1',
                'hits', 'rejected_conflicts', 'accepted')
Q_SAME = (0.99, 0.999, 1.0)
OBJECT_TYPES = ('rocket_body', 'payload_controlled', 'payload_passive', 'catalogue_debris', 'new_sbm',
                'proxy', 'survivor', 'unknown')
TAG_VERSION = dict(rule='state.constellation_of name prefix', prefixes=list(CONSTELLATION_PREFIXES))


def object_types(tb, rows, t):
    """Reporting class of each row at time t, from stored labels only, never from names."""
    rows = np.asarray(rows, dtype=np.int64)
    out = np.full(len(rows), 'unknown', dtype=object)
    kind, cls = tb.source_kind[rows], tb.source_class[rows]
    payload = np.isin(cls.astype(str), ('active_payload', 'inactive_payload', 'unknown_status_payload'))
    controlled = tb.controlled(t, rows)
    out[cls == 'rocket_body'] = 'rocket_body'
    out[cls == 'debris'] = 'catalogue_debris'
    out[payload & controlled] = 'payload_controlled'
    out[payload & ~controlled] = 'payload_passive'
    for source, label in (('sbm_fragment', 'new_sbm'), ('proxy', 'proxy'), ('survivor', 'survivor')):
        out[kind == source] = label
    return out


def is_catastrophic(mass_a, mass_b, v_rel_kms):
    """Vector form of fragmentation.collision_energetics (the rule of apply_breakup)."""
    small, large = np.minimum(mass_a, mass_b), np.maximum(mass_a, mass_b)
    return 0.5 * small * (v_rel_kms * 1000.0) ** 2 / (large * 1000.0) >= fr.CATASTROPHIC_EMR_JG


class PairExposure:
    """Annual sums per pair class, both-participant shell counts and per-step control sums.

    Passed to run_batch as `pair_observer`; the year index of the V4 clock is required.
    """

    def __init__(self):
        self.years = {}
        self.steps = []
        self.collisions = []

    def _year(self, year):
        if year not in self.years:
            self.years[year] = dict(
                stats=np.zeros((len(PAIR_SETS), len(PAIR_CLASSES), len(PAIR_COLUMNS))),
                delta_p=np.zeros((len(PAIR_SETS), len(Q_SAME))),
                delta_lambda=np.zeros((len(PAIR_SETS), len(Q_SAME))),
                participants=np.zeros(len(EDGES)), targets=np.zeros(len(EDGES)),
                sibling_excluded=0, geometry_excluded=0)
        return self.years[year]

    def begin(self, sim, rows, t, dt, year, r, v, cfg):
        if year is None:
            raise ValueError('pair observation needs the V4 clock')
        tb = sim.table
        self._now = dict(rows=rows, t=float(t), dt=float(dt), year=int(year) + 1, v=v, cfg=cfg,
                         h=np.sqrt(np.einsum('ij,ij->i', r, r)) - orbits.R_MEAN,
                         active=tb.controlled(t, rows), tag=tb.constellation[rows].astype(str),
                         mass=tb.mass_kg[rows], ids=tb.ids[rows], hit_i=[], hit_j=[])
        self._year(self._now['year'])

    def _classify(self, i, j):
        now = self._now
        i, j = np.asarray(i), np.asarray(j)
        controlled = now['active'][i].astype(np.int64) + now['active'][j]
        a, b = now['tag'][i], now['tag'][j]
        tagged = (a != '') & (b != '')
        cls = np.where(controlled < 2, controlled, np.where(tagged, np.where(a == b, 2, 3), 4))
        v_rel = np.linalg.norm(now['v'][j] - now['v'][i], axis=-1)
        cat = is_catastrophic(now['mass'][i], now['mass'][j], v_rel)
        target = np.where(now['mass'][i] >= now['mass'][j], i, j)    # tie: the first of the pair
        height = now['h'][target]
        return cls, cat & (height >= 0.) & (height <= 2000.), target

    def pairs(self, i, j, x, lam, p, hit):
        if not len(lam):
            return
        now = self._now
        data = self._year(now['year'])
        cls, leo, _ = self._classify(i, j)
        for s, member in enumerate((np.ones(len(lam), bool), leo)):
            stats = data['stats'][s]
            n = len(PAIR_CLASSES)
            for column, weight in enumerate((None, x, lam, p, None, lam >= .1, lam >= 1., hit)):
                if column == 4:
                    np.maximum.at(stats[:, 4], cls[member], lam[member])
                    continue
                stats[:, column] += np.bincount(
                    cls[member], None if weight is None else np.asarray(weight, float)[member], minlength=n)
            same = member & (cls == 2)
            if same.any():
                for k, q in enumerate(Q_SAME):
                    alt = x[same] * (1. - q)
                    alt_p = (np.minimum(1., alt) if now['cfg'].probability == 'linear' else -np.expm1(-alt))
                    data['delta_p'][s, k] += np.sum(alt_p - p[same])
                    data['delta_lambda'][s, k] += np.sum(alt - lam[same])
        if np.any(hit):
            i, j = np.broadcast_arrays(i, j)
            now['hit_i'].extend(i[hit].tolist())
            now['hit_j'].extend(j[hit].tolist())

    def end(self, sim, sample):
        now, tb = self._now, sim.table
        data = self._year(now['year'])
        data['sibling_excluded'] += sample.sibling_excluded_count
        data['geometry_excluded'] += sample.geometry_excluded_count
        index = {int(oid): k for k, oid in enumerate(now['ids'])}
        accepted = [(index[int(a)], index[int(b)]) for a, b in sample.pairs]
        participants = np.zeros(len(EDGES))
        if now['hit_i']:
            cls, leo, _ = self._classify(now['hit_i'], now['hit_j'])
            for s, member in enumerate((np.ones(len(cls), bool), leo)):
                data['stats'][s][:, 8] += np.bincount(cls[member], minlength=len(PAIR_CLASSES))
        for n, (a, b) in enumerate(accepted):
            cls, leo, target = self._classify(a, b)
            for s, member in enumerate((True, bool(leo))):
                if member:
                    data['stats'][s][int(cls), 9] += 1
                    data['stats'][s][int(cls), 8] -= 1
            heights = [float(now['h'][a]), float(now['h'][b])]
            np.add.at(participants, band(np.array(heights)), 1)
            data['targets'][band(now['h'][int(target)])] += 1
            self.collisions.append(dict(
                event_id=len(sim.events) + n, step=len(self.steps) + 1, year=now['year'],
                pair_class=PAIR_CLASSES[int(cls)], catastrophic_leo=bool(leo),
                object_types=object_types(tb, now['rows'][[a, b]], now['t']).tolist(),
                source_kinds=tb.source_kind[now['rows'][[a, b]]].tolist(),
                participant_altitude_km=heights, target_altitude_km=float(now['h'][int(target)])))
        data['participants'] += participants
        # Independent control sums of this sample.
        rows = now['rows']
        large = 2. * tb.radius_m[rows] >= 0.1
        height_a = tb.elements_at(now['t'], rows[large]).a - orbits.R_MEAN
        self.steps.append(dict(
            step=len(self.steps) + 1, year=now['year'], t=now['t'], dt=now['dt'], alive=len(rows),
            alive_10cm=int(large.sum()),
            shell_objects=np.bincount(band(now['h']), minlength=len(EDGES)).tolist(),
            axis_hist_10cm=np.bincount(np.searchsorted(EDGES[1:], height_a, side='right'),
                                       minlength=len(EDGES)).tolist(),
            participants=participants.astype(int).tolist()))
        self._now = None

    def report(self):
        years = []
        for year in sorted(self.years):
            data = self.years[year]
            years.append(dict(year=year, **{k: (v.tolist() if isinstance(v, np.ndarray) else int(v))
                                            for k, v in data.items()}))
        covered = any(d['stats'][0, 2, 0] > 0 for d in self.years.values())
        return dict(sets=list(PAIR_SETS), classes=list(PAIR_CLASSES), columns=list(PAIR_COLUMNS),
                    q_same=list(Q_SAME), tag_version=TAG_VERSION,
                    coordination_coverage='covered' if covered else 'no_coverage', years=years)


def coordination_flag(delta_p_per_seed, a_minus_b_per_seed=(), limit=3.0):
    """Specification 5.1: |mean| above 3 events per century means a material assumption.

    delta_p_per_seed: (seeds, q) sums of delta P for catastrophic LEO pairs over a century.
    """
    delta = np.atleast_2d(np.asarray(delta_p_per_seed, float))
    paired = np.asarray(a_minus_b_per_seed, float)
    # NaN compares False with the limit and would read as "not material".
    if not delta.size or not np.isfinite(delta).all() or not np.isfinite(paired).all() or not np.isfinite(limit):
        raise ValueError('coordination check needs finite, non-empty values')
    means = delta.mean(axis=0)
    difference = float(paired.mean()) if paired.size else None
    material = bool(np.any(np.abs(means) > limit) or (difference is not None and abs(difference) > limit))
    return dict(mean_delta_p=means.tolist(), mean_a_minus_b=difference, material=material)


def mission_outcomes(sim, times):
    """Why each mission ended, after the events that really happened (specification 5.2).

    times: snapshot times [s]. A mission due by y gets one category, the first obstacle:
    lost (destroyed before failure and before its planned end), failed, or the EOL
    decision (pmd or passive). `eligible` missions are those reaching EOL.
    """
    plan, tb = sim.mission_plan, sim.table
    rows = np.fromiter((tb.row(i) for i in plan['id']), dtype=np.int64, count=len(plan['id']))
    start, end, failure = plan['start'], plan['planned_end'], plan['failure']
    destroyed = tb.t_destroyed[rows]
    failed = (failure < end) & (failure <= destroyed)
    lost = ~failed & (destroyed < end)
    eligible = ~failed & ~lost
    pmd = eligible & (plan['u_disposal'] < plan['disposal'])
    passive = eligible & ~pmd
    reentered = np.isin(plan['id'], np.fromiter(sim.reentries, dtype=np.int64, count=len(sim.reentries)))
    passive_from = np.where(failed, failure, np.where(passive, end, np.inf))
    years = []
    for t in times:
        due = end <= t
        count = lambda mask: int(np.count_nonzero(mask))
        n_eligible, n_due, n_pmd = count(due & eligible), count(due), count(due & pmd)
        drifting = passive_from <= np.minimum(t, destroyed)
        gone = drifting & (destroyed <= t)
        years.append(dict(
            t=float(t), started=count(start <= t), due=n_due, failed_before_eol=count(due & failed),
            lost_before_eol=count(due & lost), eligible=n_eligible, pmd=n_pmd, passive_at_eol=count(due & passive),
            pmd_per_eligible=n_pmd / n_eligible if n_eligible else None,
            pmd_per_due=n_pmd / n_due if n_due else None,
            failures_so_far=count(failed & (failure <= t)),
            passive_object_years=float(np.sum(np.minimum(t, destroyed[drifting]) - passive_from[drifting]) / YEAR),
            passive_reentered=count(gone & reentered), passive_destroyed_in_collision=count(gone & ~reentered)))
    incumbents = plan['cohort'] == -1
    cohorts = plan['cohort'][~incumbents]
    return dict(missions=len(rows), incumbents=int(incumbents.sum()),
                launch_cohort_sizes=np.bincount(cohorts).tolist() if len(cohorts) else [],
                # Identical incumbent draws in B, L and D; the threshold d is kept apart.
                incumbent_plan={k: plan[k][incumbents] for k in ('id', 'start', 'planned_end', 'failure', 'u_disposal')},
                disposal_threshold=float(plan['disposal']), years=years)


SOURCE_YEARS = 20          # follow-up window of the offspring count
RMST_YEARS = 20            # restriction of the forced-cloud lifetime


def event_budget(ev):
    """Masses and counts of one breakup, to be reconciled by tools/audit_study.audit_v4."""
    diag = ev.delta_v_diagnostics
    remnant = diag['residual_remnants']
    proxies = np.isin(ev.fragment_ids, np.asarray(remnant['retained_ids'], dtype=np.int64))
    return dict(
        event_id=ev.event_id, t=ev.t, catastrophic=ev.catastrophic, mass_a_kg=ev.mass_a_kg,
        mass_b_kg=ev.mass_b_kg, tracked_mass_kg=ev.tracked_mass_kg, lost_mass_kg=ev.lost_mass_kg,
        untracked_mass_kg=ev.untracked_mass_kg, survivor_mass_kg=ev.survivor_mass_kg,
        reentered_mass_kg=ev.reentered_mass_kg, escaped_mass_kg=ev.escaped_mass_kg,
        n_fragments=ev.n_fragments, survivor=int(ev.survivor_id is not None), n_expected=ev.n_expected,
        sampled_fragments=diag['sampled_fragments'], sampled_before_orbit_filter=diag['assigned_fragments'],
        sbm_retained=int(np.sum(~proxies)), proxy_retained=int(np.sum(proxies)),
        proxy_retained_mass_kg=remnant['retained_mass_kg'], proxy_lost_mass_kg=remnant['lost_mass_kg'],
        proxy_statuses=[x['status'] for x in remnant['parents']],
        l_min_m=ev.l_min_m, cm_momentum_error_kg_kms=ev.cm_momentum_error_kg_kms,
        cm_energy_before_j=ev.cm_energy_before_j, cm_energy_after_j=ev.cm_energy_after_j,
        velocity_cap_violation=bool(diag['hypervelocity_cap_violation']))


def mass_ledger(sim, history):
    """Cumulative masses that entered or left the live population at every snapshot."""
    tb, plan = sim.table, sim.mission_plan
    launched = np.flatnonzero(tb.source_kind == 'launch')
    rows = np.fromiter((tb.row(i) for i in plan['id']), dtype=np.int64, count=len(plan['id']))
    scheduled = (plan['failure'] >= plan['planned_end']) & (plan['u_disposal'] < plan['disposal'])
    disposed, ends = rows[scheduled], plan['planned_end'][scheduled]
    reentry_mass = np.r_[0., np.cumsum([tb.mass_kg[tb.row(oid)] for oid in sim.reentries])]
    log = getattr(sim, 'adr_log', [])
    out = []
    for h in history:
        t = h['t']
        removals = [x for e in log if e['t'] <= t for x in e['targets']]
        done = (ends <= t) & (tb.t_destroyed[disposed] == ends)
        out.append(dict(
            t=float(t), launched_mass_kg=float(tb.mass_kg[launched][tb.t_created[launched] <= t].sum()),
            disposed_mass_kg=float(tb.mass_kg[disposed][done].sum()),
            adr_removed=len(removals), adr_mass_kg=float(sum(x['mass_kg'] for x in removals)),
            reentry_mass_kg=float(reentry_mass[h['drag_reentries']]
                                  - reentry_mass[history[0]['drag_reentries']])))
    return out


def forced_cloud(sim, initial_events, start_s, end_s):
    """Lifetime of the products of the forced collision, proxies included (measure 2)."""
    tb = sim.table
    ids = [int(i) for ev in sim.events[:initial_events] for i in ev.fragment_ids]
    rows = np.array([tb.row(i) for i in ids], dtype=np.int64)
    death = tb.t_destroyed[rows]
    horizon = (end_s - start_s) / YEAR
    observed = (np.minimum(death, end_s) - start_s) / YEAR
    restricted = (float(np.minimum(RMST_YEARS, (death - start_s) / YEAR).sum())
                  if horizon >= RMST_YEARS - 1e-9 else None)
    gone = death <= end_s
    reentered = np.array([i in sim.reentries for i in ids], dtype=bool)
    return dict(retained=len(ids), life20_sum_years=restricted if ids else (0.0 if initial_events else None),
                life20_mean_years=restricted / len(ids) if ids and restricted is not None else None,
                observed_sum_years=float(observed.sum()), horizon_years=horizon,
                lost_reentry=int(np.sum(gone & reentered)), lost_collision=int(np.sum(gone & ~reentered)))


def source_products(sim, collisions):
    """Retained SBM products (no proxies) of catastrophic LEO collisions by parent class."""
    counts = {name: 0 for name in OBJECT_TYPES}
    events = 0
    by_event = {}
    for record in collisions:
        ev = sim.events[record['event_id']]
        proxies = set(ev.delta_v_diagnostics['residual_remnants']['retained_ids'])
        sbm = ev.fragment_origin_ids[~np.isin(ev.fragment_ids, list(proxies))]
        per_parent = [int(np.sum(sbm == oid)) for oid in (ev.id_a, ev.id_b)]
        by_event[ev.event_id] = {}
        for name, n in zip(record['object_types'], per_parent):
            by_event[ev.event_id][name] = by_event[ev.event_id].get(name, 0) + n
        if record['catastrophic_leo']:
            events += 1
            for name, n in by_event[ev.event_id].items():
                counts[name] += n
    total = sum(counts.values())
    share = ({k: (counts['rocket_body'] + extra) / total for k, extra in
              (('value', 0), ('lower', 0), ('upper', counts['unknown']))} if total else None)
    # A dominant class may be named only if no assignment of the unknown ones changes it.
    known = sorted(((n, name) for name, n in counts.items() if name != 'unknown'), reverse=True)
    dominant = known[0][1] if known[0][0] > known[1][0] + counts['unknown'] else None
    return dict(catastrophic_leo_events=events, products_by_parent_class=counts, products=total,
                rocket_body_share=share, dominant_class=dominant), by_event


def offspring_by_class(report, parent_classes, horizon):
    """Children within 20 years, weighted 1/number of parent events, by parent class pair."""
    from .study_report import offspring
    events = [dict(e, year=(e['t'] - report['start_s']) / YEAR)
              for e in report['initial_event_details'] + report['events']]
    cohort = {e['event_id']: e['year'] for e in events if e['year'] <= horizon - SOURCE_YEARS}
    groups = {}
    for event_id in cohort:
        key = '+'.join(sorted(parent_classes[event_id]))
        groups.setdefault(key, dict(parents=0, weighted_children=0.0))['parents'] += 1
    for e in events:
        for parent in e['parent_event_ids']:
            if parent in cohort and e['year'] - cohort[parent] <= SOURCE_YEARS:
                key = '+'.join(sorted(parent_classes[parent]))
                groups[key]['weighted_children'] += 1 / len(e['parent_event_ids'])
    n, mean = offspring(events, horizon, SOURCE_YEARS)
    return dict(cohort_parents=n, children_per_parent=mean, by_parent_classes=groups)


def finalize_v4(sim, report, pairs):
    """All P2 observations of one finished (or stopped) trajectory."""
    from .study_provenance import digest
    start, end = report['start_s'], report['end_s']
    sources, by_event = source_products(sim, pairs.collisions)
    for record in pairs.collisions:
        record['sbm_products_by_parent_class'] = by_event[record['event_id']]
    classes = {r['event_id']: r['object_types'] for r in pairs.collisions}
    for ev in sim.events[:report['initial_events']]:
        rows = [sim.table.row(ev.id_a), sim.table.row(ev.id_b)]
        classes[ev.event_id] = object_types(sim.table, rows, ev.t).tolist()
    missions = mission_outcomes(sim, [h['t'] for h in report['history']])
    plan = missions.pop('incumbent_plan')
    missions['incumbent_plan_sha256'] = digest({k: v.tolist() for k, v in plan.items()})
    missions['plan'] = {k: sim.mission_plan[k].tolist() for k in        # local record only
                        ('id', 'start', 'planned_end', 'failure', 'u_disposal', 'cohort')}
    log = getattr(sim, 'adr_log', [])
    targets = [x for e in log for x in e['targets']]
    total_mass = report['history'][0]['alive_mass_kg']
    years = [(h['t'] - start) / YEAR for h in report['history']]
    return dict(
        pairs=pairs.report(), collisions=pairs.collisions, steps=pairs.steps,
        events=[event_budget(ev) for ev in sim.events], mass_ledger=mass_ledger(sim, report['history']),
        missions=missions, sources=sources,
        offspring=offspring_by_class(report, classes, max(years)),
        forced_cloud=forced_cloud(sim, report['initial_events'], start, end),
        adr=dict(log=log, removed=len(targets), missing_slots=sum(e['missing_slots'] for e in log),
                 assessment=None if not log else 'assessable' if targets else 'withheld_no_targets',
                 removed_mass_kg=float(sum(x['mass_kg'] for x in targets)),
                 removed_mass_share_of_initial=float(sum(x['mass_kg'] for x in targets) / total_mass),
                 target_mass_sources=dict(Counter(x['mass_source'] for x in targets))),
        object_years_note='E_sb is object_years_by_year of the report; J_sb is pairs.years[].participants')
