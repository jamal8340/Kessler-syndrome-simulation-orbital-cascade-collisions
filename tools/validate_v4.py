"""V4 checks, package P1: campaign preflight and the TLE -> GP arc on a fixed cohort.

    python tools/validate_v4.py preflight --out results/v4/main --fast
    python tools/validate_v4.py arc --out results/v4/main
    python tools/validate_v4.py equivalence --out results/v4/main --fast

Both read the private local data. The arc check is retrospective: the solar forecast it
uses was published after the start of the arc, so it is not a prognostic validation.
`numerical`, `historical` and `long` of the specification belong to P3.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import sys

import numpy as np

from kessler_sim import DragConfig, Simulation, fast_drag, full_catalogue, orbits
from kessler_sim.catalogue import datetime_to_jd, mean_elements_at
from kessler_sim.full_catalogue import refit_decay_am
from kessler_sim.scenario import study_physics
from kessler_sim.study import CASES, START, V2, V3, YEAR, simulate
from kessler_sim.study_provenance import digest, model_sources, v4_manifest
from kessler_sim.study_v4 import (EXPECTED_SNAPSHOT_OBJECTS, campaign_manifest, cases_v4,
                                  catalogue_summary, check_out, check_tables, input_files, load_record, run_campaign, prepare_v4, simulate_v4)
from kessler_sim.validation import PARENTS, TLE_DIR

PIPELINE = Path(__file__).resolve().parents[1] / 'src/data_pipeline'
sys.path.insert(0, str(PIPELINE))
from object_parameters import debris_parameters  # noqa: E402
from process_TLE_to_json import fitted_area_to_mass, mean_motion_decay  # noqa: E402

ARC_START = datetime(2026, 11, 12, 12, tzinfo=timezone.utc)
# V2: the fit atmosphere itself. V3_repro: the old order (refit, then the range filter),
# kept only to reproduce the earlier report. V4: filter first, then refit accepted fits.
PROFILES = ('V2', 'V3_repro', 'V4')
DAY = 86400.


def drag_options(profile):
    if profile not in PROFILES:
        raise ValueError(f'unknown profile {profile}')
    return study_physics(V2 if profile == 'V2' else V3)[1]


# ---------------------------------------------------------------- A/M

def apply_am(ids, names, fits, elements, epoch_jd, profile, *, refit=refit_decay_am):
    """(mass, radius, A/M, source) arrays of debris pieces for one profile."""
    fits = np.asarray(fits, float).copy()
    options = drag_options(profile)

    def rescale(values, mask):
        rows = [dict(param_source='decay_fit')] * int(mask.sum())
        return refit(rows, np.asarray(elements)[mask], values[mask], epoch_jd, options)[0]

    if profile == 'V3_repro':
        known = np.isfinite(fits)
        if known.any():
            fits[known] = rescale(fits, known)
    params = [debris_parameters(i, n, a) for i, n, a in zip(ids, names, fits)]
    lc, _, am, mass, source = (np.array(column) for column in zip(*params)) if params \
        else (np.array([]) for _ in range(5))
    am = am.astype(float)
    if profile == 'V4':
        accepted = source == 'decay_fit'
        if accepted.any():
            am[accepted] = rescale(am, accepted)
    return dict(mass_kg=mass.astype(float), radius_m=lc.astype(float) / 2., am=am,
                source=[str(s) for s in source])


def am_classification(ids, names, fits, elements, epoch_jd, *, refit=refit_decay_am):
    """How many fits the corrected order accepts, and how many labels differ from the old one."""
    new, old = (apply_am(ids, names, fits, elements, epoch_jd, p, refit=refit)['source']
                for p in ('V4', 'V3_repro'))
    accepted = sum(s == 'decay_fit' for s in new)
    return dict(objects=len(new), accepted=accepted, rejected=len(new) - accepted,
                changed_vs_old_order=sum(a != b for a, b in zip(new, old)),
                to_fit=sum(a == 'decay_fit' != b for a, b in zip(new, old)),
                from_fit=sum(b == 'decay_fit' != a for a, b in zip(new, old)))


# ---------------------------------------------------------------- fixed cohort

def match_arc_ids(sets, targets, start_jd, end_jd, parent_id):
    """T, O and the exclusions of one cloud, fixed before any prediction.

    sets: (title, line1, line2) of the earlier TLE file; targets: GP rows of the frozen
    catalogue. Being absent from GP is an exclusion, never taken as a confirmed decay.
    """
    from sgp4.api import Satrec
    if end_jd <= start_jd:
        raise ValueError('the catalogue epoch precedes the arc start')
    by_id = {}
    for row in targets:
        if int(row['norad_id']) in by_id:
            raise ValueError(f"duplicated GP identifier {row['norad_id']}")
        by_id[int(row['norad_id'])] = row
    seen, cohort, excluded = set(), {}, {}
    for title, line1, line2 in sets:
        sat = Satrec.twoline2rv(line1, line2)
        if not title.strip().endswith(' DEB') or sat.satnum == parent_id:
            continue
        number = int(sat.satnum)
        if number in seen:
            raise ValueError(f'duplicated identifier {number} in the TLE file')
        seen.add(number)
        if sat.jdsatepoch + sat.jdsatepochF > start_jd:
            raise ValueError('TLE later than the arc start')
        first = mean_elements_at(sat, start_jd)
        if not first:
            excluded[number] = 'no_elements_at_start'
            continue
        target = by_id.get(number)
        if target is None:
            excluded[number] = 'not_in_gp'
            continue
        gp_jd = datetime_to_jd(datetime.fromisoformat(target['gp_epoch_utc']))
        if gp_jd <= start_jd:
            excluded[number] = 'gp_not_after_start'
            continue
        decay = mean_motion_decay(sat, start_jd)
        cohort[number] = dict(name=title.strip(), elements=[float(x) for x in first[0]], decay=decay,
                              target_a_km=float(target['mean_elements'][0]), gp_jd=gp_jd,
                              epoch_gap_days=end_jd - gp_jd)
    return dict(start_jd=start_jd, end_jd=end_jd, t_ids=sorted(seen), excluded=excluded,
                o={i: cohort[i] for i in sorted(cohort)}, o_hash=digest(sorted(cohort)))


def predict_arc(cohort, profile, *, refit=refit_decay_am):
    """Every ID of O: alive, predicted_reentry or invalid, with its A/M source."""
    ids = list(cohort['o'])
    result = dict(o_hash=cohort['o_hash'], objects={})
    if not ids:
        return result
    entries = [cohort['o'][i] for i in ids]
    start, seconds = cohort['start_jd'], (cohort['end_jd'] - cohort['start_jd']) * DAY
    elements = np.array([e['elements'] for e in entries])
    fits = fitted_area_to_mass([dict(_decay=e['decay']) for e in entries], start)
    params = apply_am(ids, [e['name'] for e in entries], fits, elements, start, profile, refit=refit)
    sim = Simulation(epoch_jd=start)
    sim.table.add(ids, [e['name'] for e in entries], 'debris', params['mass_kg'], params['radius_m'],
                  orbits.Elements(*elements.T), 0., am_m2_per_kg=params['am'])
    sim.enable_drag(DragConfig(solar_cycle='nominal', stationkeeping=False, **drag_options(profile)))
    sim.advance_drag(seconds)
    rows = np.array([sim.table.row(i) for i in ids])
    alive = sim.table.alive_mask(seconds)[rows]
    final = sim.table.elements_at(seconds, rows).a
    for k, number in enumerate(ids):
        died = float(sim.table.t_destroyed[rows[k]])
        item = dict(am_source=params['source'][k], delta_a_km=None, reentry_jd=None)
        if alive[k] and np.isfinite(final[k]):
            item.update(status='alive', delta_a_km=float(final[k] - elements[k, 0]))
        elif not alive[k] and np.isfinite(died):
            item.update(status='predicted_reentry', reentry_jd=start + died / DAY)
        else:
            item.update(status='invalid')
        result['objects'][number] = item
    return result


def _errors(predicted, target):
    difference = predicted - target
    if not len(difference):
        return None
    absolute = np.abs(difference)
    return dict(mae_m=float(1000 * absolute.mean()), median_m=float(1000 * np.median(absolute)),
                p90_m=float(1000 * np.percentile(absolute, 90)), bias_m=float(1000 * difference.mean()))


def score_arc(cohort, predictions):
    """Coverage of O per model and errors on the common survivors S of all listed models."""
    ids = list(cohort['o'])
    for name, prediction in predictions.items():
        if prediction['o_hash'] != cohort['o_hash']:
            raise ValueError(f'{name}: predicted for a different cohort')
        if set(prediction['objects']) != set(ids):
            raise ValueError(f'{name}: identifiers of O are not all accounted for')
    result = dict(T=len(cohort['t_ids']), O=len(ids), o_hash=cohort['o_hash'],
                  excluded={r: list(cohort['excluded'].values()).count(r)
                            for r in sorted(set(cohort['excluded'].values()))})
    if not ids:
        return dict(result, status='missing_data')
    start = cohort['o']
    target = np.array([start[i]['target_a_km'] - start[i]['elements'][0] for i in ids])
    seconds = (cohort['end_jd'] - cohort['start_jd']) * DAY
    slope = np.array([start[i]['decay'][2] if start[i]['decay'] else 0. for i in ids])
    a = np.array([start[i]['elements'][0] for i in ids])
    linear = -(2 / 3) * a / np.sqrt(orbits.MU / a ** 3) * slope * seconds
    reference = dict(static=np.zeros(len(ids)), linear=linear)
    result.update(missing_slope=sum(not start[i]['decay'] for i in ids),
                  reference_on_O={k: _errors(v, target) for k, v in reference.items()},
                  models={})
    invalid = False
    for name, prediction in predictions.items():
        items = [prediction['objects'][i] for i in ids]
        lost = [i for i, p in zip(ids, items) if p['status'] == 'predicted_reentry']
        bad = sum(p['status'] == 'invalid' for p in items)
        invalid |= bad > 0
        alive = sum(p['status'] == 'alive' for p in items)
        result['models'][name] = dict(
            alive=alive, coverage=alive / len(ids), predicted_reentry=len(lost), invalid=bad,
            premature_reentry=sum(prediction['objects'][i]['reentry_jd'] < start[i]['gp_jd'] for i in lost),
            accepted_am_fits=sum(p['am_source'] == 'decay_fit' for p in items))
    shared = [k for k, i in enumerate(ids)
              if all(p['objects'][i]['status'] == 'alive' for p in predictions.values())]
    result.update(S=len(shared), s_hash=digest([ids[k] for k in shared]))
    if invalid:
        return dict(result, status='blocked_invalid_prediction')
    if not shared:
        return dict(result, status='no_common_survivors')
    ref = {k: v[shared] for k, v in reference.items()}
    observed = target[shared]
    result['reference_on_S'] = {k: _errors(v, observed) for k, v in ref.items()}
    absolute = {}
    for name, prediction in predictions.items():
        predicted = np.array([prediction['objects'][ids[k]]['delta_a_km'] for k in shared])
        absolute[name] = np.abs(predicted - observed)
        better = int(np.sum(absolute[name] < np.abs(ref['linear'] - observed)))
        result['models'][name]['on_S'] = dict(_errors(predicted, observed), better_than_linear=better,
                                              better_than_linear_share=better / len(shared))
    names = list(predictions)
    result['paired_abs_error_m'] = {
        f'{b}-{a_}': dict(mean=float(1000 * (absolute[b] - absolute[a_]).mean()),
                          median=float(1000 * np.median(absolute[b] - absolute[a_])))
        for k, a_ in enumerate(names) for b in names[k + 1:]}
    return dict(result, status='scored')


def own_survivors(cohort, prediction):
    """The earlier report's mean error on the model's own survivors: reproduction only,
    never to be compared between models."""
    pairs = [(p['delta_a_km'], cohort['o'][i]['target_a_km'] - cohort['o'][i]['elements'][0])
             for i, p in prediction['objects'].items() if p['status'] == 'alive']
    if not pairs:
        return None
    predicted, target = np.array(pairs).T
    return dict(_errors(predicted, target), n=len(pairs))


def local_record(cohort, predictions):
    """Per-object rows with identifiers. Kept on this machine only."""
    objects = {}
    for i, entry in cohort['o'].items():
        models = {name: prediction['objects'][i] for name, prediction in predictions.items()}
        objects[i] = dict(
            gp_jd=entry['gp_jd'], epoch_gap_days=entry['epoch_gap_days'],
            has_slope=bool(entry['decay']), models=models,
            # False: GP does not reach the predicted re-entry, so it cannot contradict it.
            gp_later_than_reentry={name: entry['gp_jd'] > m['reentry_jd']
                                   for name, m in models.items() if m['reentry_jd'] is not None})
    return dict(o_ids=list(cohort['o']), o_hash=cohort['o_hash'], excluded=cohort['excluded'],
                objects=objects)


def arc_manifest(tle_dir=TLE_DIR, parents=PARENTS):
    """Hashes of the sources, inputs and libraries the arc check used."""
    inputs = input_files()
    inputs.update({f'tle:{label}': Path(tle_dir) / file for _, label, file in parents
                   if (Path(tle_dir) / file).is_file()})
    return v4_manifest(inputs=inputs, backend='python',
                       registry=dict(profiles=list(PROFILES), arc_start=ARC_START.isoformat()),
                       run_config=dict(step='arc', solar='MSFC nominal forecast (retrospective)'))


def arc_check_v4(frozen, tle_dir=TLE_DIR, *, start=ARC_START, parents=PARENTS, profiles=PROFILES):
    """(aggregates, local identifiers) for every cloud."""
    start_jd, end_jd = datetime_to_jd(start), frozen['epoch_jd']
    summary = dict(start_utc=start.isoformat(), end_jd=end_jd, days=end_jd - start_jd,
                   profiles=list(profiles), retrospective=True, parents={})
    local = {}
    for parent_id, label, file in parents:
        path = Path(tle_dir) / file
        if not path.is_file():
            summary['parents'][label] = dict(status='missing_data', reason='TLE file absent')
            continue
        lines = path.read_text(encoding='utf-8').splitlines()
        cohort = match_arc_ids(zip(lines[::3], lines[1::3], lines[2::3]), frozen['objects'],
                               start_jd, end_jd, parent_id)
        predictions = {p: predict_arc(cohort, p) for p in profiles}
        result = score_arc(cohort, predictions)
        if cohort['o']:
            ids = list(cohort['o'])
            elements = np.array([cohort['o'][i]['elements'] for i in ids])
            fits = fitted_area_to_mass([dict(_decay=cohort['o'][i]['decay']) for i in ids], start_jd)
            result['am_classification'] = am_classification(
                ids, [cohort['o'][i]['name'] for i in ids], fits, elements, start_jd)
        if 'V3_repro' in result.get('models', {}):
            result['models']['V3_repro']['own_survivors_reproduction'] = own_survivors(
                cohort, predictions['V3_repro'])
        summary['parents'][label] = result
        local[label] = local_record(cohort, predictions)
    return summary, local


# ---------------------------------------------------------------- B against V3

# Execution details; the V4 clock computes its nodes directly instead of accumulating them.
NOT_COMPARED = {'elapsed_s', 'v4', 'ticks_per_year', 'step_s'}


def differences(a, b, path=''):
    """Paths where two reports differ: counts, IDs and labels exactly, numbers to rounding."""
    if isinstance(a, dict) and isinstance(b, dict):
        if set(a) - NOT_COMPARED != set(b) - NOT_COMPARED:
            yield path + ' (keys)'
            return
        for key in set(a) - NOT_COMPARED:
            yield from differences(a[key], b[key], f'{path}.{key}')
    elif isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        if len(a) != len(b):
            yield path + ' (length)'
            return
        for k, (x, y) in enumerate(zip(a, b)):
            yield from differences(x, y, f'{path}[{k}]')
    elif isinstance(a, float) and isinstance(b, float):
        if not math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-5):
            yield path
    elif type(a) is not type(b) or a != b:
        yield path


def equivalence(seeds, years, fast):
    """V3 'closed' against the V4 base arm at k=6, same backend."""
    rows = []
    for seed in seeds:
        for horizon in years:
            v3 = simulate(CASES['closed'], seed, horizon, fast, V3)[1]
            v4 = simulate_v4(cases_v4(6)['B'], seed, horizon, fast)[1]
            found = list(differences(v3, v4))
            rows.append(dict(seed=seed, years=horizon, fast=fast, equal=not found,
                             differences=len(found), first=found[:10],
                             collisions=len(v4['events']), final_alive=v4['final_alive']))
    return rows


# ---------------------------------------------------------------- command line

def write(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix('.tmp')
    temp.write_text(json.dumps(obj, indent=2, allow_nan=False, ensure_ascii=False) + '\n', encoding='utf-8')
    temp.replace(path)


def preflight(out, fast, *, k=6, years=100, expected_objects=EXPECTED_SNAPSHOT_OBJECTS):
    if fast:
        fast_drag._load()
    result = dict(catalogue=catalogue_summary(expected_objects=expected_objects), tables=check_tables(),
                  manifest=campaign_manifest(k, years, fast, '90d', 'validation'))
    write(out / 'preflight.json', result)
    return result


def phases(samples=96, days=30., seed=912):
    """Frozen state of the V4 base: real phases against random mean anomalies (spec 5.1)."""
    from audit_cube_geometry import run
    sim, _, _ = prepare_v4(cases_v4(6)['B'], 1)
    result = run(full_catalogue.DEFAULT_FULL_CATALOGUE, samples, days, seed, phase_control=True,
                 table=sim.table, start_s=START)
    result['scope'] = 'V4 base state at START, frozen orbits; a phase difference is not an operator effect.'
    return result


def budget(out):
    """audit_v4 of every run record under out/runs."""
    from audit_study import audit_v4
    rows = []
    for path in sorted((Path(out) / 'runs').glob('**/*.json.gz')):
        record = load_record(path)
        meta = record['meta']
        rows.append(dict(arm=meta['arm'], seed=meta['seed'], years=meta['years'], phase=meta['phase'],
                         completed=record['report']['completed'], **audit_v4(record['report'])))
    if not rows:
        raise ValueError(f'no run records under {out}')
    return rows


def _twenty_year_row(record, repeat):
    """Aggregates of one long record and of its repetition; no object identifiers."""
    from audit_study import audit_v4
    report, v4 = record['report'], record['report']['v4']
    same = lambda r: digest({k: v for k, v in r.items() if k != 'elapsed_s'})
    log = v4['adr']['log']
    ids = [x['id'] for e in log for x in e['targets']]
    at = {round((h['t'] - report['start_s']) / YEAR): h for h in report['history']}
    row = dict(arm=record['meta']['arm'], seed=record['meta']['seed'], years=report['simulated_years'],
               completed=report['completed'], deterministic=same(report) == same(repeat['report']),
               audit=audit_v4(report), runtime=record['runtime'], collisions=len(report['events']),
               history={str(y): {k: h[k] for k in ('alive', 'leo_10cm', 'alive_mass_kg', 'collisions')}
                        for y, h in at.items() if y in (0, 1, 5, 10, 15, 20)})
    if v4['forced_cloud']['retained']:
        cloud = dict(v4['forced_cloud'])
        # Cross-check against the independent V1-V3 cohort code.
        cloud['cohort_life20_sum_years'] = report['cohorts'][0]['life20_sum']
        row['forced_cloud'] = cloud
    if log:
        removed = float(sum(x['mass_kg'] for e in log for x in e['targets']))
        order = [[(-x['mass_kg'], x['id']) for x in e['targets']] for e in log]
        row['adr'] = dict(
            assessment=v4['adr']['assessment'], programme_years=[e['year'] for e in log],
            per_year=[len(e['targets']) for e in log], removed=len(ids), unique=len(set(ids)),
            missing_slots=v4['adr']['missing_slots'], pool=[e['pool'] for e in log],
            excluded_without_mass=sum(e['excluded_without_mass'] for e in log),
            unknown_class=[e['unknown_class'] for e in log],
            ranked_within_each_year=all(a == sorted(a) for a in order), removed_mass_kg=removed,
            ledger_adr_mass_kg=v4['mass_ledger'][-1]['adr_mass_kg'],
            removed_mass_share_of_initial=v4['adr']['removed_mass_share_of_initial'],
            target_mass_sources=v4['adr']['target_mass_sources'])
    return row


def horizon20(out, fast, *, years=20, seed=1, workers=2, synthetic=False, pool_setup=()):
    """Twenty-year checks of arm R and of the forced clouds (I5, I10), with B as control.

    Every run is done twice, the second time in one process, under out/repeat.
    """
    arms = ['B', 'I5', 'I10', 'R']
    common = dict(synthetic=synthetic, pool_setup=pool_setup)
    first = run_campaign(arms, [seed], years, 6, fast, out, workers=workers, **common)
    second = run_campaign(arms, [seed], years, 6, fast, out / 'repeat', workers=1, **common)
    records = {arm: (load_record(a), load_record(b)) for arm, a, b in zip(arms, first, second)}
    rows = [_twenty_year_row(*pair) for pair in records.values()]
    base, removal = records['B'][0]['report'], records['R'][0]['report']
    year_one = lambda r: digest([s for s in r['v4']['steps'] if s['year'] == 1])
    manifests = [json.loads(p.read_text(encoding='utf-8'))
                 for folder in (out, out / 'repeat') for p in sorted(folder.glob('manifest_*.json'))]
    expected = set(model_sources()) | {'input:catalogue', 'input:scenario', 'input:solar_forecast',
                                       'input:ap_density'} | ({'library:_fast_drag'} if fast else set())
    return dict(years=years, seed=seed, backend='cpp' if fast else 'python', runs=rows,
                r_first_year_equals_base=bool(year_one(base) == year_one(removal)
                                              and base['history'][0] == removal['history'][0]),
                manifests=dict(count=len(manifests),
                               complete=all(expected == set(m['model_and_data']['files']) for m in manifests),
                               one_model=len({m['model_and_data']['id'] for m in manifests}) == 1,
                               model_id=manifests[0]['model_and_data']['id']))


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('step', choices=['preflight', 'arc', 'equivalence', 'budget', 'phases', 'horizon20'])
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--fast', action='store_true')
    a = p.parse_args(argv)
    out = check_out(a.out)
    if a.step == 'preflight':
        r = preflight(out, a.fast)
        print('objects', r['catalogue']['objects'], 'decay fitted', r['catalogue']['decay_fitted'],
              'model id', r['manifest']['model_and_data']['id'][:12])
    elif a.step == 'budget':
        rows = budget(out)
        write(out / 'budget.json', rows)
        for r in rows:
            print(r['arm'], 'seed', r['seed'], 'years', r['years'], r['status'], ', '.join(r['blocked']))
        if any(r['status'] != 'pass' for r in rows):
            raise SystemExit('budget check blocks the comparison')
    elif a.step == 'phases':
        r = phases()
        write(out / 'phases.json', r)
        for x in r['variants']:
            print(x['mode'], x['cube_km'], x['active_pair_avoidance'], round(x['annualized_intensity_mean'], 4))
    elif a.step == 'horizon20':
        r = horizon20(out, a.fast)
        write(out / 'horizon20.json', r)
        print('manifests', r['manifests'], 'R year 1 = B', r['r_first_year_equals_base'])
        for x in r['runs']:
            print(x['arm'], x['years'], x['audit']['status'], 'deterministic', x['deterministic'],
                  round(x['runtime']['wall_s']), 's')
    elif a.step == 'equivalence':
        rows = equivalence((1, 2), (1, 10), a.fast)
        write(out / f"equivalence_{'cpp' if a.fast else 'python'}.json", rows)
        for r in rows:
            print('seed', r['seed'], 'years', r['years'], 'equal' if r['equal'] else r['first'])
        if not all(r['equal'] for r in rows):
            raise SystemExit('V4 base differs from V3: stop before the pilot')
    else:
        frozen = json.loads(full_catalogue.DEFAULT_FULL_CATALOGUE.read_text(encoding='utf-8'))
        summary, local = arc_check_v4(frozen)
        summary['manifest'] = arc_manifest()
        write(out / 'historical_arc.json', summary)
        write(out / 'historical_arc_ids_local.json', local)
        for name, r in summary['parents'].items():
            print(name, r['status'], 'T', r.get('T'), 'O', r.get('O'), 'S', r.get('S'))


if __name__ == '__main__':
    main()
