"""F9.9.3.2: feasibility audit, not a production breakup model."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src' / 'collision_physics'))
import fragmentation as fr

# Inputs match the preceding audit, plus the illustrative cases in Krisko (2011)
# Fig. 3 and a synthetic non-catastrophic hypervelocity control.
CASES = (
    ('iridium_cosmos', 900., 560., 1.5, 1.2, 11.7),
    ('fengyun_asat', 880., 600., 1.5, .5, 8.07),
    ('krisko_cat_example', 855., 45., 1.5, .5, 9.),
    ('krisko_noncat_example', 855., 45., 1.5, .5, .5),
    ('synthetic_noncat_hypervelocity', 1000., .1, 1.5, .05, 10.),
)
# The radii for the last three cases are assumed, not NASA measurements.
# Neither this grid nor the large-fragment counts are NASA collision constants.
RESERVES = (0., .1, .2)
LARGE_COUNTS = (2, 4, 8)
LC_MIN = .1
LC_SPLIT = 1.


def stats(values):
    a = np.asarray(list(values), dtype=float)
    a = a[np.isfinite(a)]
    if not len(a):
        return {'n': 0, 'mean': None, 'median': None, 'p05': None, 'p95': None}
    return {'n': int(len(a)), 'mean': float(a.mean()), 'median': float(np.median(a)),
            'p05': float(np.quantile(a, .05)), 'p95': float(np.quantile(a, .95))}


def bin_count(mass_involved, lower, upper):
    """Use a difference of cumulative counts, not N(> lower) in a finite bin."""
    if upper <= lower:
        return 0
    return max(0, round(fr.expected_fragment_count(mass_involved, lower)
                        - fr.expected_fragment_count(mass_involved, upper)))


def bodies(case):
    _, ma, mb, ra, rb, v = case
    return (fr.Body(ma, ra, (v * mb / (ma + mb), 0., 0.)),
            fr.Body(mb, rb, (-v * ma / (ma + mb), 0., 0.)))


def one_seed(case, seed):
    a, b = bodies(case)
    result = fr.simulate_collision(a, b, l_min_m=LC_MIN, seed=seed)
    total = a.mass_kg + b.mass_kg
    masses = result.mass_kg
    lc = result.lc_m
    retained = float(masses.sum())
    dv = result.velocity_kms - result.v_cm_kms
    max_dv = float(np.max(np.linalg.norm(dv, axis=1))) if len(masses) else 0.
    cap = result.dv_cap_kms
    row = {
        'catastrophic': bool(result.catastrophic),
        'emr_jg': float(result.emr_jg),
        'current': {
            'tracked_count': int(len(masses)),
            'tracked_mass_kg': retained,
            'large_count_ge_1m': int(np.count_nonzero(lc >= LC_SPLIT)),
            'large_mass_kg': float(masses[lc >= LC_SPLIT].sum()),
            'aggregate_residual_kg': float(result.remnant_mass_kg),
            'mass_budget_kg': float(result.mass_budget_kg),
            'mass_closure_error_kg': abs(retained + result.remnant_mass_kg - total),
            'momentum_error_kg_kms': float(np.linalg.norm(
                np.sum(masses[:, None] * dv, axis=0)
                + result.remnant_mass_kg * (result.remnant_velocity_kms - result.v_cm_kms))),
            'energy_fraction': float(result.dv_kinetic_fraction),
            'cap_violation': bool(cap is not None and max_dv > cap + max(1e-12, cap * 1e-12)),
        },
    }
    if not result.catastrophic:
        # Current residual conflates the cratered target and untracked ejecta.
        # This is bookkeeping under the current ejecta budget, not a physical split.
        row['noncat_bookkeeping'] = {
            'nominal_mass_outside_ejecta_budget_kg': total - result.mass_budget_kg,
            'unused_ejecta_budget_kg': result.mass_budget_kg - retained,
        }
        return row

    upper = min(LC_SPLIT, 2 * max(a.radius_m, b.radius_m))
    count = bin_count(result.mass_involved_kg, LC_MIN, upper)
    rng = np.random.default_rng(seed)
    small_lc = fr.sample_lengths(count, LC_MIN, upper, rng) if count else np.empty(0)
    small_chi = fr.sample_log_area_to_mass(small_lc, rng)
    small_mass = float(np.sum(fr.average_cross_section_area_m2(small_lc) / 10**small_chi))
    row['truncated'] = {'count_0_1_to_1m': count, 'mass_0_1_to_1m_kg': small_mass,
                        'residual_before_reserve_kg': total - small_mass}
    row['sensitivity'] = []
    # Sample A/M at the 1 m bin representative using an independent RNG stream.
    # Reuse the same 8 draws for all reserve values and nested count alternatives.
    large_rng = np.random.default_rng(np.random.SeedSequence([seed, 9932]))
    large_lc = np.full(max(LARGE_COUNTS), LC_SPLIT)
    large_chi = fr.sample_log_area_to_mass(large_lc, large_rng)
    large_mass = fr.average_cross_section_area_m2(large_lc) / 10**large_chi
    for reserve in RESERVES:
        residual = total * (1 - reserve) - small_mass
        for k in LARGE_COUNTS:
            trial_mass = float(large_mass[:k].sum())
            # Hypothetical common factor on A/M at fixed size to close the residual.
            # No rescaling, clipping, or actual closure is performed by this audit.
            row['sensitivity'].append({
                'reserve_fraction': reserve, 'trial_large_count': k,
                'remaining_mass_kg': residual,
                'positive_mass_for_large': bool(residual > 0),
                'sampled_large_mass_kg': trial_mass,
                'trial_fits_budget': bool(residual > 0 and trial_mass <= residual),
                'required_am_multiplier': trial_mass / residual if residual > 0 else None,
            })
    return row


def audit(case, seeds, seed_start=0):
    rows = [one_seed(case, seed) for seed in range(seed_start, seed_start + seeds)]
    current = {key: stats(r['current'][key] for r in rows)
               for key in rows[0]['current'] if key != 'cap_violation'}
    current['cap_violation_count'] = sum(r['current']['cap_violation'] for r in rows)
    name, ma, mb, ra, rb, v = case
    out = {'case': name, 'inputs': {'mass_a_kg': ma, 'mass_b_kg': mb,
           'radius_a_m': ra, 'radius_b_m': rb, 'impact_speed_kms': v},
           'catastrophic': rows[0]['catastrophic'], 'emr_jg': rows[0]['emr_jg'],
           'current': current}
    if not out['catastrophic']:
        out['noncat_bookkeeping'] = {key: stats(r['noncat_bookkeeping'][key] for r in rows)
                                     for key in rows[0]['noncat_bookkeeping']}
        return out
    out['truncated'] = {key: stats(r['truncated'][key] for r in rows)
                        for key in rows[0]['truncated']}
    out['sensitivity'] = []
    for i, template in enumerate(rows[0]['sensitivity']):
        values = [r['sensitivity'][i] for r in rows]
        out['sensitivity'].append({
            'reserve_fraction': template['reserve_fraction'],
            'trial_large_count': template['trial_large_count'],
            'fraction_positive_mass_for_large': float(np.mean([r['positive_mass_for_large'] for r in values])),
            'fraction_trial_fits_budget': float(np.mean([r['trial_fits_budget'] for r in values])),
            'remaining_mass_kg': stats(r['remaining_mass_kg'] for r in values),
            'sampled_large_mass_kg': stats(r['sampled_large_mass_kg'] for r in values),
            'required_am_multiplier_given_positive_residual': stats(
                r['required_am_multiplier'] for r in values if r['required_am_multiplier'] is not None),
        })
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--seeds', type=int, default=500)
    parser.add_argument('--seed-start', type=int, default=0)
    parser.add_argument('--output', type=Path, default=ROOT / 'results/f9_9_3_2_mass_closure_comparison.json')
    args = parser.parse_args()
    if args.seeds < 1 or args.seed_start < 0:
        parser.error('seeds must be positive and seed-start non-negative')
    report = {
        'scope': 'Diagnostic feasibility only; no production changes, no actual mass closure or orbital replay.',
        'source_sha256': hashlib.sha256(Path(fr.__file__).read_bytes()).hexdigest(),
        'numpy_version': np.__version__, 'seeds': args.seeds, 'seed_start': args.seed_start,
        'l_min_m': LC_MIN, 'large_bin_representative_m': LC_SPLIT,
        'assumptions': ['Current A/M sampler reused even though small-size and parent-type models are incomplete.',
            'Radii for Krisko and synthetic cases are illustrative.',
            'Reserve fractions and trial counts are sensitivity parameters, not calibrated NASA collision rules.',
            'The untracked mass below 10 cm is not estimated; reserve fractions are hypothetical.',
            'Required A/M multiplier is reported, not applied; no physically validated alternative cloud is produced.',
            'Current and truncated cases use equal seed numbers, not identical per-fragment draws.'],
        'reference': 'https://www.orbitaldebris.jsc.nasa.gov/newsletter/pdfs/odqnv15i4.pdf#page=5',
        'cases': [],
    }
    for case in CASES:
        out = audit(case, args.seeds, args.seed_start)
        report['cases'].append(out)
        print(f"\n{out['case']}: catastrophic={out['catastrophic']}, EMR={out['emr_jg']:.3f} J/g")
        print(f"  current mean tracked mass: {out['current']['tracked_mass_kg']['mean']:.3f} kg")
        if out['catastrophic']:
            print(f"  mean mass 0.1-1m: {out['truncated']['mass_0_1_to_1m_kg']['mean']:.3f} kg")
            for s in out['sensitivity']:
                print(f"  reserve={s['reserve_fraction']:.0%}, K={s['trial_large_count']}: "
                      f"positive residual={s['fraction_positive_mass_for_large']:.1%}, "
                      f"trial fits={s['fraction_trial_fits_budget']:.1%}")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    print(f'\nReport: {args.output}')


if __name__ == '__main__':
    main()
