"""Experimental mass-only closure; not a production or EVOLVE implementation."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src' / 'collision_physics'))
import fragmentation as fr

CASES = (
    ('iridium_SC_SC', (900., 560.), ('SC', 'SC')),
    ('iridium_SC_RB', (900., 560.), ('SC', 'RB')),
    ('iridium_RB_RB', (900., 560.), ('RB', 'RB')),
    ('krisko_SC_SC', (855., 45.), ('SC', 'SC')),
)


def expected_band_mass(total_mass, share, kind, low=.001, high=.1):
    """Integrate E[A*10**(-chi)] against the differential size law."""
    # Split at area-law and mixture breakpoints; integrate in log length.
    edges = sorted({low, high, *[x for x in (.00167, .08, .11) if low < x < high]})
    result = 0.
    # Gauss-Legendre quadrature avoids dependence on NumPy trapezoid API.
    nodes, weights = np.polynomial.legendre.leggauss(64)
    for lo, hi in zip(edges, edges[1:]):
        a, b = np.log(lo), np.log(hi)
        lc = np.exp((a+b)/2 + (b-a)/2*nodes)
        w, mu, sigma = fr.nasa_am_components(lc, kind)
        inverse_am = np.sum(w * np.exp(-np.log(10)*mu + .5*(np.log(10)*sigma)**2), axis=-1)
        density_log = fr.N_SIZE_EXP * fr.N_COEFF * total_mass**fr.N_MASS_EXP * lc**(-fr.N_SIZE_EXP)
        result += (b-a)/2 * np.sum(weights * fr.average_cross_section_area_m2(lc) * inverse_am * density_log)
    return float(share * result)


def close_parent(mass, kind, n_medium, reserve, k, rng, max_trials=32):
    """Condition entire medium cloud on budget, then scale trial large masses.

    Return failure explicitly instead of deleting the heaviest fragments.
    A/M for the large bin is altered, so the scale is an audit metric.
    """
    if not 0 <= reserve < mass:
        return {'status': 'reserve_exceeds_budget', 'attempts': 0}
    for attempt in range(1, max_trials+1):
        lc = fr.sample_lengths(n_medium, .1, 1., rng)
        chi = fr.sample_nasa_log_am(lc, kind, rng)
        medium = fr.average_cross_section_area_m2(lc) / 10.**chi
        rem = mass - reserve - float(medium.sum())
        if rem > 0:
            break
    else:
        return {'status': 'medium_rejection_limit', 'attempts': max_trials}
    large_lc = np.ones(k)
    large_chi = fr.sample_nasa_log_am(large_lc, kind, rng)
    large_area = fr.average_cross_section_area_m2(large_lc)
    trial = large_area / 10.**large_chi
    scale = rem / float(trial.sum())
    large_mass = trial * scale
    return {'status': 'ok', 'attempts': attempt, 'medium_count': n_medium,
            'medium_mass_kg': float(medium.sum()), 'small_reserve_kg': reserve,
            'large_count': k, 'large_mass_kg': float(large_mass.sum()),
            'large_mass_scale': float(scale), 'large_chi_shift': float(-np.log10(scale)),
            'mass_error_kg': float(abs(reserve + medium.sum() + large_mass.sum() - mass))}


def summarize(values):
    if not values:
        return None
    a = np.asarray(values, float)
    return {'mean': float(a.mean()), 'p05': float(np.quantile(a,.05)),
            'median': float(np.median(a)), 'p95': float(np.quantile(a,.95))}


def run_case(case, seeds, max_trials=32):
    name, masses, kinds = case
    total = sum(masses)
    shares = np.asarray(masses)/total
    reserves = [expected_band_mass(total, s, kind) for s,kind in zip(shares,kinds)]
    n = round(fr.expected_fragment_count(total,.1)-fr.expected_fragment_count(total,1.))
    variants = []
    for k in (1,2,4):
        rows = []
        failures = {}
        for seed in range(seeds):
            # Same medium draws across k; separate stream for each parent.
            streams = np.random.SeedSequence(seed).spawn(3)
            n0 = int(np.random.default_rng(streams[0]).binomial(n, shares[0]))
            sides = [close_parent(m,kind,num,r,k,np.random.default_rng(stream),max_trials)
                     for m,kind,num,r,stream in zip(masses,kinds,(n0,n-n0),reserves,streams[1:])]
            if any(s['status']!='ok' for s in sides):
                for s in sides:
                    if s['status']!='ok':
                        failures[s['status']] = failures.get(s['status'],0)+1
                continue
            rows.append(sides)
        flat = [s for row in rows for s in row]
        variants.append({'large_count_per_parent': k, 'success_events':len(rows),
                         'failed_events': seeds-len(rows), 'failed_parent_reasons':failures,
                         'retry_event_fraction_given_success': (sum(any(s['attempts']>1 for s in row) for row in rows)/len(rows) if rows else None),
                         'medium_mass_kg_given_success': summarize([sum(s['medium_mass_kg'] for s in row) for row in rows]),
                         'large_mass_kg_given_success': summarize([sum(s['large_mass_kg'] for s in row) for row in rows]),
                         'large_mass_scale_by_parent': [summarize([row[i]['large_mass_scale'] for row in rows]) for i in range(2)],
                         'abs_chi_shift_by_parent': [summarize([abs(row[i]['large_chi_shift']) for row in rows]) for i in range(2)],
                         'fraction_large_parent_groups_shift_over_1dex': (sum(abs(s['large_chi_shift'])>1 for s in flat)/len(flat) if flat else None),
                         'max_parent_mass_error_kg': max((s['mass_error_kg'] for s in flat),default=None)})
    return {'case':name,'masses_kg':masses,'parent_types':kinds,'small_reserve_kg_by_parent':reserves,
            'medium_candidate_count':n,'variants':variants}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--seeds',type=int,default=500)
    p.add_argument('--max-trials',type=int,default=32)
    p.add_argument('--output',type=Path,default=ROOT/'results/f9_9_5_3_mass_closure_prototype.json')
    a=p.parse_args()
    if a.seeds<=0 or a.max_trials<=0:
        p.error('positive seeds and max-trials required')
    report={'scope':'Mass-only catastrophic prototype; no production changes, no orbit or velocity model. 1 mm–10 cm reserve is unconditional expected mass, not a sampled population. No mass below 1 mm. Large fragments represented at 1 m; count and mass scaling experimental, not NASA prescription. Rejection conditions the medium distribution; statistics are conditional on success.',
            'numpy_version':np.__version__,'seeds':a.seeds,'max_trials':a.max_trials,
            'cases':[run_case(c,a.seeds,a.max_trials) for c in CASES]}
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    for c in report['cases']:
        print(c['case'], 'small reserve kg', np.round(c['small_reserve_kg_by_parent'],2))
        for v in c['variants']:
            print('  large/parent',v['large_count_per_parent'],'success',v['success_events'],'failed',v['failed_events'],'shift > 1 dex',v['fraction_large_parent_groups_shift_over_1dex'])
    print('JSON:',a.output)


if __name__=='__main__':
    main()
