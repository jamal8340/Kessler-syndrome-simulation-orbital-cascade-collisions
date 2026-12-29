"""Experimental A/M reference; does not change production fragmentation."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / 'src/collision_physics/fragmentation.py'
sys.path.insert(0, str(SOURCE.parent))
import fragmentation as fr


def components(lc_m, parent_type):
    """Return weights, means and sigmas of three normal components in log10(A/M).

    Order: SOC, large mode 1, large mode 2. Bridge: linear mixture in Lc
    between 0.08 and 0.11 m, an explicit experimental choice.
    """
    lc = np.asarray(lc_m, dtype=float)
    if np.any(~np.isfinite(lc)) or np.any(lc < 0.001):
        raise ValueError('Lc must be finite and >= 1 mm')
    if parent_type not in ('SC', 'RB'):
        raise ValueError('parent_type must be SC or RB')
    lam = np.log10(lc)
    mu_s = np.interp(lam, [-1.75, -1.25], [-0.3, -1.0])
    sig_s = 0.2 + 0.1333 * np.maximum(lam + 3.5, 0.)
    if parent_type == 'SC':
        alpha = np.interp(lam, [-1.95, .55], [0., 1.])
        mu1 = np.interp(lam, [-1.1, 0.], [-.6, -.95])
        sig1 = np.interp(lam, [-1.3, -.3], [.1, .3])
        mu2 = np.interp(lam, [-.7, -.1], [-1.2, -2.])
        sig2 = np.interp(lam, [-.5, -.3], [.5, .3])
    else:
        alpha = np.interp(lam, [-1.4, 0.], [1., .5])
        mu1 = np.interp(lam, [-.5, 0.], [-.45, -.9])
        sig1 = np.full_like(lam, .55)
        mu2 = np.full_like(lam, -.9)
        sig2 = np.interp(lam, [-1., .1], [.28, .1])
    w = np.clip((lc - .08) / .03, 0., 1.)
    return (np.stack([1-w, w*alpha, w*(1-alpha)], axis=-1),
            np.stack([mu_s, mu1, mu2], axis=-1),
            np.stack([sig_s, sig1, sig2], axis=-1))


def sample_log_am(lc, parent_type, rng):
    weights, mu, sigma = components(lc, parent_type)
    u = rng.random(weights.shape[:-1])
    mode = np.minimum(np.sum(u[..., None] >= np.cumsum(weights, axis=-1), axis=-1), 2)
    idx = mode[..., None]
    return rng.normal(np.take_along_axis(mu, idx, axis=-1)[..., 0],
                      np.take_along_axis(sigma, idx, axis=-1)[..., 0])


def legacy_components(lc):
    lam = np.log10(np.maximum(lc, fr.LC_AM_VALIDITY_M))
    a = np.interp(lam, *fr._AM_ALPHA)
    return (np.stack([a, 1-a], axis=-1),
            np.stack([np.interp(lam, *fr._AM_MU1), np.interp(lam, *fr._AM_MU2)], axis=-1),
            np.stack([np.interp(lam, *fr._AM_SIG1), np.interp(lam, *fr._AM_SIG2)], axis=-1))


def mean_mass(lc, mixture):
    w, mu, sigma = mixture
    # E[10**(-chi)] for a Gaussian chi, not 1/E[A/M].
    return fr.average_cross_section_area_m2(lc) * np.sum(
        w * np.exp(-np.log(10)*mu + .5*(np.log(10)*sigma)**2), axis=-1)


def band_mass(mass_involved, lower, upper, model, bins=20000):
    # Exact expected number per geometric bin; evaluate mass at midpoint.
    edges = np.geomspace(lower, upper, bins+1)
    mid = np.sqrt(edges[:-1]*edges[1:])
    counts = fr.expected_fragment_count(mass_involved, edges[:-1]) - fr.expected_fragment_count(mass_involved, edges[1:])
    mixture = legacy_components(mid) if model == 'legacy' else components(mid, model)
    return float(np.sum(counts * mean_mass(mid, mixture)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--samples', type=int, default=100000)
    parser.add_argument('--output', type=Path, default=ROOT/'results/f9_9_4_am_audit.json')
    args = parser.parse_args()
    if args.samples < 1:
        parser.error('--samples must be positive')
    fixed = []
    for lc in (.001,.01,.05,.08,.09,.10,.11,.2,.5,1.):
        for model in ('legacy','SC','RB'):
            lengths = np.full(args.samples, lc)
            rng = np.random.default_rng(42)
            mix = legacy_components(lc) if model == 'legacy' else components(lc, model)
            chi = fr.sample_log_area_to_mass(lengths,rng) if model == 'legacy' else sample_log_am(lengths,model,rng)
            mass = fr.average_cross_section_area_m2(lc)/10**chi
            fixed.append(dict(lc_m=lc,model=model,chi_mean=float(chi.mean()),chi_std=float(chi.std()),am_median=float(np.median(10**chi)),mean_mass_kg=float(mass.mean()),analytic_mean_mass_kg=float(mean_mass(lc,mix)),fraction_am_gt_1=float(np.mean(chi>0))))
    bands = []
    for m in (1460.,1480.,900.):
        for model in ('legacy','SC','RB'):
            small=band_mass(m,.001,.1,model)
            tracked=band_mass(m,.1,1.,model)
            bands.append(dict(mass_involved_kg=m,model=model,expected_mass_1mm_to_10cm_kg=small,expected_mass_10cm_to_1m_kg=tracked,expected_total_1mm_to_1m_kg=small+tracked,expected_total_fraction=(small+tracked)/m))
    report=dict(scope='Unconditioned analytic mass expectations and fixed-length Monte Carlo; no mass closure, no orbit replay, no engine changes.',reference='Johnson et al. (2001), DOI 10.1016/S0273-1177(01)00423-9, eqs. 5-7',assumptions=['Linear probability mixture in Lc across 8-11 cm is an experimental bridge; rounded continuous coefficients.','SC and RB are pure-type sensitivity cases, not assignments of parents to historical events.','No fragments below 1 mm; power law assumed in 1 mm-1 m; expectations before mass conditioning.','A/M above 1 m2/kg may be biased by solar radiation pressure.'],source_sha256=hashlib.sha256(SOURCE.read_bytes()).hexdigest(),numpy_version=np.__version__,samples_per_point=args.samples,fixed_length=fixed,mass_bands=bands)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    for row in bands:
        print(f"{row['mass_involved_kg']:g} kg {row['model']:6s}: small={row['expected_mass_1mm_to_10cm_kg']:.2f} kg; tracked={row['expected_mass_10cm_to_1m_kg']:.2f} kg; sum={row['expected_total_fraction']:.1%} of mass")
    print('JSON:',args.output)


if __name__ == '__main__':
    main()
