"""Experimental representation of unresolved catastrophic-breakup mass.

No new mass is created. The small-fragment estimate is an unconditional
expectation, not a reconstruction of actual pieces. Any excess is represented
by at most one self-similar structural proxy per parent.
"""
from __future__ import annotations

import numpy as np
from collision_physics import fragmentation as fr


def expected_small_mass(m_total, parent_mass, cutoff_m, parent_radius_m, kind):
    """Integrate the SBM size law and E[A/(A/M)] from 1 mm to cutoff.

    Parent share is proportional to mass, as in parental sampling. The small
    distribution is SOC-based even for legacy/unknown parents (SC bridge).
    """
    upper = min(float(cutoff_m), 2.0 * float(parent_radius_m), 1.0)
    if upper <= .001:
        return 0.0
    edges = np.geomspace(.001, upper, 513)
    lc = np.sqrt(edges[:-1] * edges[1:])
    w, mu, sigma = fr.nasa_am_components(lc, 'RB' if kind == 'RB' else 'SC')
    ln10 = np.log(10.0)
    mean_mass = fr.average_cross_section_area_m2(lc) * np.sum(
        w * np.exp(-ln10 * mu + .5 * (ln10 * sigma)**2), axis=-1)
    counts = fr.expected_fragment_count(m_total, edges[:-1]) - fr.expected_fragment_count(m_total, edges[1:])
    return float(parent_mass / m_total * np.sum(counts * mean_mass))


def plan_remnants(parent_masses, parent_radii, parent_am, parent_types,
                  remaining, cutoff_m, slots, *, max_fraction=1.):
    """Return proxy rows (side, mass, Lc, A/M) and accounting per parent.

    Keep up to the expected sub-threshold mass in the reservoir. Transfer only
    the excess if the self-similar proxy is itself above the tracking threshold
    and a fragment slot is available. If cutoff > 1 m the small-band model is
    insufficient; leave the reservoir unchanged and report this explicitly.
    """
    if not 0 <= max_fraction <= 1:
        raise ValueError("max_fraction must lie in [0,1]")
    proxies, audit = [], []
    total = float(np.sum(parent_masses))
    for side in range(2):
        mass, radius, residual = map(float, (parent_masses[side], parent_radii[side], remaining[side]))
        expected = expected_small_mass(total, mass, cutoff_m, radius, parent_types[side])
        reserve = min(residual, expected)
        excess = max(0., residual - reserve)
        # Sensitivity bound, not an empirical largest-fragment law.
        candidate = min(excess, mass * max_fraction)
        lc = 2. * radius * np.cbrt(candidate / mass)
        am = float(parent_am[side])
        if not np.isfinite(am) or am <= 0.:
            am = np.pi * radius**2 / mass
        status = 'created'
        if cutoff_m > 1.:
            status = 'cutoff_above_model_range'
        elif excess <= 0.:
            status = 'no_excess_after_small_reserve'
        elif candidate == 0.:
            status = 'proxy_disabled_by_limit'
        elif not np.isfinite(lc) or lc < cutoff_m or lc <= 0. or am <= 0.:
            status = 'proxy_below_tracking_threshold'
        elif len(proxies) >= slots:
            status = 'fragment_cap_reached'
        if status == 'created':
            # Same effective density and shape factor as parent. A scales as
            # mass^(2/3). This is a geometric proxy, not a sampled SBM fragment.
            proxies.append((side, candidate, float(lc), float(am / np.cbrt(candidate / mass))))
        promoted = candidate if status == 'created' else 0.
        audit.append(dict(parent_index=side, residual_before_kg=residual,
                          expected_small_mass_kg=expected, small_reserve_kg=reserve,
                          small_mass_shortfall_kg=max(0., expected-residual),
                          promoted_mass_kg=promoted,
                          unresolved_excess_kg=excess-promoted, status=status))
    return proxies, audit
