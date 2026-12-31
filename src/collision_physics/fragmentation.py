from __future__ import annotations
from dataclasses import dataclass
import numpy as np

# constants
CATASTROPHIC_EMR_JG = 40.0          # próg katastroficzności [J/g]
L_MIN_DEFAULT_M = 0.10              # dolna granica generowanych fragmentów [m]
AM_MODELS = ("legacy", "SC", "RB", "parental", "parental_v2")
AM_PARENT_TYPES = ("unknown", "SC", "RB")
# "common": V1/V2, one fast fragment contracts the whole cloud. "per_fragment": V3.
VELOCITY_CAPS = ("common", "per_fragment")
LC_AM_VALIDITY_M = 0.11             # dolna granica ważności bimodalnego A/M [m]

N_COEFF = 0.1                       # N(>Lc) = 0.1 * M^0.75 * Lc^-1.71
N_MASS_EXP = 0.75
N_SIZE_EXP = 1.71

# NASA SBM 1998 Revision, section 4, equations (4-1) and (4-2).
# Below 1.67 mm the fragment is represented as a cube; above it as a thin plate.
LC_AREA_TRANSITION_M = 0.00167
AREA_COEFF_SMALL = 0.540424
AREA_EXP_SMALL = 2.0
AREA_COEFF_LARGE = 0.556945
AREA_EXP_LARGE = 2.004707
# Backwards-compatible alias; use average_cross_section_area_m2() in new code.
AREA_COEFF = AREA_COEFF_SMALL

# delta v: log10(delta v[m/s]) ~ N(0.9*chi + 2.9, 0.4),  chi = log10(A/M)   (kolizja)
DV_MU_SLOPE, DV_MU_OFFSET, DV_SIGMA = 0.9, 2.9, 0.4

# NASA SBM 1998 Revision: hypervelocity-collision fragment delta-v is bounded
# at approximately 1.3 times the impact velocity. The threshold is configurable
# because the sound speed depends on the target/projectile material.
HYPERVELOCITY_THRESHOLD_KMS = 4.0
HYPERVELOCITY_DV_CAP_FACTOR = 1.3

# A/M dla statku kosmicznego: kawałkami liniowe w lambda = log10(Lc)
# (wartości na krańcach przedziałów, np.interp trzyma stałe wartości poza nimi)
_AM_ALPHA = ([-1.95, 0.55], [0.0, 1.0])
_AM_MU1 = ([-1.1, 0.0], [-0.6, -0.95])
_AM_SIG1 = ([-1.3, -0.3], [0.1, 0.3])
_AM_MU2 = ([-0.7, -0.1], [-1.2, -2.0])
_AM_SIG2 = ([-0.5, -0.3], [0.5, 0.3])

AM_PIVOT_M = 0.15     # reference size of AMLaw.size_slope


@dataclass(frozen=True)
class AMLaw:
    """EXPERIMENTAL, not validated: change of the NASA A/M distribution of one parent class.

    With m(Lc) the mean of the NASA SC/RB mixture and chi = log10(A/M) sampled from it:
    chi' = m + shift + size_slope*log10(Lc/0.15 m) + width*(chi - m).
    Defaults leave the NASA distribution unchanged; no extra random numbers are drawn.
    """
    shift: float = 0.0
    width: float = 1.0
    size_slope: float = 0.0

    def __post_init__(self):
        if not all(np.isfinite(x) for x in (self.shift, self.width, self.size_slope)):
            raise ValueError("A/M law parameters must be finite")
        if not (-1 <= self.shift <= 1 and 0.25 <= self.width <= 3 and -2 <= self.size_slope <= 2):
            raise ValueError("A/M law: shift -1..1, width 0.25-3, size_slope -2..2")

    def apply(self, chi, lc_m, parent_type):
        if self == AMLaw():
            return chi
        weights, mu, _ = nasa_am_components(lc_m, parent_type)
        mean = np.sum(weights * mu, axis=-1)
        return (mean + self.shift + self.size_slope * np.log10(lc_m / AM_PIVOT_M)
                + self.width * (chi - mean))


@dataclass
class Body:
    mass_kg: float
    radius_m: float
    velocity_kms: tuple[float, float, float]
    am_type: str = "unknown"
    am_law: AMLaw | None = None      # experimental, parental A/M modes only


@dataclass
class BreakupResult:
    catastrophic: bool
    energy_j: float
    emr_jg: float
    mass_involved_kg: float          # M we wzorze na liczbę fragmentów
    mass_budget_kg: float            # limit sumy mas fragmentów
    n_expected: int                  # N(>= L_MIN) ze wzoru, przed przycięciem budżetem
    lc_m: np.ndarray                 # (n,)
    am_m2_per_kg: np.ndarray         # (n,)
    mass_kg: np.ndarray              # (n,)
    velocity_kms: np.ndarray         # (n, 3)
    remnant_mass_kg: float           # masa nieśledzona (pozostałość + fragmenty < L_MIN)
    remnant_velocity_kms: np.ndarray
    v_cm_kms: np.ndarray
    dv_kinetic_fraction: float       # energia kinetyczna Δv / energia dostępna w układzie CM

    dv_energy_scale: float = 1.0     # global kick scaling after momentum correction
    dv_cap_kms: float | None = None
    dv_cap_applied: bool = False
    dv_max_before_cap_kms: float = 0.0
    dv_max_after_cap_kms: float = 0.0
    am_model_effective: str = "legacy"
    fragment_parent_index: np.ndarray | None = None  # input a/b indices, only parental mode
    dv_count_above_cap_before: int = 0  # after momentum centering, before clipping

    @property
    def n_fragments(self) -> int:
        return len(self.mass_kg)


def collision_energetics(m_a_kg, m_b_kg, v_rel_kms):
    m_p, m_t = sorted((float(m_a_kg), float(m_b_kg)))
    if m_p <= 0:
        return 0.0, 0.0, False
    energy_j = 0.5 * m_p * (v_rel_kms * 1000.0) ** 2
    emr = energy_j / (m_t * 1000.0)
    return energy_j, emr, emr >= CATASTROPHIC_EMR_JG


def mass_involved(m_t_kg, m_p_kg, v_rel_kms, catastrophic):
    if catastrophic:
        return m_t_kg + m_p_kg
    return m_p_kg * v_rel_kms ** 2


def expected_fragment_count(m_involved_kg, l_min_m):
    return N_COEFF * m_involved_kg ** N_MASS_EXP * l_min_m ** (-N_SIZE_EXP)


def sample_lengths(n, l_min, l_max, rng):
    b = N_SIZE_EXP
    lo, hi = l_max ** (-b), l_min ** (-b)
    return (lo + rng.random(n) * (hi - lo)) ** (-1.0 / b)


def average_cross_section_area_m2(lc_m):
    """NASA SBM 1998 average cross-sectional area from characteristic length.

    Equation (4-1) applies through 1.67 mm (cube); equation (4-2) applies
    from 1.67 mm (square plate with size-dependent thickness).
    Accepts a scalar or NumPy array and preserves the input shape.
    """
    lc = np.asarray(lc_m, dtype=float)
    if np.any(~np.isfinite(lc)) or np.any(lc <= 0.0):
        raise ValueError("characteristic lengths must be positive and finite")
    area = np.where(
        lc <= LC_AREA_TRANSITION_M,
        AREA_COEFF_SMALL * lc ** AREA_EXP_SMALL,
        AREA_COEFF_LARGE * lc ** AREA_EXP_LARGE,
    )
    return float(area) if area.ndim == 0 else area


def characteristic_length_from_area_m(area_m2):
    """Inverse of average_cross_section_area_m2(), including its 1.67 mm join."""
    area = np.asarray(area_m2, dtype=float)
    if np.any(~np.isfinite(area)) or np.any(area <= 0.0):
        raise ValueError("cross-sectional areas must be positive and finite")
    transition_area = AREA_COEFF_SMALL * LC_AREA_TRANSITION_M ** AREA_EXP_SMALL
    lc = np.where(
        area <= transition_area,
        (area / AREA_COEFF_SMALL) ** (1.0 / AREA_EXP_SMALL),
        (area / AREA_COEFF_LARGE) ** (1.0 / AREA_EXP_LARGE),
    )
    return float(lc) if lc.ndim == 0 else lc


def sample_log_area_to_mass(lc, rng):
    lam = np.log10(np.maximum(lc, LC_AM_VALIDITY_M))
    alpha = np.interp(lam, *_AM_ALPHA)
    mu1, s1 = np.interp(lam, *_AM_MU1), np.interp(lam, *_AM_SIG1)
    mu2, s2 = np.interp(lam, *_AM_MU2), np.interp(lam, *_AM_SIG2)
    first_mode = rng.random(len(lc)) < alpha
    return np.where(first_mode, rng.normal(mu1, s1), rng.normal(mu2, s2))


def nasa_am_components(lc_m, parent_type):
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
        alpha = np.interp(lam, *_AM_ALPHA)
        mu1 = np.interp(lam, *_AM_MU1)
        sig1 = np.interp(lam, *_AM_SIG1)
        mu2 = np.interp(lam, *_AM_MU2)
        sig2 = np.interp(lam, *_AM_SIG2)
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


def sample_nasa_log_am(lc, parent_type, rng):
    weights, mu, sigma = nasa_am_components(lc, parent_type)
    u = rng.random(weights.shape[:-1])
    mode = np.minimum(np.sum(u[..., None] >= np.cumsum(weights, axis=-1), axis=-1), 2)
    idx = mode[..., None]
    return rng.normal(np.take_along_axis(mu, idx, axis=-1)[..., 0],
                      np.take_along_axis(sigma, idx, axis=-1)[..., 0])


@dataclass(frozen=True)
class DeltaVLaw:
    """EXPERIMENTAL, not validated: opt-in replacement of the SBM collision delta-v mean.

    mu(chi) = mu_SBM(pivot) + slope*(chi - pivot) + level_shift, mu = mean log10(dv [m/s]).
    A fraction ``explosion_fraction`` of the fragments instead follows the published SBM
    explosion mean 0.2*chi + 1.85. pivot=None: median chi of the event's fragments.
    Defaults reproduce the SBM up to rounding. sigma and directions are unchanged.
    """
    slope: float = DV_MU_SLOPE
    level_shift: float = 0.0
    explosion_fraction: float = 0.0
    pivot: float | None = None

    def __post_init__(self):
        values = [self.slope, self.level_shift, self.explosion_fraction]
        if self.pivot is not None:
            values.append(self.pivot)
        if not all(np.isfinite(x) for x in values):
            raise ValueError("delta-v law parameters must be finite")
        if not (0 <= self.slope <= 2 and -1 <= self.level_shift <= 1
                and 0 <= self.explosion_fraction <= 1):
            raise ValueError("delta-v law: slope 0-2, level_shift -1..1, explosion_fraction 0-1")

    def mean(self, chi, rng):
        pivot = self.pivot if self.pivot is not None else float(np.median(chi)) if len(chi) else 0.0
        mu = DV_MU_SLOPE * pivot + DV_MU_OFFSET + self.slope * (chi - pivot) + self.level_shift
        if self.explosion_fraction:
            mu = np.where(rng.random(len(chi)) < self.explosion_fraction, 0.2 * chi + 1.85, mu)
        return mu


def sample_delta_v_kms(chi, rng, law=None):
    mu = DV_MU_SLOPE * chi + DV_MU_OFFSET if law is None else law.mean(chi, rng)
    speed_kms = 10.0 ** rng.normal(mu, DV_SIGMA) / 1000.0
    d = rng.normal(size=(len(chi), 3))
    d /= np.linalg.norm(d, axis=1, keepdims=True)
    return d * speed_kms[:, None]


def _mass_centre_delta_v(dv, mass):
    """Remove the mass-weighted mean so the fragment cloud has zero net kick momentum."""
    dv = np.asarray(dv, dtype=float).copy()
    mass = np.asarray(mass, dtype=float)
    if len(dv) and float(np.sum(mass)) > 0.0:
        dv -= np.sum(mass[:, None] * dv, axis=0) / np.sum(mass)
    return dv


def _cap_delta_v(dv, mass, cap_kms):
    """Cap kick magnitudes while retaining zero mass-weighted kick momentum."""
    dv = _mass_centre_delta_v(dv, mass)
    before = float(np.linalg.norm(dv, axis=1).max()) if len(dv) else 0.0
    if cap_kms is None or before <= cap_kms:
        return dv, False, before, before

    speed = np.linalg.norm(dv, axis=1)
    factors = np.minimum(1.0, cap_kms / np.maximum(speed, np.finfo(float).tiny))
    dv = _mass_centre_delta_v(dv * factors[:, None], mass)
    after = float(np.linalg.norm(dv, axis=1).max()) if len(dv) else 0.0
    # Recentring the individually clipped vectors can move a few of them over
    # the envelope. A common final contraction restores the cap and zero momentum.
    if after > cap_kms:
        dv *= cap_kms / after
    after = float(np.linalg.norm(dv, axis=1).max()) if len(dv) else 0.0
    return dv, True, before, after


def limit_kicks(kicks_kms, masses_kg, centres_kms, cap_kms):
    """Smallest mass-weighted change that puts every fragment inside the speed limit.

    Minimises sum(m |k - k0|^2) subject to |centre + k| <= cap for each fragment and
    sum(m k) = 0. The solution is k = P(k0 + shift) with one momentum multiplier
    ``shift``; P projects a fragment's state velocity onto the sphere of radius cap.
    ``kicks_kms`` must have zero mass-weighted sum and every centre must be feasible.
    Kinetic energy cannot increase, because zero kicks are feasible.
    Returns (kicks, number of fragments that were above the limit).
    """
    k0 = np.asarray(kicks_kms, dtype=float)
    mass = np.asarray(masses_kg, dtype=float)
    centres = np.broadcast_to(np.asarray(centres_kms, dtype=float), k0.shape)
    above = int(np.count_nonzero(np.linalg.norm(centres + k0, axis=1) > cap_kms))
    if not above:
        return k0.copy(), 0
    if np.any(np.linalg.norm(centres, axis=1) > cap_kms):
        raise ValueError("cloud centre is outside the velocity limit")
    radius = cap_kms * (1.0 - 1e-12)
    total = float(mass.sum())

    def project(shift):
        x = centres + k0 + shift
        speed = np.linalg.norm(x, axis=1)
        out = speed > radius
        x[out] *= (radius / speed[out])[:, None]
        kicks = x - centres
        return kicks, mass @ kicks / total, x, speed, out

    shift = np.zeros(3)
    kicks, error, x, speed, out = project(shift)
    for _ in range(200):
        if np.linalg.norm(error) <= 1e-13 * cap_kms:
            break
        # Newton step: the Jacobian of P is the identity inside the sphere.
        unit = x[out] / radius
        weight = mass[out] * radius / speed[out]
        jacobian = (mass[~out].sum() * np.eye(3) + weight.sum() * np.eye(3)
                    - (unit * weight[:, None]).T @ unit) / total
        trial = shift - np.linalg.solve(jacobian + 1e-12 * np.eye(3), error)
        result = project(trial)
        if not np.linalg.norm(result[1]) < np.linalg.norm(error):
            trial = shift - error              # always-convergent fallback step
            result = project(trial)
        shift = trial
        kicks, error, x, speed, out = result
    if np.linalg.norm(error) > 1e-10 * cap_kms:
        raise ArithmeticError("velocity limit and momentum balance did not converge")
    return kicks - error, above


def simulate_collision(a: Body, b: Body, l_min_m=L_MIN_DEFAULT_M, seed=None, *,
                       hypervelocity_threshold_kms=HYPERVELOCITY_THRESHOLD_KMS,
                       am_model="legacy", velocity_cap="common", dv_law=None) -> BreakupResult:
    if am_model not in AM_MODELS:
        raise ValueError(f"am_model must be one of {AM_MODELS}")
    if am_model != "legacy" and (not np.isfinite(l_min_m) or l_min_m < .001):
        raise ValueError("experimental A/M requires l_min_m >= 1 mm")
    if velocity_cap not in VELOCITY_CAPS:
        raise ValueError(f"velocity_cap must be one of {VELOCITY_CAPS}")
    rng = np.random.default_rng(seed)

    target, projectile = (a, b) if a.mass_kg >= b.mass_kg else (b, a)
    v_t = np.asarray(target.velocity_kms, float)
    v_p = np.asarray(projectile.velocity_kms, float)
    v_rel = float(np.linalg.norm(v_t - v_p))
    m_tot = target.mass_kg + projectile.mass_kg
    v_cm = (target.mass_kg * v_t + projectile.mass_kg * v_p) / m_tot

    energy_j, emr, cata = collision_energetics(target.mass_kg, projectile.mass_kg, v_rel)
    m_inv = mass_involved(target.mass_kg, projectile.mass_kg, v_rel, cata)
    effective = am_model
    if am_model in ("parental", "parental_v2"):
        if a.am_type not in AM_PARENT_TYPES or b.am_type not in AM_PARENT_TYPES:
            raise ValueError(f"am_type must be one of {AM_PARENT_TYPES}")
        # Non-catastrophic ejecta provenance is not yet resolved. Unknown bodies
        # are not silently classified as spacecraft or rocket stages.
        if not cata:
            effective = "legacy_noncat_fallback"
        elif am_model == "parental" and "unknown" in (a.am_type, b.am_type):
            effective = "legacy_unknown_fallback"
    parental = effective in ("parental", "parental_v2")
    if hypervelocity_threshold_kms is not None:
        hypervelocity_threshold_kms = float(hypervelocity_threshold_kms)
        if not np.isfinite(hypervelocity_threshold_kms) or hypervelocity_threshold_kms <= 0.0:
            raise ValueError("hypervelocity_threshold_kms must be positive and finite, or None")
    dv_cap_kms = (
        HYPERVELOCITY_DV_CAP_FACTOR * v_rel
        if hypervelocity_threshold_kms is not None and v_rel > hypervelocity_threshold_kms
        else None
    )
    # budżet masy: katastrofa -> cała masa; inaczej nie więcej niż masa celu
    budget = m_tot if cata else min(m_inv, target.mass_kg)

    n_exp = expected_fragment_count(m_inv, l_min_m)
    n = int(round(n_exp))
    l_max = 2.0 * max(target.radius_m, projectile.radius_m)

    empty = np.empty(0)
    if n == 0 or l_max <= l_min_m:
        return BreakupResult(cata, energy_j, emr, m_inv, budget, n, empty, empty, empty,
                             np.empty((0, 3)), m_tot, v_cm.copy(), v_cm, 0.0,
                             dv_cap_kms=dv_cap_kms, am_model_effective=effective,
                             fragment_parent_index=np.empty(0, dtype=np.int64) if parental else None)

    lc = sample_lengths(n, l_min_m, l_max, rng)
    owner = None
    if parental:
        # Experimental allocation: a candidate's probability of originating from
        # a parent is proportional to that parent's mass. This is a hypothesis,
        # not a NASA prescription. Assign before A/M sampling, never relabel.
        target_index = 0 if target is a else 1
        owner = np.where(rng.random(n) < target.mass_kg / m_tot,
                         target_index, 1 - target_index)
        chi = np.empty(n)
        for side, body in ((target_index, target), (1 - target_index, projectile)):
            sel = owner == side
            if effective == "parental_v2" and 2 * body.radius_m < l_max:
                # The smaller parent cannot supply a piece larger than itself.
                # When it is below cutoff its share stays untracked.
                upper = 2 * body.radius_m
                if upper < l_min_m:
                    owner[sel] = -1
                    chi[sel] = 0.
                    continue
                lc[sel] = sample_lengths(sel.sum(), l_min_m, upper, rng)
            # Unknown material affects only this cloud, never the provenance
            # or A/M law of the other parent. Also works on later generations.
            chi[sel] = (sample_log_area_to_mass(lc[sel], rng) if body.am_type == "unknown"
                        else sample_nasa_log_am(lc[sel], body.am_type, rng))
            if body.am_law is not None and body.am_type != "unknown":
                chi[sel] = body.am_law.apply(chi[sel], lc[sel], body.am_type)
    else:
        chi = (sample_log_area_to_mass(lc, rng) if effective.startswith("legacy")
               else sample_nasa_log_am(lc, effective, rng))
    area = average_cross_section_area_m2(lc)
    mass = area / 10.0 ** chi

    # budżet masy: gdy suma przekracza masę, usuwane są NAJWIĘKSZE fragmenty
    # (zostaje najdłuższy prefiks od najmniejszych, którego suma mieści się w budżecie)
    order = np.argsort(mass)
    if parental:
        # Preserve provenance and independent parent budgets. The old trimming
        # policy is retained within each parent until the mass-closure milestone.
        parts = []
        for side, body in enumerate((a, b)):
            indices = order[owner[order] == side]
            parts.append(indices[np.cumsum(mass[indices]) <= body.mass_kg])
        keep = np.concatenate(parts)
        keep = keep[np.argsort(mass[keep])]
        owner = owner[keep]
    else:
        keep = order[np.cumsum(mass[order]) <= budget]
    lc, chi, mass = lc[keep], chi[keep], mass[keep]

    dv = (sample_delta_v_kms(chi, rng) if dv_law is None
          else sample_delta_v_kms(chi, rng, dv_law))
    count_above_cap = (int(np.count_nonzero(np.linalg.norm(
        _mass_centre_delta_v(dv, mass), axis=1) > dv_cap_kms))
        if dv_cap_kms is not None else 0)
    if velocity_cap == "per_fragment" and dv_cap_kms is not None:
        dv = _mass_centre_delta_v(dv, mass)
        max_before_cap = float(np.linalg.norm(dv, axis=1).max()) if len(dv) else 0.0
        cap_applied = False
        if max_before_cap > dv_cap_kms:
            dv, _ = limit_kicks(dv, mass, np.zeros(3), dv_cap_kms)
            cap_applied = True
    else:
        dv, cap_applied, max_before_cap, _ = _cap_delta_v(dv, mass, dv_cap_kms)
    ke_dv = 0.5 * float(np.sum(mass * (np.linalg.norm(dv, axis=1) * 1000.0) ** 2))
    mu_red = target.mass_kg * projectile.mass_kg / m_tot
    ke_cm = 0.5 * mu_red * (v_rel * 1000.0) ** 2
    # SBM samples kicks empirically, independently of the available impact energy.
    # Contract all momentum-centred kicks together only when the CM budget is
    # exceeded. A tiny numerical margin avoids rounding above the ceiling.
    # This preserves masses, directions and zero total kick momentum.
    energy_scale = 1.0
    if ke_dv > ke_cm:
        energy_scale = float(np.sqrt((1.0 - 1e-12) * ke_cm / ke_dv))
        dv *= energy_scale
        ke_dv = 0.5 * float(np.sum(mass * (np.linalg.norm(dv, axis=1) * 1000.0) ** 2))
    max_after_cap = float(np.linalg.norm(dv, axis=1).max()) if len(dv) else 0.0
    velocity = v_cm + dv

    return BreakupResult(
        catastrophic=cata, energy_j=energy_j, emr_jg=emr,
        mass_involved_kg=m_inv, mass_budget_kg=budget, n_expected=n,
        lc_m=lc, am_m2_per_kg=10.0 ** chi, mass_kg=mass, velocity_kms=velocity,
        remnant_mass_kg=m_tot - float(mass.sum()), remnant_velocity_kms=v_cm.copy(),
        v_cm_kms=v_cm, dv_kinetic_fraction=ke_dv / ke_cm if ke_cm > 0 else 0.0,
        dv_energy_scale=energy_scale, dv_cap_kms=dv_cap_kms,
        dv_cap_applied=cap_applied, dv_max_before_cap_kms=max_before_cap,
        dv_max_after_cap_kms=max_after_cap,
        am_model_effective=effective, fragment_parent_index=owner,
        dv_count_above_cap_before=count_above_cap,
    )
