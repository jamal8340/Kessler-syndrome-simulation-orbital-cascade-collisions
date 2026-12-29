from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src" / "collision_physics"))
import fragmentation as fr  # noqa: E402


CASES = (
    {
        "case": "iridium_33_x_cosmos_2251",
        "mass_a_kg": 900.0,
        "mass_b_kg": 560.0,
        "radius_a_m": 1.5,
        "radius_b_m": 1.2,
        "impact_speed_kms": 11.7,
    },
    {
        "case": "fengyun_1c_x_asat",
        "mass_a_kg": 880.0,
        "mass_b_kg": 600.0,
        "radius_a_m": 1.5,
        "radius_b_m": 0.5,
        "impact_speed_kms": 8.07,
    },
)


def _summary(values: list[float]) -> dict[str, float | None]:
    data = np.asarray(values, dtype=float)
    data = data[np.isfinite(data)]
    if not len(data):
        return {"mean": None, "median": None, "p05": None, "p95": None}
    return {
        "mean": float(np.mean(data)),
        "median": float(np.median(data)),
        "p05": float(np.quantile(data, 0.05)),
        "p95": float(np.quantile(data, 0.95)),
    }


def _one_seed(case: dict, seed: int, l_min_m: float) -> dict:
    ma = float(case["mass_a_kg"])
    mb = float(case["mass_b_kg"])
    ra = float(case["radius_a_m"])
    rb = float(case["radius_b_m"])
    impact_speed = float(case["impact_speed_kms"])

    # Construct parent velocities with the requested relative speed and zero CM.
    a = fr.Body(ma, ra, (impact_speed * mb / (ma + mb), 0.0, 0.0))
    b = fr.Body(mb, rb, (-impact_speed * ma / (ma + mb), 0.0, 0.0))
    target, projectile = (a, b) if a.mass_kg >= b.mass_kg else (b, a)
    v_rel = float(np.linalg.norm(
        np.asarray(target.velocity_kms, dtype=float)
        - np.asarray(projectile.velocity_kms, dtype=float)
    ))
    total_mass = float(target.mass_kg + projectile.mass_kg)

    _energy_j, emr_jg, catastrophic = fr.collision_energetics(
        target.mass_kg, projectile.mass_kg, v_rel
    )
    mass_involved_kg = float(fr.mass_involved(
        target.mass_kg, projectile.mass_kg, v_rel, catastrophic
    ))
    budget_kg = (
        total_mass
        if catastrophic
        else min(mass_involved_kg, float(target.mass_kg))
    )
    n_expected = float(fr.expected_fragment_count(mass_involved_kg, l_min_m))
    n_candidates = int(round(n_expected))
    l_max_m = 2.0 * max(float(target.radius_m), float(projectile.radius_m))

    if n_candidates == 0 or l_max_m <= l_min_m:
        return {
            "seed": seed,
            "catastrophic": bool(catastrophic),
            "emr_jg": float(emr_jg),
            "mass_involved_kg": mass_involved_kg,
            "budget_kg": budget_kg,
            "n_expected": n_expected,
            "n_candidates": n_candidates,
            "l_max_m": l_max_m,
            "raw_candidate_mass_kg": 0.0,
            "retained_count": 0,
            "dropped_count": 0,
            "retained_mass_kg": 0.0,
            "dropped_candidate_mass_kg": 0.0,
            "remnant_residual_mass_kg": total_mass,
            "raw_mass_over_budget": False,
            "candidate_count_lc_gt_1m": 0,
            "candidate_mass_lc_gt_1m_kg": 0.0,
            "dropped_count_lc_gt_1m": 0,
            "dropped_lc_median_m": None,
            "dropped_am_median_m2_per_kg": None,
            "dropped_fragment_mass_median_kg": None,
            "mass_closure_error_kg": 0.0,
        }

    rng = np.random.default_rng(seed)
    lc = fr.sample_lengths(n_candidates, l_min_m, l_max_m, rng)
    chi = fr.sample_log_area_to_mass(lc, rng)
    area = fr.average_cross_section_area_m2(lc)
    mass = area / (10.0 ** chi)

    # Reproduce the exact production selection rule in fragmentation.py.
    order = np.argsort(mass)
    keep_indices = order[np.cumsum(mass[order]) <= budget_kg]
    keep_mask = np.zeros(n_candidates, dtype=bool)
    keep_mask[keep_indices] = True
    dropped_mask = ~keep_mask

    kept_mass = mass[keep_mask]
    dropped_mass = mass[dropped_mask]
    dropped_lc = lc[dropped_mask]
    dropped_am = 10.0 ** chi[dropped_mask]
    gt_1m = lc > 1.0

    retained_mass_kg = float(np.sum(kept_mass))
    dropped_candidate_mass_kg = float(np.sum(dropped_mass))
    remnant_residual_mass_kg = total_mass - retained_mass_kg

    return {
        "seed": seed,
        "catastrophic": bool(catastrophic),
        "emr_jg": float(emr_jg),
        "mass_involved_kg": mass_involved_kg,
        "budget_kg": budget_kg,
        "n_expected": n_expected,
        "n_candidates": n_candidates,
        "l_max_m": l_max_m,
        "raw_candidate_mass_kg": float(np.sum(mass)),
        "retained_count": int(np.count_nonzero(keep_mask)),
        "dropped_count": int(np.count_nonzero(dropped_mask)),
        "retained_mass_kg": retained_mass_kg,
        "dropped_candidate_mass_kg": dropped_candidate_mass_kg,
        "remnant_residual_mass_kg": remnant_residual_mass_kg,
        "raw_mass_over_budget": bool(np.sum(mass) > budget_kg),
        "candidate_count_lc_gt_1m": int(np.count_nonzero(gt_1m)),
        "candidate_mass_lc_gt_1m_kg": float(np.sum(mass[gt_1m])),
        "dropped_count_lc_gt_1m": int(np.count_nonzero(dropped_lc > 1.0)),
        "dropped_lc_median_m": (
            float(np.median(dropped_lc)) if len(dropped_lc) else None
        ),
        "dropped_am_median_m2_per_kg": (
            float(np.median(dropped_am)) if len(dropped_am) else None
        ),
        "dropped_fragment_mass_median_kg": (
            float(np.median(dropped_mass)) if len(dropped_mass) else None
        ),
        "mass_closure_error_kg": float(
            retained_mass_kg + remnant_residual_mass_kg - total_mass
        ),
    }


def audit_case(case: dict, seeds: int, seed_start: int, l_min_m: float) -> dict:
    rows = [
        _one_seed(case, seed, l_min_m)
        for seed in range(seed_start, seed_start + seeds)
    ]

    numeric_keys = (
        "n_candidates",
        "raw_candidate_mass_kg",
        "retained_count",
        "dropped_count",
        "retained_mass_kg",
        "dropped_candidate_mass_kg",
        "remnant_residual_mass_kg",
        "candidate_count_lc_gt_1m",
        "candidate_mass_lc_gt_1m_kg",
        "dropped_count_lc_gt_1m",
        "dropped_lc_median_m",
        "dropped_am_median_m2_per_kg",
        "dropped_fragment_mass_median_kg",
        "mass_closure_error_kg",
    )
    summary = {
        key: _summary([row[key] for row in rows if row[key] is not None])
        for key in numeric_keys
    }

    budgets = [row["budget_kg"] for row in rows]
    raw_masses = [row["raw_candidate_mass_kg"] for row in rows]
    summary["budget_kg"] = _summary(budgets)
    summary["raw_candidate_to_budget_ratio"] = _summary([
        raw / budget if budget > 0 else float("nan")
        for raw, budget in zip(raw_masses, budgets)
    ])
    summary["fraction_seeds_raw_mass_over_budget"] = float(np.mean([
        row["raw_mass_over_budget"] for row in rows
    ]))
    summary["fraction_of_raw_candidate_mass_removed"] = _summary([
        row["dropped_candidate_mass_kg"] / row["raw_candidate_mass_kg"]
        if row["raw_candidate_mass_kg"] > 0 else float("nan")
        for row in rows
    ])
    summary["fraction_candidates_with_lc_over_1m"] = _summary([
        row["candidate_count_lc_gt_1m"] / row["n_candidates"]
        if row["n_candidates"] > 0 else float("nan")
        for row in rows
    ])

    return {
        "case": case["case"],
        "inputs": case,
        "seeds": seeds,
        "seed_start": seed_start,
        "l_min_m": l_min_m,
        "l_max_m": rows[0]["l_max_m"] if rows else None,
        "catastrophic": rows[0]["catastrophic"] if rows else None,
        "emr_jg": rows[0]["emr_jg"] if rows else None,
        "expected_N_above_1m_from_power_law": float(
            fr.expected_fragment_count(rows[0]["mass_involved_kg"], 1.0)
        ) if rows else None,
        "current_algorithm_summary": summary,
    }


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Audit current NASA-SBM-inspired fragment mass-budget selection."
    )
    parser.add_argument("--seeds", type=int, default=500)
    parser.add_argument("--seed-start", type=int, default=0)
    parser.add_argument("--l-min-m", type=float, default=0.1)
    parser.add_argument(
        "--output",
        type=Path,
        default=ROOT / "results" / "f9_9_3_mass_budget_audit.json",
    )
    args = parser.parse_args()

    if args.seeds <= 0:
        parser.error("--seeds must be positive")
    if args.seed_start < 0:
        parser.error("--seed-start must be non-negative")
    if not np.isfinite(args.l_min_m) or args.l_min_m <= 0:
        parser.error("--l-min-m must be positive and finite")

    report = {
        "title": "F9.9.3.1 current fragment mass-budget audit",
        "scope": (
            "Diagnostic only. Reconstructs the candidate sampling and mass-sorting "
            "selection currently implemented in src/collision_physics/fragmentation.py. "
            "Does not modify the physics model, does not propagate orbits, and is not "
            "a complete NASA EVOLVE 4.0 implementation."
        ),
        "method": {
            "seed_start": args.seed_start,
            "seed_count_per_case": args.seeds,
            "l_min_m": args.l_min_m,
            "selection_rule": (
                "sort candidate fragments by mass ascending; retain the longest "
                "prefix whose cumulative mass does not exceed the budget"
            ),
            "remnant_interpretation": (
                "remnant_residual_mass_kg is computed as total parent mass minus "
                "retained tracked-fragment mass; it is an aggregate residual and "
                "does not identify the physical size/type of the untracked material"
            ),
            "large_fragment_diagnostic_threshold_m": 1.0,
        },
        "nasa_reference": {
            "document": "Proper Implementation of the 1998 NASA Breakup Model",
            "author": "P. Krisko",
            "publication": "Orbital Debris Quarterly News, Vol. 15, Issue 4, October 2011, page 5",
            "url": "https://www.orbitaldebris.jsc.nasa.gov/quarterly-news/pdfs/ODQNv15i4.pdf#page=5",
            "relevant_clarification": (
                "For catastrophic collisions, the power-law population is deposited "
                "up to the bin before 1 m and mass closure is achieved with several "
                "large fragments in the large-fragment bin. For non-catastrophic "
                "collisions, the ejecta population is deposited until the involved "
                "mass is reached and the final fragment is a single massive remnant."
            ),
        },
        "cases": [
            audit_case(case, args.seeds, args.seed_start, args.l_min_m)
            for case in CASES
        ],
    }

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps({
        "output": str(args.output),
        "cases": [
            {
                "case": case["case"],
                "raw_candidate_mass_kg_mean": case["current_algorithm_summary"]["raw_candidate_mass_kg"]["mean"],
                "budget_kg_mean": case["current_algorithm_summary"]["budget_kg"]["mean"],
                "dropped_count_mean": case["current_algorithm_summary"]["dropped_count"]["mean"],
                "dropped_candidate_mass_kg_mean": case["current_algorithm_summary"]["dropped_candidate_mass_kg"]["mean"],
                "fraction_seeds_raw_mass_over_budget": case["current_algorithm_summary"]["fraction_seeds_raw_mass_over_budget"],
                "dropped_lc_median_m_median": case["current_algorithm_summary"]["dropped_lc_median_m"]["median"],
            }
            for case in report["cases"]
        ],
    }, indent=2))


if __name__ == "__main__":
    main()
