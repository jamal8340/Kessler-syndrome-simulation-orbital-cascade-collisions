#!/usr/bin/env python3
"""Paired Monte Carlo comparison of the pre-F9.9.1 and NASA SBM area laws.

This is an analysis tool only: it does not edit project source files. It runs the
same masses, impact speeds, and RNG seeds under both area-to-size conversions.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from collision_physics import fragmentation as fr  # noqa: E402


def _old_area(lc_m):
    lc = np.asarray(lc_m, dtype=float)
    area = 0.540424 * lc**2
    return float(area) if area.ndim == 0 else area


def _quantiles(values: np.ndarray) -> dict[str, float | None]:
    if values.size == 0:
        return {"p50": None, "p90": None, "p95": None, "p99": None, "max": None}
    q = np.quantile(values, [0.50, 0.90, 0.95, 0.99])
    return {
        "p50": float(q[0]), "p90": float(q[1]), "p95": float(q[2]),
        "p99": float(q[3]), "max": float(np.max(values)),
    }


def _run_case(mass_a: float, mass_b: float, radius_a: float, radius_b: float,
              impact_speed_kms: float, seed: int, area_fn):
    # Put the two-body centre of mass at rest. The intrinsic breakup model only
    # depends on relative speed; this avoids introducing an arbitrary bulk frame.
    total = mass_a + mass_b
    va = mass_b / total * impact_speed_kms
    vb = -mass_a / total * impact_speed_kms
    a = fr.Body(mass_a, radius_a, (va, 0.0, 0.0))
    b = fr.Body(mass_b, radius_b, (vb, 0.0, 0.0))

    fr.average_cross_section_area_m2 = area_fn
    result = fr.simulate_collision(a, b, l_min_m=0.1, seed=seed)

    dv_mps = np.linalg.norm(result.velocity_kms - result.v_cm_kms, axis=1) * 1000.0
    momentum_residual = float(np.linalg.norm(
        np.sum(result.mass_kg[:, None] * (result.velocity_kms - result.v_cm_kms), axis=0)
    ))
    total_mass = mass_a + mass_b
    mass_reconstructed = float(result.mass_kg.sum() + result.remnant_mass_kg)
    cap = result.dv_cap_kms
    cap_violation = bool(cap is not None and result.dv_max_after_cap_kms > cap + 1e-12)

    return {
        "n_expected": int(result.n_expected),
        "n_fragments": int(result.n_fragments),
        "fragment_mass_sum_kg": float(result.mass_kg.sum()),
        "remnant_mass_kg": float(result.remnant_mass_kg),
        "fragment_mass_fraction_total": float(result.mass_kg.sum() / total_mass),
        "mass_budget_fill_fraction": float(result.mass_kg.sum() / result.mass_budget_kg)
            if result.mass_budget_kg > 0 else None,
        "mass_conservation_abs_error_kg": abs(mass_reconstructed - total_mass),
        "lc_m": _quantiles(result.lc_m),
        "am_m2_per_kg": _quantiles(result.am_m2_per_kg),
        "fragment_mass_kg": _quantiles(result.mass_kg),
        "delta_v_mps": _quantiles(dv_mps),
        "dv_energy_fraction": float(result.dv_kinetic_fraction),
        "dv_energy_scale": float(result.dv_energy_scale),
        "dv_cap_kms": float(cap) if cap is not None else None,
        "dv_cap_applied": bool(result.dv_cap_applied),
        "dv_cap_violation": cap_violation,
        "momentum_residual_kg_kms": momentum_residual,
    }


def _aggregate(rows: list[dict], key: str) -> dict:
    values = np.asarray([row[key] for row in rows], dtype=float)
    return {
        "mean": float(np.mean(values)),
        "std_between_seeds": float(np.std(values, ddof=1)) if len(values) > 1 else 0.0,
        "p05": float(np.quantile(values, 0.05)),
        "median": float(np.median(values)),
        "p95": float(np.quantile(values, 0.95)),
    }


def _compare_case(name: str, spec: dict, seeds: list[int], new_area_fn) -> dict:
    old_rows, new_rows = [], []
    for seed in seeds:
        old_rows.append(_run_case(*spec.values(), seed, _old_area))
        new_rows.append(_run_case(*spec.values(), seed, new_area_fn))

    scalar_keys = [
        "n_fragments", "fragment_mass_sum_kg", "remnant_mass_kg",
        "fragment_mass_fraction_total", "mass_budget_fill_fraction",
        "mass_conservation_abs_error_kg", "dv_energy_fraction", "dv_energy_scale",
        "momentum_residual_kg_kms",
    ]
    comparison = {}
    for key in scalar_keys:
        old = _aggregate(old_rows, key)
        new = _aggregate(new_rows, key)
        old_mean = old["mean"]
        new_mean = new["mean"]
        paired_delta = np.asarray(
            [new_row[key] - old_row[key] for old_row, new_row in zip(old_rows, new_rows)],
            dtype=float,
        )
        delta_mean = float(np.mean(paired_delta))
        delta_se = float(np.std(paired_delta, ddof=1) / math.sqrt(len(paired_delta)))
        comparison[key] = {
            "old_mean": old_mean,
            "new_mean": new_mean,
            "mean_absolute_change": new_mean - old_mean,
            "mean_percent_change": ((new_mean / old_mean) - 1.0) * 100.0 if old_mean else None,
            "paired_seed_delta": {
                "mean": delta_mean,
                "std": float(np.std(paired_delta, ddof=1)),
                "ci95_normal_approx": [delta_mean - 1.96 * delta_se, delta_mean + 1.96 * delta_se],
                "positive_seed_fraction": float(np.mean(paired_delta > 0.0)),
                "zero_seed_fraction": float(np.mean(paired_delta == 0.0)),
            },
            "old_seed_distribution": old,
            "new_seed_distribution": new,
        }

    # Pool fragment-level values for distribution-level comparisons.
    distribution_keys = ["lc_m", "am_m2_per_kg", "fragment_mass_kg", "delta_v_mps"]
    pooled = {}
    for key in distribution_keys:
        pooled[key] = {}
        for model, rows in (("old", old_rows), ("new", new_rows)):
            vals = []
            for row in rows:
                # Quantiles are kept per run below; pooled quantiles are reconstructed
                # by rerunning each seed in a second pass would be wasteful. Instead,
                # report the distribution of each seed's p50/p95/p99 quantiles.
                vals.append(row[key])
            pooled[key][model] = {
                q: _aggregate([{"v": x[q]} for x in vals], "v")
                for q in ("p50", "p95", "p99", "max")
                if vals[0][q] is not None
            }

    return {
        "case": name,
        "inputs": spec,
        "seeds": len(seeds),
        "same_seed_pairing": True,
        "metrics": comparison,
        "per_seed_fragment_distribution_quantiles": pooled,
        "cap_applied_seed_count": {
            "old": int(sum(row["dv_cap_applied"] for row in old_rows)),
            "new": int(sum(row["dv_cap_applied"] for row in new_rows)),
        },
        "cap_violation_seed_count": {
            "old": int(sum(row["dv_cap_violation"] for row in old_rows)),
            "new": int(sum(row["dv_cap_violation"] for row in new_rows)),
        },
        "max_mass_conservation_abs_error_kg": {
            "old": max(row["mass_conservation_abs_error_kg"] for row in old_rows),
            "new": max(row["mass_conservation_abs_error_kg"] for row in new_rows),
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seeds", type=int, default=500, help="number of paired seeds per event (default: 500)")
    parser.add_argument("--seed-start", type=int, default=0)
    parser.add_argument("--output", default="results/f9_9_1_area_law_comparison.json")
    args = parser.parse_args()

    if args.seeds < 2:
        parser.error("--seeds must be at least 2")
    if not hasattr(fr, "average_cross_section_area_m2"):
        raise SystemExit("F9.9.1 is not installed: average_cross_section_area_m2() is missing")

    new_area_fn = fr.average_cross_section_area_m2
    seeds = list(range(args.seed_start, args.seed_start + args.seeds))
    cases = {
        "iridium_33_x_cosmos_2251": {
            "mass_a": 900.0, "mass_b": 560.0,
            "radius_a": 1.5, "radius_b": 1.2,
            "impact_speed_kms": 11.7,
        },
        "fengyun_1c_x_asat": {
            "mass_a": 880.0, "mass_b": 600.0,
            "radius_a": 1.5, "radius_b": 0.5,
            "impact_speed_kms": 8.07,
        },
    }

    # Verify that the two formulae match at the NASA transition to the documented
    # tolerance, and report the size-dependent area change at representative Lc.
    transition = fr.LC_AREA_TRANSITION_M
    area_check = {
        "transition_m": float(transition),
        "relative_jump_at_transition": float(
            (new_area_fn(transition) / _old_area(transition)) - 1.0
        ),
        "new_vs_old_area_percent": {
            str(lc): float((new_area_fn(lc) / _old_area(lc) - 1.0) * 100.0)
            for lc in (0.1, 0.5, 1.0, 2.0, 3.0)
        },
    }

    report = {
        "title": "F9.9.1 paired old-vs-NASA area-law Monte Carlo comparison",
        "area_law_check": area_check,
        "method": {
            "paired_seed_design": True,
            "seed_start": args.seed_start,
            "seed_count_per_case": args.seeds,
            "l_min_m": 0.1,
            "old_law": "A=0.540424*Lc^2 for all Lc",
            "new_law": "NASA SBM 1998 Rev: piecewise at Lc=0.00167 m",
            "scope": "intrinsic fragmentation model; not orbital propagation or full historical replay",
            "cm_frame": "parent velocities are mass-weighted to make initial CM velocity zero",
        },
        "cases": [],
    }

    for name, spec in cases.items():
        print(f"Running {name}: {args.seeds} paired seeds ...", flush=True)
        report["cases"].append(_compare_case(name, spec, seeds, new_area_fn))

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2), encoding="utf-8")

    print("\nAREA LAW CHECK")
    print(json.dumps(area_check, indent=2))
    for case in report["cases"]:
        print(f"\n{case['case']} ({case['seeds']} paired seeds)")
        for key in ("n_fragments", "fragment_mass_sum_kg", "remnant_mass_kg",
                    "fragment_mass_fraction_total", "dv_energy_fraction"):
            item = case["metrics"][key]
            pct = item["mean_percent_change"]
            pct_text = "n/a" if pct is None else f"{pct:+.3f}%"
            print(f"  {key}: old={item['old_mean']:.8g}, new={item['new_mean']:.8g}, change={pct_text}")
        print(f"  cap applied seeds: {case['cap_applied_seed_count']}")
        print(f"  cap violations: {case['cap_violation_seed_count']}")
        print(f"  max mass closure error [kg]: {case['max_mass_conservation_abs_error_kg']}")
    print(f"\nJSON report written to: {output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
