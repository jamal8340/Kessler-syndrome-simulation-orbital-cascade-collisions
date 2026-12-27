"""Validation script for NASA Cube Method sensitivity and NASA SBM / Iridium-Cosmos audit.

Run with:
    uv run python -m kessler_sim.validation_cube_sbm

Outputs:
    results/validation_cube_sensitivity.json
    results/validation_sbm_iridium_audit.json
    results/figures/validation_cube_sensitivity.png
    results/figures/validation_sbm_iridium_audit.png
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from collision_physics import fragmentation as fr
from . import orbits, validation as val
from .cascade import CubeConfig, DAY, run_batch
from .catalogue import PROJECT_ROOT
from .scenario import load_scenario

RESULTS_DIR = PROJECT_ROOT / "results"
FIGURES_DIR = RESULTS_DIR / "figures"

SIM_COLOR = "#257de0"
ACCENT_COLOR = "#f47230"
GREEN_COLOR = "#2ca02c"
TEXT = "#1a1a1a"
TEXT_SECONDARY = "#5c5c5c"
GRID = "#e6e6e6"


def run_cube_sensitivity(horizon_days: float = 30.0, seeds: tuple[int, ...] = (1, 2, 3, 4, 5)) -> dict:
    """Compare Cube Method across cube sizes, step widths, probability models, grid modes and avoidance."""
    base_sim = load_scenario("catalogue")
    duration_s = horizon_days * DAY

    variants = [
        ("cube=5km, 1d, random, lin",   dict(cube_km=5.0,  step_s=DAY,     grid="random", probability="linear",  active_pair_avoidance=0.0)),
        ("cube=10km, 1d, random, lin",  dict(cube_km=10.0, step_s=DAY,     grid="random", probability="linear",  active_pair_avoidance=0.0)),
        ("cube=20km, 1d, random, lin",  dict(cube_km=20.0, step_s=DAY,     grid="random", probability="linear",  active_pair_avoidance=0.0)),
        ("cube=10km, 6h, random, lin",  dict(cube_km=10.0, step_s=21600.0, grid="random", probability="linear",  active_pair_avoidance=0.0)),
        ("cube=10km, 5d, random, lin",  dict(cube_km=10.0, step_s=5*DAY,   grid="random", probability="linear",  active_pair_avoidance=0.0)),
        ("cube=10km, 1d, random, pois", dict(cube_km=10.0, step_s=DAY,     grid="random", probability="poisson", active_pair_avoidance=0.0)),
        ("cube=10km, 1d, fixed, lin",   dict(cube_km=10.0, step_s=DAY,     grid="fixed",  probability="linear",  active_pair_avoidance=0.0)),
        ("cube=10km, 1d, avoid=0.9",    dict(cube_km=10.0, step_s=DAY,     grid="random", probability="linear",  active_pair_avoidance=0.9)),
    ]

    summary_rows = []
    for label, kw in variants:
        runs = []
        for seed in seeds:
            # Fresh copy of catalogue via load_scenario is cheap (~0.2s) and guarantees zero state leakage
            sim = load_scenario("catalogue")
            sim.enable_drag()
            cfg = CubeConfig(seed=seed, **kw)
            rep = run_batch(sim, cfg, duration_s, record_every_days=horizon_days, progress_every_days=0)
            runs.append({
                "seed": seed,
                "expected_intensity": float(rep["expected_intensity"]),
                "expected_collisions": float(rep["expected_collisions"]),
                "secondary_collisions": int(rep["secondary_collisions"]),
                "saturated_pairs": int(rep["saturated_pairs"]),
                "conflict_rejections": int(rep["conflict_rejections"]),
                "candidate_pairs": int(rep["candidate_pairs"]),
                "runtime_s": float(rep["elapsed_s"]),
            })

        intensities = [r["expected_intensity"] for r in runs]
        annualized = [x * (365.25 / horizon_days) for x in intensities]
        summary_rows.append({
            "label": label,
            "config": kw,
            "seeds": list(seeds),
            "expected_intensity_mean": float(np.mean(intensities)),
            "expected_intensity_std": float(np.std(intensities)),
            "annualized_rate_mean": float(np.mean(annualized)),
            "annualized_rate_std": float(np.std(annualized)),
            "total_observed_collisions": int(sum(r["secondary_collisions"] for r in runs)),
            "total_saturated_pairs": int(sum(r["saturated_pairs"] for r in runs)),
            "mean_candidate_pairs": float(np.mean([r["candidate_pairs"] for r in runs])),
            "mean_runtime_s": float(np.mean([r["runtime_s"] for r in runs])),
            "runs": runs,
        })

    del base_sim
    return {
        "horizon_days": horizon_days,
        "n_seeds": len(seeds),
        "variants": summary_rows,
    }


def run_sbm_iridium_audit(seeds: tuple[int, ...] = tuple(range(2009, 2029))) -> dict:
    """Multi-seed SBM audit on Iridium 33 x Cosmos 2251 + comparison with NASA 2009 literature and 2026 TLE."""
    # Reference TLE data (2026, ~17 years post-collision)
    tle_summary, _ = val.compare(scenario="iridium_cosmos_2009")

    # Multi-seed ensemble on the exact Iridium-Cosmos scenario parameters
    cosmos = fr.Body(900.0, 1.5, (7.0, 0.0, 0.0))
    iridium = fr.Body(560.0, 1.2, (-3.0, 8.9, 0.0))

    n_frag_raw, n_in_orbit, n_reentered, n_escaped = [], [], [], []
    n_iridium_list, n_cosmos_list = [], []
    dv_medians, dv_p95s, dv_maxs = [], [], []
    dv_above_1kms_frac, dv_above_20kms_count = [], 0
    all_dv_kms = []

    for seed in seeds:
        # Raw SBM
        res = fr.simulate_collision(cosmos, iridium, l_min_m=0.1, seed=seed)
        dv = np.linalg.norm(res.velocity_kms - res.v_cm_kms, axis=1)
        n_frag_raw.append(res.n_fragments)
        dv_medians.append(float(np.median(dv)))
        dv_p95s.append(float(np.percentile(dv, 95)))
        dv_maxs.append(float(np.max(dv)))
        dv_above_1kms_frac.append(float(np.mean(dv > 1.0)))
        if np.any(dv > 20.0):
            dv_above_20kms_count += 1
        all_dv_kms.append(dv)

        # Full orbital scenario with per-parent split & re-entry filter
        from .breakup import BreakupConfig, BreakupParams
        from .engine import Simulation
        from .scenario import _elements_from_spec, resolve
        from .state import ObjectTable
        spec = json.loads(resolve("iridium_cosmos_2009").read_text(encoding="utf-8"))
        table = ObjectTable()
        for obj in spec["objects"]:
            table.add([obj["id"]], names=obj["name"], category=obj["category"],
                      mass_kg=obj["mass_kg"], radius_m=obj["radius_m"],
                      elements=_elements_from_spec(obj), t_ref=float(obj["t_ref_s"]))
        sim = Simulation(table, 0.0, BreakupConfig(seed=seed))
        ev = sim.trigger_breakup(24946, 22675, 600.0, BreakupParams(seed=seed))
        n_in_orbit.append(ev.n_fragments)
        n_reentered.append(ev.reentered_count)
        n_escaped.append(ev.escaped_count)
        n_iridium_list.append(int(np.sum(ev.fragment_origin_ids == 24946)))
        n_cosmos_list.append(int(np.sum(ev.fragment_origin_ids == 22675)))

    all_dv = np.concatenate(all_dv_kms)

    return {
        "n_seeds": len(seeds),
        "scenario_params": {
            "altitude_km": 789.0,
            "v_rel_kms": 11.7,
            "mass_iridium_kg": 560.0,
            "mass_cosmos_kg": 900.0,
            "l_min_m": 0.10,
        },
        "nasa_literature_2009": {
            "altitude_km": 789.0,
            "v_rel_kms": 11.7,
            "mass_iridium_kg": 560.0,
            "mass_cosmos_kg": 950.0,
            "catalogued_fragments_ge_10cm_total_range": [1800, 2296],
            "catalogued_iridium_approx": 628,
            "catalogued_cosmos_approx": 1668,
            "source": "NASA Orbital Debris Quarterly News (2009-2010) / Kelso (2009)",
        },
        "real_tle_2026": {
            "iridium_count": tle_summary["parents"]["IRIDIUM 33"]["real"]["count"],
            "cosmos_count": tle_summary["parents"]["COSMOS 2251"]["real"]["count"],
            "iridium_inc_mean_deg": tle_summary["parents"]["IRIDIUM 33"]["real"]["inclination_mean_deg"],
            "cosmos_inc_mean_deg": tle_summary["parents"]["COSMOS 2251"]["real"]["inclination_mean_deg"],
            "iridium_apogee_above_1500_frac": tle_summary["parents"]["IRIDIUM 33"]["real"]["apogee_above_1500km_fraction"],
            "cosmos_apogee_above_1500_frac": tle_summary["parents"]["COSMOS 2251"]["real"]["apogee_above_1500km_fraction"],
        },
        "simulated_ensemble": {
            "sbm_formula_n_expected": int(round(fr.expected_fragment_count(1460.0, 0.1))),
            "sbm_raw_kept_mean": float(np.mean(n_frag_raw)),
            "sbm_raw_kept_std": float(np.std(n_frag_raw)),
            "in_orbit_total_mean": float(np.mean(n_in_orbit)),
            "in_orbit_total_std": float(np.std(n_in_orbit)),
            "in_orbit_iridium_mean": float(np.mean(n_iridium_list)),
            "in_orbit_cosmos_mean": float(np.mean(n_cosmos_list)),
            "reentered_immediately_mean": float(np.mean(n_reentered)),
            "escaped_immediately_mean": float(np.mean(n_escaped)),
            "dv_median_kms_mean": float(np.mean(dv_medians)),
            "dv_p95_kms_mean": float(np.mean(dv_p95s)),
            "dv_max_kms_overall": float(np.max(dv_maxs)),
            "dv_above_1kms_fraction": float(np.mean(dv_above_1kms_frac)),
            "seeds_with_dv_above_20kms": int(dv_above_20kms_count),
            "pooled_dv_p50_kms": float(np.percentile(all_dv, 50)),
            "pooled_dv_p95_kms": float(np.percentile(all_dv, 95)),
            "pooled_dv_p99_kms": float(np.percentile(all_dv, 99)),
        },
        "_pooled_dv_kms": all_dv,
    }


def _style(ax):
    ax.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(TEXT_SECONDARY)
    ax.tick_params(colors=TEXT_SECONDARY, labelsize=9)


def plot_cube_sensitivity(data: dict, path: Path):
    import matplotlib.pyplot as plt

    variants = data["variants"]
    labels = [v["label"] for v in variants]
    means = [v["annualized_rate_mean"] for v in variants]
    stds = [v["annualized_rate_std"] for v in variants]
    y = np.arange(len(labels))

    fig, ax = plt.subplots(figsize=(10, 4.8))
    colors = [ACCENT_COLOR if "avoid=0.9" in lbl else SIM_COLOR for lbl in labels]
    ax.barh(y, means, xerr=stds, color=colors, alpha=0.85, capsize=4, edgecolor="white")
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.invert_yaxis()
    ax.set_xlabel("Annualized expected collision rate λ [collisions / year]")
    ax.set_title(f"NASA Cube Method sensitivity ({data['horizon_days']:.0f}-day horizon, {data['n_seeds']} seeds)", loc="left")
    _style(ax)
    fig.tight_layout()
    fig.savefig(path, dpi=150, facecolor="white")
    plt.close(fig)


def plot_sbm_audit(audit: dict, path: Path):
    import matplotlib.pyplot as plt

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.5))

    # Left: Fragment counts comparison (Iridium vs Cosmos)
    categories = ["Simulated\n(t = 0, 20-seed mean)", "NASA literature\n(2009 catalogued)", "CelesTrak TLE\n(2026, +17 yr drag)"]
    iridium_vals = [
        audit["simulated_ensemble"]["in_orbit_iridium_mean"],
        audit["nasa_literature_2009"]["catalogued_iridium_approx"],
        audit["real_tle_2026"]["iridium_count"],
    ]
    cosmos_vals = [
        audit["simulated_ensemble"]["in_orbit_cosmos_mean"],
        audit["nasa_literature_2009"]["catalogued_cosmos_approx"],
        audit["real_tle_2026"]["cosmos_count"],
    ]
    x = np.arange(len(categories))
    w = 0.35
    ax1.bar(x - w / 2, iridium_vals, w, label="Iridium 33", color=SIM_COLOR, alpha=0.9)
    ax1.bar(x + w / 2, cosmos_vals, w, label="Cosmos 2251", color=ACCENT_COLOR, alpha=0.9)
    ax1.set_xticks(x)
    ax1.set_xticklabels(categories, fontsize=9)
    ax1.set_ylabel("Tracked fragments (≥ 10 cm)")
    ax1.set_title("Iridium 33 × Cosmos 2251: fragment counts", loc="left")
    ax1.legend(frameon=False)
    _style(ax1)

    # Right: Pooled log10(dv) distribution
    dv_ms = audit["_pooled_dv_kms"] * 1000.0
    log_dv = np.log10(np.maximum(dv_ms, 1e-3))
    ax2.hist(log_dv, bins=60, density=True, color=SIM_COLOR, alpha=0.75, edgecolor="white", linewidth=0.4)
    ax2.axvline(np.log10(1000.0), color=ACCENT_COLOR, linestyle="--", linewidth=1.6, label="1 km/s (high-apogee tail)")
    ax2.axvline(np.log10(11200.0), color="#d62728", linestyle=":", linewidth=1.6, label="11.2 km/s (Earth escape)")
    ax2.set_xlabel("log10(Δv [m/s])")
    ax2.set_ylabel("Density")
    ax2.set_title(f"NASA SBM Δv distribution ({audit['n_seeds']} seeds pooled)", loc="left")
    ax2.legend(frameon=False, fontsize=8.5)
    _style(ax2)

    fig.tight_layout()
    fig.savefig(path, dpi=150, facecolor="white")
    plt.close(fig)


def main():
    import matplotlib
    matplotlib.use("Agg")

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    cube_data = run_cube_sensitivity(horizon_days=30.0, seeds=(1, 2, 3, 4, 5))
    sbm_audit = run_sbm_iridium_audit(seeds=tuple(range(2009, 2029)))

    plot_cube_sensitivity(cube_data, FIGURES_DIR / "validation_cube_sensitivity.png")
    plot_sbm_audit(sbm_audit, FIGURES_DIR / "validation_sbm_iridium_audit.png")

    sbm_json = {k: v for k, v in sbm_audit.items() if not k.startswith("_")}
    (RESULTS_DIR / "validation_cube_sensitivity.json").write_text(json.dumps(cube_data, indent=2), encoding="utf-8")
    (RESULTS_DIR / "validation_sbm_iridium_audit.json").write_text(json.dumps(sbm_json, indent=2), encoding="utf-8")

    print("=== Cube Method Sensitivity (30 days, 5 seeds) ===")
    for v in cube_data["variants"]:
        print(f"  {v['label']:30s} | rate={v['annualized_rate_mean']:.3f} ± {v['annualized_rate_std']:.3f} /yr | "
              f"obs={v['total_observed_collisions']} | sat={v['total_saturated_pairs']} | t={v['mean_runtime_s']:.2f}s")

    ens = sbm_json["simulated_ensemble"]
    print("\n=== SBM / Iridium-Cosmos Audit (20 seeds) ===")
    print(f"  Formula N(>=10cm): {ens['sbm_formula_n_expected']} | Raw kept: {ens['sbm_raw_kept_mean']:.1f} ± {ens['sbm_raw_kept_std']:.1f}")
    print(f"  In-orbit total: {ens['in_orbit_total_mean']:.1f} ± {ens['in_orbit_total_std']:.1f} "
          f"(Iridium: {ens['in_orbit_iridium_mean']:.1f}, Cosmos: {ens['in_orbit_cosmos_mean']:.1f})")
    print(f"  Reentered: {ens['reentered_immediately_mean']:.1f} | Escaped: {ens['escaped_immediately_mean']:.2f}")
    print(f"  dv median={ens['pooled_dv_p50_kms']*1000:.1f} m/s, p95={ens['pooled_dv_p95_kms']*1000:.1f} m/s, "
          f"p99={ens['pooled_dv_p99_kms']*1000:.1f} m/s, max={ens['dv_max_kms_overall']:.2f} km/s "
          f"(>1 km/s: {ens['dv_above_1kms_fraction']*100:.2f}%, seeds >20 km/s: {ens['seeds_with_dv_above_20kms']}/{sbm_json['n_seeds']})")


if __name__ == "__main__":
    main()
