"""Series of cascade runs (seeds x parameter grid): one table of results and standard plots.

    uv run python -m kessler_sim.ensemble --experiment e2 --seeds 1-10 --workers 4
    uv run python -m kessler_sim.ensemble --name test --seeds 1-3 --vary failure-rate=0,0.2 --years 2

Each run is one kessler_sim.cascade simulation. Options that are not the runner's own (above:
--years) go to every run unchanged. --vary NAME=V1,V2,... runs every value of a cascade option
(several --vary: every combination; value "none" = option not given, on/off for switches).
Each combination is repeated for every seed of --seeds; the seed drives all random draws of
a run (collisions, breakups, failures and, with --initial-impact, the initial breakup).

Output folder (default results/experiments/<name>):
    runs/<run>.json.gz   full report of each run, kept: an interrupted series continues where
                         it stopped (--force recomputes)
    runs.csv             one row per run
    summary.csv          one row per parameter combination: mean, 95% CI, min, max over seeds
    timeseries.csv       the averaged curves behind the plots
    plots/*.png
Runs from several computers can be merged: copy their runs/ files into one folder and call
the runner with --report-only.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import os
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import cascade

DAY = 86400.0
YEAR = 365.25 * DAY
RESULTS = Path(__file__).resolve().parents[2] / "results" / "experiments"

# The reference settings of the experiments (plan: 10 years, fragments from 10 cm, the
# default of the breakup model). The time-varying nominal solar cycle replaces the static
# atmosphere. Avoidance, cube size etc. stay at the cascade defaults (being calibrated).
REFERENCE_ARGS = ("--years", "10", "--solar-cycle", "nominal")
EXPERIMENTS = {
    "e1": dict(title="E1: reference", args=REFERENCE_ARGS, vary=()),
    "e2": dict(title="E2: collision avoidance", args=REFERENCE_ARGS,
               vary=(("active-pair-avoidance", ("0", "0.5", "0.9", "0.99", "0.999")),)),
    "e3": dict(title="E3: satellite failure rate (per year)", args=REFERENCE_ARGS,
               vary=(("failure-rate", ("0", "0.01", "0.05", "0.2", "1")),)),
    "e4": dict(title="E4: solar activity", args=("--years", "10"),
               vary=(("solar-cycle", ("low", "nominal", "high")),)),
    "e5": dict(title="E5: synthetic collision", args=REFERENCE_ARGS + ("--initial-impact",),
               vary=(("impact-altitude-km", ("500", "700", "800", "1000")),
                     ("impact-mass-a-kg", ("1000", "9000")))),
}
# Options of a single run that make no sense in a series (seeds come from --seeds).
_RESERVED = {"seed", "output", "replay", "rate", "speed", "port", "play", "pause-at-events"}
_ON, _OFF = {"on", "true", "yes", "1"}, {"off", "false", "no", "0"}


@dataclass(frozen=True)
class Job:
    run_id: str
    label: str
    combo: tuple          # ((option, value), ...) of the varied options
    seed: int
    argv: tuple           # complete kessler_sim.cascade arguments


# -- building the series ------------------------------------------------------------------

def parse_seeds(spec: str) -> list[int]:
    """'1-10', '1,4,7' or '1-3,8' -> sorted unique seeds."""
    seeds = set()
    for part in spec.split(","):
        part = part.strip()
        m = re.fullmatch(r"(\d+)(?:-(\d+))?", part)
        if not m:
            raise ValueError(f"invalid seed list {spec!r} (use e.g. 1-10 or 1,4,7)")
        lo, hi = int(m.group(1)), int(m.group(2) or m.group(1))
        if hi < lo:
            raise ValueError(f"invalid seed range {part!r}")
        seeds.update(range(lo, hi + 1))
    return sorted(seeds)


def _cascade_options():
    """Option name (without dashes) -> True for switches, False for options with a value."""
    result = {}
    for action in cascade.build_parser()._actions:
        for opt in action.option_strings:
            if opt.startswith("--"):
                result[opt[2:]] = action.nargs == 0
    return result


def parse_vary(specs) -> list[tuple[str, tuple[str, ...]]]:
    options = _cascade_options()
    result = []
    for spec in specs:
        name, sep, values = spec.partition("=")
        name = name.strip().lstrip("-")
        values = tuple(v.strip() for v in values.split(",") if v.strip())
        if not sep or not values:
            raise ValueError(f"--vary {spec!r}: use NAME=V1,V2,...")
        if name not in options or name in _RESERVED or name == "help":
            raise ValueError(f"--vary {name}: not an option of a single run that can be varied")
        if any(name == other for other, _ in result):
            raise ValueError(f"--vary {name} given twice")
        if options[name] and any(v.lower() not in _ON | _OFF for v in values):
            raise ValueError(f"--vary {name}: a switch takes on/off")
        if len(set(values)) != len(values):
            raise ValueError(f"--vary {name}: repeated value")
        result.append((name, values))
    return result


def _option_args(name, value, switch):
    if switch:
        return [f"--{name}"] if value.lower() in _ON else []
    return [] if value.lower() == "none" else [f"--{name}", value]


def _given(args, name):
    return any(a == f"--{name}" or a.startswith(f"--{name}=") for a in args)


def _safe(text):
    return re.sub(r"[^A-Za-z0-9._=-]+", "_", text)


def build_jobs(base_args, vary, seeds) -> list[Job]:
    """All runs of the series, in a stable order; ValueError for invalid options."""
    import itertools

    options = _cascade_options()
    for name in _RESERVED:
        if _given(base_args, name):
            raise ValueError(f"--{name} cannot be used in a series (seeds: --seeds)")
    for name, _ in vary:
        if _given(base_args, name):
            raise ValueError(f"--{name} is both varied and fixed")
    base = list(base_args)
    if not _given(base, "progress-every-days"):
        base += ["--progress-every-days", "0"]
    parser = cascade.build_parser()
    jobs = []
    for values in itertools.product(*[vals for _, vals in vary]):
        combo = tuple((name, value) for (name, _), value in zip(vary, values))
        varied = [a for name, value in combo for a in _option_args(name, value, options[name])]
        label = ", ".join(f"{name}={value}" for name, value in combo) or "reference"
        for seed in seeds:
            argv = base + varied + ["--seed", str(seed)]
            if _given(argv, "initial-impact") and not _given(base_args, "impact-seed") \
                    and not any(name == "impact-seed" for name, _ in vary):
                argv += ["--impact-seed", str(seed)]
            parsed = parser.parse_args(argv)     # SystemExit for an unknown option
            cascade.check_args(parsed)
            run_id = _safe("__".join(f"{name}={value}" for name, value in combo) or "reference")
            jobs.append(Job(f"{run_id}__seed{seed:03d}", label, combo, seed, tuple(argv)))
    return jobs


# -- running ------------------------------------------------------------------------------

def _write_json_gz(path: Path, data):
    tmp = path.with_name(path.name + ".tmp")
    with gzip.open(tmp, "wt", encoding="utf-8") as f:
        json.dump(data, f, allow_nan=False, separators=(",", ":"))
    os.replace(tmp, path)


def load_run(path: Path) -> dict:
    with gzip.open(path, "rt", encoding="utf-8") as f:
        return json.load(f)


def run_job(job: Job, runs_dir: str, meta: dict) -> dict:
    """Run one simulation (in a worker process) and save its report; returns its metrics."""
    started = time.perf_counter()
    path = Path(runs_dir) / f"{job.run_id}.json.gz"
    try:
        args = cascade.build_parser().parse_args(list(job.argv))
        _, report = cascade.run_from_args(args)
    except Exception as exc:          # keep the series going; the run is retried next time
        import traceback
        (Path(runs_dir) / f"{job.run_id}.error.txt").write_text(traceback.format_exc(), encoding="utf-8")
        return dict(run_id=job.run_id, label=job.label, seed=job.seed, status="error",
                    error=f"{type(exc).__name__}: {exc}", elapsed_min=(time.perf_counter() - started) / 60)
    report["ensemble"] = dict(meta, run_id=job.run_id, label=job.label, combo=[list(c) for c in job.combo],
                              seed=job.seed, argv=list(job.argv))
    _write_json_gz(path, report)
    error = Path(runs_dir) / f"{job.run_id}.error.txt"
    if error.exists():
        error.unlink()
    return run_metrics(report)


def run_series(jobs, out: Path, meta: dict, *, workers=1, force=False, log=print) -> list[dict]:
    """Run the jobs not saved yet (all with force); returns the metrics of every job."""
    runs_dir = out / "runs"
    runs_dir.mkdir(parents=True, exist_ok=True)
    results, todo = {}, []
    for job in jobs:
        path = runs_dir / f"{job.run_id}.json.gz"
        if path.exists() and not force:
            report = load_run(path)
            if list(report.get("ensemble", {}).get("argv", [])) != list(job.argv):
                raise ValueError(f"{path} was computed with other options; use another --name or --force")
            results[job.run_id] = run_metrics(report)
        else:
            todo.append(job)
    if results:
        log(f"{len(results)} of {len(jobs)} runs already saved in {runs_dir}")
    began = time.perf_counter()

    def done(k, job, metrics):
        results[job.run_id] = metrics
        if metrics["status"] == "error":
            text = metrics["error"]
        else:
            text = (f"{metrics['status']}, {metrics['simulated_years']:.2f} y, "
                    f"{metrics['collisions']} collisions, {metrics['final_alive']} objects")
        log(f"[{k}/{len(todo)}] {job.label} seed {job.seed}: {text} "
            f"({metrics['elapsed_min']:.1f} min, total {(time.perf_counter() - began) / 60:.1f} min)")

    if workers <= 1 or len(todo) <= 1:
        for k, job in enumerate(todo, 1):
            done(k, job, run_job(job, str(runs_dir), meta))
    else:
        import multiprocessing
        context = multiprocessing.get_context("spawn")
        # A fresh process per run returns its memory to the system.
        with ProcessPoolExecutor(workers, mp_context=context, max_tasks_per_child=1) as pool:
            futures = {pool.submit(run_job, job, str(runs_dir), meta): job for job in todo}
            for k, future in enumerate(as_completed(futures), 1):
                done(k, futures[future], future.result())
    return [results[job.run_id] for job in jobs]


# -- metrics -------------------------------------------------------------------------------

def run_metrics(report: dict) -> dict:
    """Per-run numbers of runs.csv, computed from a saved report."""
    meta = report.get("ensemble", {})
    events, history = report["events"], report["history"]
    years = report["simulated_years"]
    start, end = report["start_s"], report["end_s"]
    t = np.array([e["t"] for e in events], float)
    n = len(events)
    final = history[-1]
    stopped = report["status"] in ("max_objects", "max_catalogue")
    altitude = np.array([e["altitude_km"] for e in events], float)
    g2 = report.get("descendant_collisions", 0)
    metrics = dict(
        run_id=meta.get("run_id", ""), label=meta.get("label", ""), seed=report["seed"],
        **{name: value for name, value in meta.get("combo", [])},
        status=report["status"], completed=report["completed"],
        simulated_years=years, elapsed_min=report["elapsed_s"] / 60,
        initial_alive=report["initial_alive"], final_alive=report["final_alive"],
        peak_alive=report["peak_alive_at_tick"], final_10cm=final.get("alive_10cm", final["alive"]),
        final_fragments=final["by_category"].get("fragment", 0),
        final_active=final["by_category"].get("active", 0),
        controlled_initial=report.get("controlled_initial"), controlled_final=report.get("controlled_final"),
        failed_by_end=report.get("failed_by_end"),
        collisions=n, collisions_per_year=n / years if years > 0 else math.nan,
        collisions_first_year=int(np.count_nonzero(t - start < YEAR)),
        collisions_last_year=int(np.count_nonzero(t >= end - YEAR)) if end - start >= YEAR else None,
        catastrophic=sum(bool(e["catastrophic"]) for e in events),
        g2plus=g2, g2plus_share=g2 / n if n else math.nan,
        initial_descendants=report.get("initial_descendant_collisions", 0),
        children_of_initial=report.get("children_of_initial"),
        children_per_collision=report.get("children_per_collision"),
        max_generation=report.get("max_generation", 0),
        fragments_created=int(sum(e["n_fragments"] for e in events)),
        reentries=report["drag_reentries"], expected_collisions=report["expected_collisions"],
        collision_altitude_median_km=float(np.median(altitude)) if n else math.nan,
        years_to_limit=years if stopped else None,
    )
    return metrics


SUMMARY_METRICS = ("collisions", "collisions_per_year", "collisions_first_year", "collisions_last_year",
                   "catastrophic", "g2plus", "g2plus_share", "initial_descendants", "children_of_initial",
                   "children_per_collision", "max_generation", "fragments_created", "final_alive",
                   "final_10cm", "peak_alive", "final_fragments", "final_active", "controlled_final", "failed_by_end",
                   "reentries", "expected_collisions", "collision_altitude_median_km", "years_to_limit",
                   "simulated_years", "elapsed_min")


def _stats(values):
    x = np.array([v for v in values if v is not None and not (isinstance(v, float) and math.isnan(v))], float)
    if not len(x):
        return dict(n=0, mean=math.nan, ci95=math.nan, sd=math.nan, min=math.nan, median=math.nan, max=math.nan)
    sd = float(np.std(x, ddof=1)) if len(x) > 1 else math.nan
    if len(x) > 1:
        from scipy.stats import t as student
        ci = float(student.ppf(0.975, len(x) - 1) * sd / math.sqrt(len(x)))
    else:
        ci = math.nan
    return dict(n=len(x), mean=float(x.mean()), ci95=ci, sd=sd, min=float(x.min()),
                median=float(np.median(x)), max=float(x.max()))


def summarize(metrics, labels, varied_names=()) -> list[dict]:
    """One row per label: run counts and statistics of SUMMARY_METRICS over the seeds."""
    rows = []
    for label in labels:
        runs = [m for m in metrics if m["label"] == label and m["status"] != "error"]
        if not runs:
            continue
        row = dict(label=label, **{name: runs[0].get(name) for name in varied_names},
                   runs=len(runs), completed_runs=sum(bool(m["completed"]) for m in runs),
                   stopped_runs=sum(m["years_to_limit"] is not None for m in runs))
        for name in SUMMARY_METRICS:
            for stat, value in _stats([m.get(name) for m in runs]).items():
                if stat != "n":
                    row[f"{name}_{stat}"] = value
        rows.append(row)
    return rows


def _clean(value):
    """JSON without NaN (null instead)."""
    if isinstance(value, dict):
        return {k: _clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_clean(v) for v in value]
    if isinstance(value, (float, np.floating)):
        return None if math.isnan(value) else float(value)
    if isinstance(value, np.integer):
        return int(value)
    return value


def _fmt(value):
    if value is None:
        return ""
    if isinstance(value, (bool, np.bool_)):
        return "1" if value else "0"
    if isinstance(value, (float, np.floating)):
        return "" if math.isnan(value) else f"{value:.6g}"
    return str(value)


def write_csv(path: Path, rows):
    columns = []
    for row in rows:
        columns += [k for k in row if k not in columns]
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(columns)
        for row in rows:
            writer.writerow([_fmt(row.get(c)) for c in columns])


# -- curves for the plots -------------------------------------------------------------------

def run_curves(report, grid_days):
    """Values of one run on a common time grid (NaN after the end of a stopped run)."""
    history = report["history"]
    days = np.array([h["days"] for h in history], float)
    beyond = grid_days > days[-1] + 1e-9

    def on_grid(values):
        y = np.interp(grid_days, days, np.asarray(values, float))
        y[beyond] = np.nan
        return y

    start = report["start_s"]
    event_days = np.sort([(e["t"] - start) / DAY for e in report["events"]])
    g2_days = np.sort([(e["t"] - start) / DAY for e in report["events"] if e.get("parent_event_ids")])
    collisions = np.searchsorted(event_days, grid_days, side="right").astype(float)
    g2 = np.searchsorted(g2_days, grid_days, side="right").astype(float)
    collisions[beyond] = g2[beyond] = np.nan
    return dict(
        objects=on_grid([h.get("alive_10cm", h["alive"]) for h in history]),
        fragments=on_grid([h["by_category"].get("fragment", 0) for h in history]),
        controlled=on_grid([h.get("controlled", np.nan) for h in history]),
        collisions=collisions, g2plus=g2,
    )


def yearly_collisions(report, years):
    """Collisions in each whole year of the run; NaN for years the run did not finish."""
    start, end = report["start_s"], report["end_s"]
    t = np.array([e["t"] for e in report["events"]], float)
    counts = np.histogram((t - start) / YEAR, bins=np.arange(years + 1))[0].astype(float)
    counts[np.arange(years) + 1 > (end - start) / YEAR + 1e-9] = np.nan
    return counts


def _band(stack):
    """Mean and 10th/90th percentiles over runs, ignoring runs without a value."""
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return (np.nanmean(stack, axis=0), np.nanpercentile(stack, 10, axis=0),
                np.nanpercentile(stack, 90, axis=0), np.sum(np.isfinite(stack), axis=0))


def aggregate(reports_by_label, labels):
    """Averaged curves per label: time series, collisions per year, altitude distributions."""
    years_max = max(r["years"] for reports in reports_by_label.values() for r in reports)
    record = min(r["record_every_days"] for reports in reports_by_label.values() for r in reports)
    grid = np.arange(0., years_max * 365.25 + 1e-6, record)
    if grid[-1] < years_max * 365.25 - 1e-6:
        grid = np.append(grid, years_max * 365.25)
    whole_years = max(1, int(math.floor(years_max + 1e-9)))
    out = dict(grid_days=grid, labels=[], whole_years=whole_years)
    bins = None
    for label in labels:
        reports = reports_by_label.get(label, [])
        if not reports:
            continue
        curves = [run_curves(r, grid) for r in reports]
        entry = dict(label=label, runs=len(reports),
                     stopped=sum(r["status"] in ("max_objects", "max_catalogue") for r in reports))
        for key in curves[0]:
            entry[key] = _band(np.array([c[key] for c in curves]))
        per_year = np.array([yearly_collisions(r, whole_years) for r in reports])
        mean, _, _, n = _band(per_year)
        import warnings
        from scipy.stats import t as student
        with warnings.catch_warnings(), np.errstate(invalid="ignore", divide="ignore"):
            warnings.simplefilter("ignore", RuntimeWarning)
            sd = np.nanstd(per_year, axis=0, ddof=1)
            ci = np.where(n > 1, student.ppf(0.975, np.maximum(n - 1, 1)) * sd / np.sqrt(n), np.nan)
        entry["per_year"] = (mean, ci, n)
        edges = np.asarray(reports[0].get("altitude_bins_km", cascade.ALTITUDE_BINS_KM), float)
        bins = edges if bins is None else bins
        if "alt_hist" in reports[0]["history"][0]:
            entry["alt_initial"] = np.mean([r["history"][0]["alt_hist"] for r in reports], axis=0)
            entry["alt_final"] = np.mean([r["history"][-1]["alt_hist"] for r in reports], axis=0)
            entry["alt_final_fragments"] = np.mean([r["history"][-1]["alt_hist_fragments"] for r in reports], axis=0)
        entry["collision_altitudes"] = np.mean(
            [np.histogram([e["altitude_km"] for e in r["events"]], edges)[0] for r in reports], axis=0)
        out["labels"].append(entry)
    out["altitude_bins_km"] = bins
    return out


def timeseries_rows(curves):
    rows = []
    years = curves["grid_days"] / 365.25
    for entry in curves["labels"]:
        for key in ("objects", "fragments", "controlled", "collisions", "g2plus"):
            mean, p10, p90, n = entry[key]
            for k in range(len(years)):
                rows.append(dict(label=entry["label"], series=key, years=years[k], mean=mean[k],
                                 p10=p10[k], p90=p90[k], runs=int(n[k])))
        mean, ci, n = entry["per_year"]
        for k in range(len(mean)):
            rows.append(dict(label=entry["label"], series="collisions_in_year", years=k + 1,
                             mean=mean[k], ci95=ci[k], runs=int(n[k])))
    return rows


# -- report -----------------------------------------------------------------------------------

def collect_reports(runs_dir: Path, run_ids=None):
    reports = []
    paths = sorted(runs_dir.glob("*.json.gz")) if run_ids is None else \
        [runs_dir / f"{rid}.json.gz" for rid in run_ids]
    for path in paths:
        if path.exists():
            reports.append(load_run(path))
    return reports


def _label_order(reports):
    """Labels in the order of the varied values (as given on the command line)."""
    if not reports:
        return []
    vary = reports[0]["ensemble"].get("vary", [])
    rank = {name: {v: k for k, v in enumerate(values)} for name, values in vary}

    def key(report):
        combo = report["ensemble"]["combo"]
        return [(rank.get(name, {}).get(value, len(rank.get(name, {}))), value) for name, value in combo]

    labels = []
    for report in sorted(reports, key=key):
        if report["ensemble"]["label"] not in labels:
            labels.append(report["ensemble"]["label"])
    return labels


def build_report(out: Path, reports, *, title="", note="", plots=True, log=print):
    """runs.csv, summary.csv, timeseries.csv, summary.json and plots from the run reports."""
    if not reports:
        raise ValueError(f"no saved runs in {out / 'runs'}")
    bases = {json.dumps(_base_args(r)) for r in reports}
    if len(bases) > 1:
        raise ValueError("the saved runs were computed with different fixed options:\n  "
                         + "\n  ".join(sorted(bases)))
    labels = _label_order(reports)
    varied = [name for name, _ in reports[0]["ensemble"].get("vary", [])]
    metrics = [run_metrics(r) for r in reports]
    metrics.sort(key=lambda m: (labels.index(m["label"]), m["seed"]))
    write_csv(out / "runs.csv", metrics)
    summary = summarize(metrics, labels, varied)
    write_csv(out / "summary.csv", summary)
    by_label = {label: [r for r in reports if r["ensemble"]["label"] == label] for label in labels}
    curves = aggregate(by_label, labels)
    write_csv(out / "timeseries.csv", timeseries_rows(curves))
    meta = reports[0]["ensemble"]
    info = dict(title=title or meta.get("title", ""), note=note, vary=meta.get("vary", []),
                fixed_args=_base_args(reports[0]), seeds=sorted({r["seed"] for r in reports}),
                runs=len(reports), summary=summary)
    (out / "summary.json").write_text(json.dumps(_clean(info), indent=2, allow_nan=False) + "\n",
                                      encoding="utf-8")
    if plots:
        from .ensemble_plots import plot_all
        paths = plot_all(out / "plots", curves, summary, meta.get("vary", []),
                         title=info["title"], note=note, runs=len(reports), seeds=info["seeds"],
                         initial_impact=any(r["initial_events"] > 0 for r in reports))
        log(f"{len(paths)} plots in {out / 'plots'}")
    return summary


def _base_args(report):
    """The options shared by all runs of a series (without the varied ones and the seeds)."""
    meta = report["ensemble"]
    argv = list(meta["argv"])
    varied = {name for name, _ in meta.get("combo", [])} | {"seed", "impact-seed"}
    options = _cascade_options()
    result, k = [], 0
    while k < len(argv):
        name = argv[k][2:] if argv[k].startswith("--") else None
        width = 1 if name is None or options.get(name, True) else 2
        if name not in varied:
            result += argv[k:k + width]
        k += width
    return result


# -- command line ------------------------------------------------------------------------------

def build_parser():
    parser = argparse.ArgumentParser(
        prog="python -m kessler_sim.ensemble", allow_abbrev=False,
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="Experiments of the plan (--experiment): " + "; ".join(
            f"{key} = {spec['title']}" for key, spec in EXPERIMENTS.items()))
    parser.add_argument("--experiment", choices=sorted(EXPERIMENTS),
                        help="preset grid of the plan (options given here override it)")
    parser.add_argument("--name", help="name of the series (output folder); default: the experiment")
    parser.add_argument("--out", type=Path, help="output folder (default results/experiments/<name>)")
    parser.add_argument("--seeds", default="1-10", help="seeds, e.g. 1-10 or 1,4,7 (default 1-10)")
    parser.add_argument("--vary", action="append", default=[], metavar="NAME=V1,V2",
                        help="cascade option and its values; repeat for a grid")
    parser.add_argument("--workers", type=int, default=max(1, min(4, (os.cpu_count() or 2) // 2)),
                        help="runs in parallel (default: half the CPUs, at most 4)")
    parser.add_argument("--force", action="store_true", help="recompute runs that are already saved")
    parser.add_argument("--report-only", action="store_true",
                        help="only rebuild the tables and plots from the saved runs (merge results)")
    parser.add_argument("--no-plots", action="store_true")
    parser.add_argument("--note", default="", help="caveat printed on every plot (e.g. 'pilot, uncalibrated')")
    parser.add_argument("--dry-run", action="store_true", help="list the runs and stop")
    return parser


def main(argv=None):
    parser = build_parser()
    args, run_args = parser.parse_known_args(argv)
    if run_args and run_args[0] == "--":
        run_args = run_args[1:]
    preset = EXPERIMENTS.get(args.experiment, dict(title="", args=(), vary=()))
    name = args.name or args.experiment
    if not name:
        parser.error("give --experiment or --name")
    out = args.out or RESULTS / _safe(name)
    if args.report_only:
        try:
            reports = collect_reports(out / "runs")
            build_report(out, reports, title=preset["title"], note=args.note, plots=not args.no_plots)
        except ValueError as exc:
            parser.error(str(exc))
        print(f"Report rebuilt from {len(reports)} runs in {out}")
        return 0
    try:
        if args.workers < 1:
            raise ValueError("--workers must be at least 1")
        seeds = parse_seeds(args.seeds)
        vary = dict(preset["vary"])
        vary.update(parse_vary(args.vary))     # the command line replaces preset values
        vary = list(vary.items())
        base = list(preset["args"]) + run_args
        jobs = build_jobs(base, vary, seeds)
    except ValueError as exc:
        parser.error(str(exc))
    if args.dry_run:
        for job in jobs:
            print(job.run_id, " ".join(job.argv))
        print(f"{len(jobs)} runs -> {out}")
        return 0
    meta = dict(name=name, title=preset["title"], vary=[[n, list(v)] for n, v in vary])
    print(f"{len(jobs)} runs ({len(jobs) // len(seeds)} settings x {len(seeds)} seeds), "
          f"{args.workers} in parallel -> {out}", flush=True)
    log = lambda text: print(text, flush=True)
    try:
        metrics = run_series(jobs, out, meta, workers=args.workers, force=args.force, log=log)
    except ValueError as exc:
        parser.error(str(exc))
    failed = [m for m in metrics if m["status"] == "error"]
    reports = collect_reports(out / "runs", [job.run_id for job in jobs])
    if reports:
        build_report(out, reports, title=preset["title"], note=args.note, plots=not args.no_plots, log=log)
    print(f"Done: {len(jobs) - len(failed)} of {len(jobs)} runs; tables in {out}")
    if failed:
        print(f"{len(failed)} runs failed (see runs/*.error.txt); run again to retry them.", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
