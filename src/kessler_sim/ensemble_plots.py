"""Standard plots of a run series (kessler_sim.ensemble): PNG files for the report.

Colour: an ordered parameter (numbers, low/nominal/high) gets one blue ramp from light to
dark, other parameters the categorical palette in fixed order. With two or more varied
options the first one is the colour and the others split the figure into panels.
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure
from matplotlib.ticker import FuncFormatter, MaxNLocator

INK, INK_2 = "#191919", "#666666"
GRID, AXIS = "#e7e7e7", "#c2c2c2"
REFERENCE = "#9c9c9c"
CATEGORICAL = ("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647")
_RAMP = ("#84b9f3", "#6aabf1", "#519ced", "#338ced", "#257de0", "#2370cd", "#1b64be", "#1757ac",
         "#0f4a96", "#0e3d7e")
# Steps of the ramp that stay distinguishable (checked with the dataviz palette validator).
_ORDINAL = {1: (4,), 2: (0, 9), 3: (0, 5, 9), 4: (0, 3, 6, 9), 5: (0, 2, 5, 7, 9)}
_ORDERED_WORDS = ("low", "nominal", "high")
LINE, MARKER = 1.5, 6.0          # points: 2 px lines, 8 px markers at 96 dpi
MIN_RUNS_FOR_CI = 3              # with 2 runs a 95 % interval (t = 12.7) only hides the data
DPI = 200


def _is_ordered(values):
    values = [v for v in values if v.lower() != "none"]
    try:
        [float(v) for v in values]
        return True
    except ValueError:
        return set(values) <= set(_ORDERED_WORDS) or set(v.lower() for v in values) <= {"on", "off"}


def colours(values):
    """Colour per value of the colour parameter; None if there are too many to tell apart."""
    k = len(values)
    if k == 1:
        return [CATEGORICAL[0]]
    if _is_ordered(values) and k in _ORDINAL:
        return [_RAMP[i] for i in _ORDINAL[k]]
    return list(CATEGORICAL[:k]) if k <= len(CATEGORICAL) else None


def _tick(x, compact):
    """One style per axis: 0 / 5K / 10K when the axis reaches 10,000, else 0 / 2,500 / 5,000."""
    if compact:
        return "0" if x == 0 else f"{x / 1000:,.1f}".rstrip("0").rstrip(".") + "K"
    return f"{x:,.0f}" if float(x).is_integer() else f"{x:,.2f}".rstrip("0").rstrip(".")


def _formatter(ax):
    return FuncFormatter(lambda x, _pos: _tick(x, max(abs(v) for v in ax.get_ylim()) >= 10_000))


def _style(ax, *, xlabel="", ylabel="", title=""):
    ax.set_facecolor("white")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(AXIS)
        ax.spines[side].set_linewidth(0.75)
    ax.grid(True, axis="y", color=GRID, linewidth=0.75, linestyle="-")
    ax.set_axisbelow(True)
    ax.tick_params(colors=INK_2, labelsize=8, length=3, width=0.75)
    ax.set_xlabel(xlabel, color=INK_2, fontsize=8.5)
    ax.set_ylabel(ylabel, color=INK_2, fontsize=8.5)
    if title:
        ax.set_title(title, color=INK, fontsize=9, loc="left")
    ax.yaxis.set_major_formatter(_formatter(ax))


class _Layout:
    """Which label is drawn in which colour and panel."""

    def __init__(self, labels, vary):
        self.vary = [(name, list(values)) for name, values in vary]
        self.labels = labels
        if not self.vary:
            self.colour_name, self.colour_values, self.panels = "", [""], [""]
            self.where = {label: ("", "") for label in labels}
            return
        self.colour_name = self.vary[0][0]
        self.colour_values = self.vary[0][1]
        self.panels, self.where = [], {}
        for label in labels:
            parts = dict(p.split("=", 1) for p in label.split(", "))
            panel = ", ".join(f"{name} = {parts[name]}" for name, _ in self.vary[1:])
            if panel not in self.panels:
                self.panels.append(panel)
            self.where[label] = (parts[self.colour_name], panel)
        present = {self.where[label][0] for label in labels}
        self.colour_values = [v for v in self.colour_values if v in present] + \
            sorted(present - set(self.colour_values))
        self.colours = colours(self.colour_values)

    def colour(self, label):
        value = self.where[label][0]
        return CATEGORICAL[0] if not self.vary else self.colours[self.colour_values.index(value)]


def _figure(layout, ylabel_title, subtitle, note, *, panels=None):
    panels = layout.panels if panels is None else panels
    n = len(panels)
    cols = min(n, 3)
    rows = math.ceil(n / cols)
    legend = len(layout.colour_values) > 1
    width = 5.6 + 4.0 * (cols - 1) + (1.6 if legend else 0)
    height = 3.4 * rows + 1.0
    fig = Figure(figsize=(width, height), dpi=DPI, facecolor="white")
    right = 1 - (1.6 / width if legend else 0.03)
    fig.subplots_adjust(left=0.75 / width, right=right, top=1 - 0.75 / height,
                        bottom=(0.78 if note else 0.62) / height, wspace=0.28, hspace=0.45)
    axes = [fig.add_subplot(rows, cols, k + 1) for k in range(n)]
    fig.text(0.75 / width * 0.25, 1 - 0.22 / height, ylabel_title, color=INK, fontsize=11, weight="bold")
    fig.text(0.75 / width * 0.25, 1 - 0.45 / height, subtitle, color=INK_2, fontsize=8)
    if note:
        fig.text(0.75 / width * 0.25, 0.12 / height, note, color=INK_2, fontsize=7.5, style="italic")
    return fig, dict(zip(panels, axes))


def _legend(fig, layout, handles):
    if len(layout.colour_values) <= 1:
        return
    fig.legend(handles=handles, title=layout.colour_name, loc="upper right", frameon=False,
               fontsize=8, title_fontsize=8, labelcolor=INK, bbox_to_anchor=(0.995, 0.88))
    fig.legends[-1].get_title().set_color(INK_2)


def _handles(layout, stopped=None):
    from matplotlib.lines import Line2D
    handles = []
    for value, colour in zip(layout.colour_values, layout.colours if layout.vary else [CATEGORICAL[0]]):
        text = value
        if stopped and stopped.get(value):
            text += f" ({stopped[value]} stopped)"
        handles.append(Line2D([], [], color=colour, linewidth=LINE * 1.5, label=text))
    return handles


def _same_y(axes):
    """Small multiples on one y scale, so the panels compare at a glance."""
    if len(axes) < 2:
        return
    lows, highs = zip(*(ax.get_ylim() for ax in axes.values()))
    for ax in axes.values():
        ax.set_ylim(min(lows), max(highs))


def _save(fig, path):
    fig.savefig(path, dpi=DPI, facecolor="white")
    return path


def plot_time_series(path, curves, layout, key, title, ylabel, subtitle, note, *, counts=False):
    """Mean line and 10-90 % band per setting; counts=True: cumulative counts from zero."""
    years = curves["grid_days"] / 365.25
    fig, axes = _figure(layout, title, subtitle, note)
    stopped = {}
    for entry in curves["labels"]:
        value, panel = layout.where[entry["label"]]
        ax = axes[panel]
        mean, p10, p90, n = entry[key]
        if not np.isfinite(mean).any():
            continue
        colour = layout.colour(entry["label"])
        ax.fill_between(years, p10, p90, color=colour, alpha=0.12, linewidth=0)
        ax.plot(years, mean, color=colour, linewidth=LINE, solid_capstyle="round", solid_joinstyle="round")
        if entry["stopped"]:
            stopped[value] = stopped.get(value, 0) + entry["stopped"]
    for panel, ax in axes.items():
        _style(ax, xlabel="Years since start", ylabel=ylabel, title=panel)
        ax.set_xlim(0, years[-1])
        if counts:
            ax.set_ylim(bottom=0)
            ax.yaxis.set_major_locator(MaxNLocator(integer=True))
        if years[-1] >= 2:
            ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    _same_y(axes)
    _legend(fig, layout, _handles(layout, stopped))
    return _save(fig, path)


def plot_per_year(path, curves, layout, subtitle, note):
    fig, axes = _figure(layout, "Collisions per year", subtitle, note)
    k = curves["whole_years"]
    x = np.arange(1, k + 1)
    drawn = False
    with_ci = all(np.nanmax(entry["per_year"][2]) >= MIN_RUNS_FOR_CI for entry in curves["labels"])
    for entry in curves["labels"]:
        _, panel = layout.where[entry["label"]]
        mean, ci, n = entry["per_year"]
        if not np.isfinite(mean).any():
            continue
        colour = layout.colour(entry["label"])
        ax = axes[panel]
        yerr = np.where(np.isfinite(ci) & (n >= MIN_RUNS_FOR_CI), ci, 0) if with_ci else None
        ax.errorbar(x, mean, yerr=yerr, color=colour, linewidth=LINE,
                    elinewidth=0.9, capsize=0, marker="o", markersize=MARKER,
                    markeredgecolor="white", markeredgewidth=1.5)
        drawn = True
    for panel, ax in axes.items():
        _style(ax, xlabel="Year of the run",
               ylabel="Collisions in the year (mean" + (", 95% CI)" if with_ci else ")"), title=panel)
        ax.set_xticks(x)
        ax.set_ylim(bottom=0)
    _same_y(axes)
    _legend(fig, layout, _handles(layout))
    return _save(fig, path) if drawn else None


def plot_altitudes(path, curves, layout, key, title, ylabel, subtitle, note, *, start=False,
                   xlabel="Mean altitude [km] (50 km bins)"):
    edges = np.asarray(curves["altitude_bins_km"], float)
    centres = (edges[:-1] + edges[1:]) / 2
    fig, axes = _figure(layout, title, subtitle, note)
    drawn_start = set()
    for entry in curves["labels"]:
        if key not in entry:
            continue
        _, panel = layout.where[entry["label"]]
        ax = axes[panel]
        if start and panel not in drawn_start and "alt_initial" in entry:
            ax.plot(centres, entry["alt_initial"], color=REFERENCE, linewidth=LINE, drawstyle="steps-mid",
                    label="start")
            drawn_start.add(panel)
        ax.plot(centres, entry[key], color=layout.colour(entry["label"]), linewidth=LINE,
                drawstyle="steps-mid")
    for panel, ax in axes.items():
        _style(ax, xlabel=xlabel, ylabel=ylabel, title=panel)
        ax.set_xlim(edges[0], edges[-1])
        ax.set_ylim(bottom=0)
    _same_y(axes)
    handles = _handles(layout)
    if start:
        from matplotlib.lines import Line2D
        handles.append(Line2D([], [], color=REFERENCE, linewidth=LINE * 1.5, label="start"))
        if len(layout.colour_values) <= 1:
            axes[layout.panels[0]].legend(handles=handles[-1:], frameon=False, fontsize=8, labelcolor=INK)
    _legend(fig, layout, handles)
    return _save(fig, path)


def plot_response(path, summary, vary, subtitle, note, years, *, initial_impact=False):
    """Main results against the varied option (one option, or two: second = colour)."""
    if not 1 <= len(vary) <= 2 or not summary:
        return None
    x_name, x_values = vary[0][0], list(vary[0][1])
    series_name, series_values = (vary[1][0], list(vary[1][1])) if len(vary) == 2 else ("", [""])
    metrics = [("collisions", f"Collisions in {years:g} years"), ("final_10cm", "Objects ≥ 10 cm at the end")]
    if initial_impact:
        metrics.append(("initial_descendants", "Collisions descending from the initial one"))
    width = 1.0 + 3.6 * len(metrics) + (1.6 if series_name else 0)
    height = 4.2
    fig = Figure(figsize=(width, height), dpi=DPI, facecolor="white")
    fig.subplots_adjust(left=0.8 / width, right=1 - (1.6 / width if series_name else 0.03),
                        top=1 - 0.95 / height, bottom=0.85 / height, wspace=0.35)
    fig.text(0.2 / width, 1 - 0.25 / height, f"Results against {x_name}", color=INK, fontsize=11, weight="bold")
    fig.text(0.2 / width, 1 - 0.5 / height, subtitle, color=INK_2, fontsize=8)
    if note:
        fig.text(0.2 / width, 0.12 / height, note, color=INK_2, fontsize=7.5, style="italic")
    with_ci = all((row.get("runs") or 0) >= MIN_RUNS_FOR_CI for row in summary)
    pos = np.arange(len(x_values))
    offsets = (np.arange(len(series_values)) - (len(series_values) - 1) / 2) * 0.12
    from matplotlib.lines import Line2D
    handles = []
    for k, (metric, label) in enumerate(metrics):
        ax = fig.add_subplot(1, len(metrics), k + 1)
        for j, series in enumerate(series_values):
            colour = CATEGORICAL[j] if j < len(CATEGORICAL) else None
            if colour is None:
                continue
            xs, ys, es = [], [], []
            for i, value in enumerate(x_values):
                for row in summary:
                    if str(row.get(x_name)) == value and (not series_name or str(row.get(series_name)) == series):
                        xs.append(pos[i] + offsets[j])
                        ys.append(row.get(f"{metric}_mean", math.nan))
                        ci = row.get(f"{metric}_ci95", math.nan)
                        es.append(0 if ci is None or not np.isfinite(ci) else ci)
            if not xs:
                continue
            ax.errorbar(xs, ys, yerr=es if with_ci else None, color=colour, linewidth=LINE * 0.6,
                        elinewidth=1.0, capsize=0, marker="o", markersize=MARKER,
                        markeredgecolor="white", markeredgewidth=1.5)
            if k == 0 and series_name:
                handles.append(Line2D([], [], color=colour, marker="o", markersize=MARKER, linewidth=0,
                                      markeredgecolor="white", label=series))
        _style(ax, xlabel=x_name, ylabel=f"{label} (mean" + (", 95% CI)" if with_ci else ")"))
        ax.set_xticks(pos, x_values)
        ax.set_xlim(-0.5, len(x_values) - 0.5)
        ax.set_ylim(bottom=0)
        ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    if handles:
        fig.legend(handles=handles, title=series_name, loc="upper right", frameon=False, fontsize=8,
                   title_fontsize=8, labelcolor=INK, bbox_to_anchor=(0.995, 0.88))
        fig.legends[-1].get_title().set_color(INK_2)
    return _save(fig, path)


def plot_all(folder: Path, curves, summary, vary, *, title="", note="", runs=0, seeds=(), initial_impact=False):
    folder.mkdir(parents=True, exist_ok=True)
    labels = [entry["label"] for entry in curves["labels"]]
    layout = _Layout(labels, vary)
    if layout.vary and layout.colours is None:
        return []          # more values than distinguishable colours: tables only
    seeds = sorted(seeds)
    if len(seeds) == 1:
        seed_text = f"seed {seeds[0]}"
    elif seeds == list(range(seeds[0], seeds[-1] + 1)):
        seed_text = f"seeds {seeds[0]}–{seeds[-1]}"
    else:
        seed_text = f"{len(seeds)} seeds"
    per = max(1, round(runs / max(1, len(labels))))
    runs_text = f"mean of {per} runs per setting" if per > 1 else "one run per setting"
    base = f"{title + ': ' if title else ''}{runs_text} ({seed_text})"
    band = base + "; band: 10th–90th percentile of the runs" if per > 2 else base
    years = curves["grid_days"][-1] / 365.25
    paths = [
        plot_time_series(folder / "objects.png", curves, layout, "objects", "Objects ≥ 10 cm in orbit",
                         "Objects", band, note),
        plot_time_series(folder / "collisions.png", curves, layout, "collisions", "Collisions, cumulative",
                         "Collisions since start", band, note, counts=True),
        plot_time_series(folder / "collisions_g2plus.png", curves, layout, "g2plus",
                         "Collisions involving fragments of earlier collisions (generation 2+), cumulative",
                         "Collisions since start", band, note, counts=True),
        plot_per_year(folder / "collisions_per_year.png", curves, layout, base, note),
        plot_altitudes(folder / "altitude_final.png", curves, layout, "alt_final",
                       "Objects by mean altitude at the end of the run", "Objects per 50 km",
                       base + "; grey: start", note, start=True),
        plot_altitudes(folder / "collision_altitudes.png", curves, layout, "collision_altitudes",
                       "Altitude of the collisions", "Collisions per run per 50 km", base, note,
                       xlabel="Altitude of the collision [km] (50 km bins)"),
        plot_response(folder / "response.png", summary, vary, base, note, years, initial_impact=initial_impact),
    ]
    return [p for p in paths if p is not None]
