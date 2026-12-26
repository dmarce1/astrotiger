"""Plot the relativistic Sod profiles or the error versus median wall time."""
import argparse
import csv
from pathlib import Path
from statistics import median

import matplotlib as mpl
import numpy as np

from compare import CONTACT_X, FRONTS, SHOCK_X, SOLVERS, TIME, WIDTHS, compare, exact, numerical
from timing import read_timings

mpl.use("Agg")
import matplotlib.pyplot as plt

INK = "#162c43"
MUTED = "#51697e"
BLUE = "#1769ac"
ORANGE = "#d85518"
TEAL = "#00796b"
PURPLE = "#7540a8"


def style():
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10.5, "text.color": INK,
        "axes.labelcolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED,
        "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#c3d0da",
        "axes.axisbelow": True, "xtick.major.size": 0, "ytick.major.size": 0,
        "axes.titlelocation": "left", "axes.titleweight": "bold", "axes.titlepad": 10,
    })


def shared_log_values(curves):
    """Interpolate log values at every slope change inside the common domain."""
    low = max(x[0] for x, _ in curves.values())
    high = min(x[-1] for x, _ in curves.values())
    if low >= high:
        raise ValueError("No shared interpolation interval")
    knots = np.unique([v for x, _ in curves.values() for v in x if low <= v <= high])
    log_x = np.log(knots)
    return knots, {key: np.interp(log_x, np.log(x), np.log(y)) for key, (x, y) in curves.items()}


def ratio_knots(errors, times, field, *, equal_time, pair=SOLVERS):
    """Divide the second series by the first at every log-log knot in their overlap."""
    curves = {}
    for series in pair:
        keys = [(n, series) for n in WIDTHS]
        error = np.array([float(errors[key][field]) for key in keys])
        time = np.array([times[key] for key in keys])
        # np.interp needs increasing abscissas in either direction.
        x, y = (time, error) if equal_time else (error[::-1], time[::-1])
        if not (np.all(x > 0) and np.all(y > 0) and np.all(np.diff(x) > 0)):
            raise ValueError(f"Invalid {series} interpolation data for {field}")
        curves[series] = x, y

    knots, log_y = shared_log_values(curves)
    return knots, np.exp(log_y[pair[1]] - log_y[pair[0]])


def geometric_mean(ratios):
    """Use only the interval shared by every field, retaining all slope changes."""
    x, log_ratios = shared_log_values(ratios)
    return x, np.exp(np.mean(list(log_ratios.values()), axis=0))


def heading(adaptive):
    return "Relativistic Sod shock tube" + ("   ·   Patch AMR" if adaptive else "")


def plot_ratio(directory, errors, times, *, equal_time, adaptive):
    fig, ax = plt.subplots(figsize=(11, 6.4))
    fig.subplots_adjust(left=.104, right=.749 if adaptive else .968,
                        top=.78 if adaptive else .81, bottom=.14)
    fig.text(.048, .912, heading(adaptive), fontsize=21, weight="bold")
    if equal_time:
        title, parity = "L₁ error at equal median wall time", "Equal error"
        xlabel, ylabel = "Median wall time (seconds)", "L₁ error ratio   HLLC / HLL"
        xticks = [1, 2, 5, 10, 20, 40, 70]
        yticks = [.94, .95, .96, .97, .98, .99, 1, 1.01, 1.02, 1.03]
        filename = "error_ratio.png"
    else:
        title, parity = "Median wall time at equal L₁ error", "Equal time"
        xlabel, ylabel = "Target L₁ error", "Runtime ratio   HLLC / HLL"
        xticks = [.004, .005, .006, .008, .010, .012, .015, .018]
        yticks = [.80, .85, .90, .95, 1, 1.05, 1.10]
        filename = "runtime_ratio.png"
    fig.text(.049, .855, f"{title}    ·    Log–log interpolation    ·    t = {TIME}",
             color=MUTED, fontsize=11.5)
    ax.set_xlabel(xlabel, fontsize=12, labelpad=10)
    ax.set_ylabel(ylabel, fontsize=12, labelpad=10)
    ax.set_xscale("log")
    ax.set_yscale("log")
    if not adaptive:
        ax.set_xticks(xticks, [str(x) if equal_time else f"{x:.3f}" for x in xticks])
        ax.set_yticks(yticks, [f"{y:.2f}" for y in yticks])
    ax.minorticks_off()
    ax.tick_params(pad=7)
    ax.grid(axis="y", color="#dfe7ef", lw=.85)
    ax.grid(axis="x", color="#eef2f6", lw=.7)
    ax.axhline(1, color=MUTED, ls=(0, (4, 3)), lw=1.3)
    if not adaptive:
        ax.annotate(parity, (.98, 1), xycoords=ax.get_yaxis_transform(), xytext=(0, 5),
                    textcoords="offset points", ha="right", va="bottom", color=MUTED)

    ratios = {}
    for field, label, color, line, marker, index, dy in [
        ("rho_L1", "Rest density  ρ", BLUE, "-", "o", -1, 25 if equal_time else 15),
        ("vx_L1", "Velocity  vₓ", TEAL, (0, (4, 2)), "s", -1, -19),
        ("p_L1", "Pressure  p", ORANGE, "-", "D", 0, 14),
    ]:
        x, y = ratio_knots(errors, times, field, equal_time=equal_time)
        ratios[field] = x, y
        ax.plot(x, y, color=color, lw=2.5, ls=line, marker=marker, ms=6, markevery=[0, -1],
                zorder=3 if adaptive and field == "vx_L1" else 2,
                label=f"{label}\n{y.min():.3f}–{y.max():.3f}")
        if adaptive:
            continue
        ax.annotate(f"{label}    {y.min():.3f}–{y.max():.3f}", (x[index], y[index]),
                    xytext=(0, dy), textcoords="offset points", va="center",
                    ha="left" if index == 0 else "right", color=color, weight="bold", fontsize=11.5,
                    bbox={"facecolor": "white", "edgecolor": "none", "pad": 1})
    # At equal error the three fields have different intervals and interior knots.
    x, mean = geometric_mean(ratios)
    ax.plot(x, mean, color=PURPLE, lw=2.5, marker="^", ms=7, markevery=[0, -1],
            label=f"Geometric mean\n{mean.min():.4f}–{mean.max():.4f}")
    if adaptive:
        ax.legend(loc="center left", bbox_to_anchor=(1.018, .52), frameon=False,
                  labelcolor="linecolor", labelspacing=1.45, fontsize=11.5)
        fig.text(.049, .816, "Below 1 favors HLLC    ·    Above 1 favors HLL",
                 color=MUTED, fontsize=10.5)
        ax.margins(x=.035, y=.13)
        lo, hi = ax.get_xlim()
        if equal_time:
            ticks = mpl.ticker.LogLocator(subs=(1, 2, 5)).tick_values(lo, hi)
            if 30 < hi < 50:
                ticks = np.append(ticks, 40)
        else:
            ticks = xticks
        ticks = [v for v in ticks if lo <= v <= hi]
        ax.set_xticks(ticks, [f"{v:g}" if equal_time else f"{v:.3f}" for v in ticks])
        lo, hi = ax.get_ylim()
        ticks = mpl.ticker.MaxNLocator(8, steps=[1, 2, 5, 10]).tick_values(lo, hi)
        ticks = [v for v in ticks if lo <= v <= hi]
        ax.set_yticks(ticks, [f"{v:.2f}" for v in ticks])
    else:
        ax.annotate(f"Geometric mean    {mean.min():.4f}–{mean.max():.4f}", (x[0], mean[0]),
                    xytext=(0, -17), textcoords="offset points", va="center", color=PURPLE,
                    weight="bold", fontsize=11.5,
                    bbox={"facecolor": "white", "edgecolor": "none", "pad": 1})
        ax.margins(x=.035, y=.13)
    fig.savefig(directory / filename, dpi=180)
    plt.close(fig)


def read_runtime(directory):
    groups = read_timings(directory / "timings.csv")
    times = {key: median(float(r["wall_s"]) for r in rows) for key, rows in groups.items()}
    with (directory / "errors.csv").open() as source:
        rows = list(csv.DictReader(source))
    errors = {(int(r["width"]), r["solver"]): r for r in rows}
    if errors.keys() != times.keys() or len(errors) != len(rows):
        raise ValueError("Expected one error row per timed solver and grid")
    return errors, times, groups


def plot_runtime(directory):
    errors, times, groups = read_runtime(directory)

    style()
    adaptive = "mixed_steps" in next(iter(groups.values()))[0]
    plot_ratio(directory, errors, times, equal_time=False, adaptive=adaptive)
    plot_ratio(directory, errors, times, equal_time=True, adaptive=adaptive)
    fig, axes = plt.subplots(1, 3, sharex=True, sharey=True, figsize=(13, 5.5))
    fig.subplots_adjust(left=.081, right=.98, top=.718, bottom=.215, wspace=.115)
    fig.text(.04, .898, heading(adaptive), fontsize=21, weight="bold")
    runs = len(next(iter(groups.values())))
    fig.text(.041, .833, f"Exact solution at t = {TIME}    ·    Median of {runs} runs per point on one CPU core",
             color=MUTED, fontsize=11.5)
    panels = [("rho_L1", "Rest density  ρ"), ("vx_L1", "Velocity  vₓ"), ("p_L1", "Pressure  p")]
    ticks = [.004, .006, .010, .015, .020]
    for ax, (field, title) in zip(axes, panels):
        ax.set_title(title, fontsize=13)
        ax.set_xscale("log")
        ax.set_yscale("log")
        if not adaptive:
            ax.set_xlim(.65, 120)
        ax.set_ylim(.0029, .026)
        if adaptive:
            ax.set_xlim(min(times.values()) / 1.45, max(times.values()) * 1.45)
            ax.xaxis.set_major_locator(mpl.ticker.LogLocator(subs=(1, 3)))
            ax.xaxis.set_major_formatter(mpl.ticker.StrMethodFormatter("{x:g}"))
        else:
            ax.set_xticks([1, 3, 10, 30, 100], ["1", "3", "10", "30", "100"])
        ax.set_yticks(ticks, [f"{t:.3f}" for t in ticks])
        ax.minorticks_off()
        ax.tick_params(pad=6)
        ax.grid(axis="y", color="#dfe7ef", lw=.85)
        ax.grid(axis="x", color="#eef2f6", lw=.7)
        # Hollow circles keep both measurements visible even when they nearly coincide.
        for solver, color, line, marker, size, face in [
            ("hll", BLUE, "-", "o", 12, "white"),
            ("hllc", ORANGE, (0, (4, 2)), "D", 6, ORANGE),
        ]:
            x = [times[n, solver] for n in WIDTHS]
            y = [float(errors[n, solver][field]) for n in WIDTHS]
            ax.plot(x, y, label=solver.upper(), color=color, lw=2, ls=line, marker=marker,
                    ms=size, mfc=face, mec=color if solver == "hll" else "white",
                    mew=1.8 if solver == "hll" else .8)
        for n in WIDTHS:
            hll, hllc = (float(errors[n, s][field]) for s in SOLVERS)
            change = f"{hllc / hll - 1:+.2%}".replace("-", "−")
            last = n == WIDTHS[-1]
            ax.annotate(f"{n}²  {change}", (times[n, "hllc"], max(hll, hllc)),
                        xytext=(-11, -18) if last else (11, 4), textcoords="offset points",
                        ha="right" if last else "left", fontsize=10.5, weight="medium",
                        bbox={"facecolor": "white", "edgecolor": "none", "pad": 1})
    axes[0].set_ylabel("L₁ error", fontsize=12, labelpad=9)
    fig.supxlabel("Median wall time (seconds)", x=.53, y=.094, fontsize=12, color=MUTED)
    fig.text(.53, .031, "Percentages show the change in L₁ error from HLL to HLLC on each grid.",
             ha="center", color=MUTED, fontsize=10.5)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper right", bbox_to_anchor=(.99, .966), frameon=False,
               ncols=2, fontsize=12, handlelength=2.7, columnspacing=1.5)
    fig.savefig(directory / "error_vs_time.png", dpi=180)
    plt.close(fig)


def plot(directory):
    profiles = compare(directory)
    style()
    fig, axes = plt.subplots(2, 2, figsize=(12, 7.5))
    fig.subplots_adjust(left=.068, right=.977, top=.803, bottom=.093, hspace=.43, wspace=.16)
    adaptive = any(len(profile[0]) != width + 1 for (width, _), profile in profiles.items())
    fig.text(.066, .938, heading(adaptive), fontsize=21, weight="bold")
    fig.text(.067, .891, r"$\gamma=5/3$    ·    $t=0.125$    ·    $c=1$    ·    Periodic square, left wave pattern",
             color=MUTED, fontsize=11.5)
    edges = np.sort(np.r_[np.linspace(0, .5, 1001), FRONTS, np.nextafter(FRONTS, 0)])
    reference = exact(edges)
    traces = {}
    for width in (64, 256):
        # Approach both solvers' cell faces from each side so DG jumps stay visible.
        faces = np.union1d(*(profiles[width, solver][0] for solver in SOLVERS))
        faces = faces[faces <= 0.5]
        x = faces[:-1, None] + np.diff(faces)[:, None] * np.linspace(0, 1 - 1e-10, 21)
        x = x.ravel()
        traces[width] = x, [numerical(profiles[width, solver], x) for solver in SOLVERS]

    panels = [
        (0, 64, "Rest density  ρ", (0.08, 1.09)),
        (0, 256, "Rest density  ρ   ·   detail", (0.09, .59)),
        (2, 64, "Pressure  p", (.05, 1.08)),
        (1, 64, "Velocity  vₓ", (-.025, .5)),
    ]
    for ax, (field, width, title, limits) in zip(axes.flat, panels):
        detail = width == 256
        ax.set_title(title, fontsize=12.5)
        grid = f"{width}² effective" if adaptive else f"{width}² cells"
        ax.text(1, 1.046, grid, transform=ax.transAxes, ha="right", va="bottom",
                color=MUTED, fontsize=10.5)
        ax.set_xlim((.262, .382) if detail else (.105, .416))
        ax.set_ylim(limits)
        ax.set_xticks(np.arange(.27, .39, .02) if detail else np.arange(.1, .41, .05)[1:])
        ax.grid(axis="y", color="#e5ecf1", lw=.85)
        for x0 in (CONTACT_X, SHOCK_X):
            ax.axvline(x0, color="#bbc9d3", linestyle=":", lw=1.1)
        if detail:
            for x0, name in [(CONTACT_X, "Contact"), (SHOCK_X, "Shock")]:
                ax.text(x0, .556, name, color=MUTED, ha="center", va="center", fontsize=10,
                        bbox={"facecolor": "white", "edgecolor": "none", "pad": 1})
        else:
            ax.axvspan(*FRONTS[:2], color="#eff4f8", zorder=-1)
            if field == 0:
                ax.text(np.mean(FRONTS[:2]), 1.04, "Fan", color=MUTED, ha="center", fontsize=10)
        x, (hll, hllc) = traces[width]
        ax.plot(x, hll[field], label="HLL", lw=2.5, color=BLUE)
        ax.plot(x, hllc[field], label="HLLC", color=ORANGE, lw=2.1, linestyle=(0, (4, 2)))
        ax.plot(edges, reference[field], label="Exact", color="#17202a", lw=1.15)
        if field:
            ax.set_xlabel("Position  x", labelpad=6)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper right", bbox_to_anchor=(.987, .966), frameon=False,
               ncols=3, fontsize=11.5, handlelength=2.4, columnspacing=1.45)
    fig.savefig(directory / "profiles.png", dpi=175)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--runtime", action="store_true", help="plot errors vs time and both HLLC/HLL ratios")
    args = parser.parse_args()
    if args.runtime:
        plot_runtime(args.directory)
    else:
        plot(args.directory)
