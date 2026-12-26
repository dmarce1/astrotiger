"""Plot AMR/uniform or HLLC/HLL ratios from the matched SRHD measurements."""
import argparse
import csv
from pathlib import Path

import numpy as np

from matched_timing import schedule
from plot import (BLUE, INK, MUTED, ORANGE, PURPLE, SOLVERS, TEAL, TIME, WIDTHS,
                  geometric_mean, plt, ratio_knots, read_runtime, style)

MESHES = {"uniform": "Uniform grid", "amr": "Patch AMR"}
FIELDS = {
    "rho_L1": ("Rest density  ρ", BLUE, "-", "o"),
    "vx_L1": ("Velocity  vₓ", TEAL, (0, (5, 2)), "s"),
    "p_L1": ("Pressure  p", ORANGE, "-", "D"),
    "geomean": ("Geometric mean", PURPLE, (0, (2, 2)), "^"),
}


def ratios_for(data, panel, equal_time):
    if panel in MESHES:
        errors, times = data[panel]
        pair = SOLVERS
    else:
        errors, times = {}, {}
        for mesh, (error, time) in data.items():
            for n in WIDTHS:
                errors[n, mesh] = error[n, panel]
                times[n, mesh] = time[n, panel]
        pair = tuple(MESHES)
    curves = {field: ratio_knots(errors, times, field, equal_time=equal_time, pair=pair)
              for field in FIELDS if field != "geomean"}
    curves["geomean"] = geometric_mean(curves)
    return curves


def read_matched(directory):
    """Require five complete rounds, a single CPU and one solver revision."""
    data = {}
    settings = set()
    for mesh in MESHES:
        errors, times, groups = read_runtime(directory / mesh)
        for (_, solver), rows in groups.items():
            if len(rows) != 5:
                raise ValueError("Expected five runs of each case")
            for row in rows:
                order = list(schedule(int(row["pair"])))
                if (int(row["position"]) != order.index((mesh, solver)) + 1
                        or ("mixed_steps" in row) != (mesh == "amr")):
                    raise ValueError("Incorrect mesh or run order")
                settings.add((row["cpu"], row["revision"]))
        data[mesh] = errors, times
    if len(settings) != 1:
        raise ValueError("All runs must use the same CPU and revision")
    return data, settings.pop()


def draw(directory, data, settings, equal_time, solver_ratio=False):
    if equal_time:
        name, title = "error_ratio", "L₁ error at equal runtime"
        xlabel, ylabel = "Median wall time (seconds)", "L₁ error"
        xticks, yticks = [1, 2, 5, 10, 20, 40], np.arange(.8, 1.05, .04)
        samples = [2, 10, 30]
    else:
        name, title = "runtime_ratio", "Runtime at equal L₁ error"
        xlabel, ylabel = "Target L₁ error", "Runtime"
        xticks, yticks = [.004, .005, .006, .008, .010, .014, .020], np.arange(.5, 1.11, .1)
        samples = [.006, .010, .014]
    if solver_ratio:
        panels = MESHES
        ratio_label, favors = "HLLC / HLL", "HLLC"
        panel_column, ratio_column = "mesh", "hllc_over_hll"
        if equal_time:
            xticks = [1, 2, 5, 10, 20, 40, 80]
            yticks = np.arange(.94, 1.061, .02)
        else:
            yticks = np.arange(.80, 1.16, .05)
    else:
        panels = {s: s.upper() for s in SOLVERS}
        ratio_label, favors = "AMR / uniform", "AMR"
        panel_column, ratio_column = "solver", "amr_over_uniform"
    comparison = ratio_label if solver_ratio else "Patch AMR / uniform grid"
    fig, axes = plt.subplots(1, 2, figsize=(13, 7.7), sharex=True, sharey=True)
    fig.subplots_adjust(left=.087, right=.972, top=.765, bottom=.37, wspace=.105)
    fig.text(.05, .921, title, fontsize=22, weight="bold")
    fig.text(.051, .869, f"Relativistic Sod   ·   t = {TIME}   ·   {comparison}"
             f"   ·   Ratios below 1 favor {favors}", fontsize=12, color=MUTED)
    axes[0].set_ylabel(f"{ylabel} ratio   {ratio_label}", fontsize=12, labelpad=10)
    with (directory / f"{name}.csv").open("w", newline="") as output:
        rows = csv.writer(output, lineterminator="\n")
        rows.writerow([panel_column, "field", "seconds" if equal_time else "target_L1", ratio_column])
        for ax, panel in zip(axes, panels):
            ax.set_title(panels[panel], fontsize=15)
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.minorticks_off()
            ax.set_xticks(xticks, [str(t) if equal_time else f"{t:.3f}" for t in xticks])
            ax.set_yticks(yticks, [f"{t:.2f}" for t in yticks])
            ax.tick_params(pad=6)
            ax.grid(axis="y", color="#dfe7ef", lw=.85)
            ax.grid(axis="x", color="#eef2f6", lw=.7)
            ax.axhline(1, color=MUTED, ls=(0, (5, 4)), lw=1.3)
            ax.set_xlabel(xlabel, fontsize=11.5, labelpad=8)
            columns = [.50, .71, .92]
            for pos, target in zip(columns, samples):
                label = f"{target} s" if equal_time else f"{target:.3f}"
                ax.text(pos, -.28, label, transform=ax.transAxes, ha="center",
                        color=MUTED, weight="bold")
            curves = ratios_for(data, panel, equal_time)
            for j, (field, (x, y)) in enumerate(curves.items()):
                label, color, line, marker = FIELDS[field]
                rows.writerows((panel, field, a, b) for a, b in zip(x, y))
                # Keep dashed velocity visible where it coincides with pressure.
                layer = 7 if solver_ratio and field == "vx_L1" else 3 + j
                ax.plot(x, y, color=color, lw=2.25, ls=line, marker=marker,
                        ms=6, markevery=[0, -1], zorder=layer)
                row = -.37 - j * .095
                ax.plot([.01, .08], [row, row], transform=ax.transAxes, clip_on=False,
                        color=color, lw=2.3, ls=line)
                ax.plot(.045, row, marker=marker, ms=5, transform=ax.transAxes,
                        color=color, clip_on=False)
                weight = "bold" if field == "geomean" else "normal"
                ax.text(.105, row, label, color=color, va="center", transform=ax.transAxes,
                        weight=weight)
                for pos, target in zip(columns, samples):
                    value = "—"
                    if x[0] <= target <= x[-1]:
                        ratio = np.exp(np.interp(np.log(target), np.log(x), np.log(y)))
                        value = f"{ratio:.4f}"
                    ax.text(pos, row, value, transform=ax.transAxes, ha="center", va="center",
                            weight=weight, color=color if field == "geomean" else INK)
            ax.margins(x=.04, y=.08)
    cpu, revision = settings
    fig.text(.051, .037, f"Median of five runs per point   ·   CPU {cpu}   ·   AstroTiger {revision[:7]}"
             "   ·   Log–log interpolation within measured ranges", color=MUTED)
    fig.savefig(directory / f"{name}.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="output directory")
    parser.add_argument("--hllc-over-hll", action="store_true",
                        help="compare solvers within each mesh instead of meshes within each solver")
    parser.add_argument("--input", type=Path, default=Path(__file__).with_name("mesh_comparison"),
                        help="parent of the matched uniform and amr measurement directories")
    args = parser.parse_args()
    data, settings = read_matched(args.input)
    style()
    args.directory.mkdir(exist_ok=True, parents=True)
    for equal_time in (False, True):
        draw(args.directory, data, settings, equal_time, args.hllc_over_hll)
