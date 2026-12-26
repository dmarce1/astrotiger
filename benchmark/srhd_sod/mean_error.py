"""Plot geometric mean L1 errors and AMR/uniform time ratios at matched error."""
import argparse
import csv
from pathlib import Path
from statistics import geometric_mean

import numpy as np
from matplotlib import patheffects

from mesh_ratio import MESHES, read_matched
from plot import (BLUE, INK, MUTED, ORANGE, PURPLE, TEAL, TIME, WIDTHS, plt,
                  shared_log_values, style)


def draw_ratio(output, curves, cpu, revision):
    """Invert each mean-error curve before dividing the two mesh times."""
    fig, ax = plt.subplots(figsize=(12, 7.7))
    fig.subplots_adjust(left=.102, right=.967, top=.811, bottom=.335)
    fig.text(.05, .917, "Runtime at equal geometric mean L₁ error", fontsize=21, weight="bold")
    fig.text(.051, .861, f"Relativistic Sod   ·   t = {TIME}   ·   Patch AMR / uniform grid"
             "   ·   Ratios below 1 favor AMR", color=MUTED, fontsize=12)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.minorticks_off()
    samples = [.005, .006, .008, .010, .012, .015]
    ticks = [.0045, *samples, .017]
    ax.set_xticks(ticks, [f"{t:.4f}" if t == .0045 else f"{t:.3f}" for t in ticks])
    ticks = [.45, .50, .55, .60, .65, .70, .80, .90, 1]
    ax.set_yticks(ticks, [f"{t:.2f}" for t in ticks])
    ax.set_xlabel("Geometric mean L₁ error in rest density, velocity and pressure",
                  fontsize=12, labelpad=9)
    ax.set_ylabel("Median wall time ratio   AMR / uniform", fontsize=12, labelpad=10)
    ax.grid(axis="y", color="#dfe7ef", lw=.85)
    ax.grid(axis="x", color="#eef2f6", lw=.7)
    ax.tick_params(pad=6)
    ax.axhline(1, color=MUTED, ls=(0, (5, 4)), lw=1.3)
    ax.margins(x=.038, y=.07)
    columns = np.linspace(.302, .916, len(samples))
    fig.text(.102, .204, "Target error", weight="bold", color=MUTED)
    for pos, target in zip(columns, samples):
        fig.text(pos, .204, f"{target:.3f}", ha="center", weight="bold", color=MUTED)
    with (output / "mean_runtime_ratio.csv").open("w", newline="") as stream:
        table = csv.writer(stream, lineterminator="\n")
        table.writerow(["solver", "geometric_mean_L1", "uniform_s", "amr_s", "amr_over_uniform"])
        for j, (solver, color, marker, line) in enumerate([
                ("hll", BLUE, "o", "-"), ("hllc", ORANGE, "D", (0, (5, 2.5)))]):
            knots, log_t = shared_log_values(curves[solver])
            ratios = np.exp(log_t["amr"] - log_t["uniform"])
            # The two middle knots can be nearly identical. Retain both slopes.
            ax.plot(knots, ratios, color=color, ls=line, lw=2.6, marker=marker,
                    ms=9 if not j else 6, markevery=[0, 1, -1],
                    mfc="white" if not j else color, mew=1.8 if not j else 0,
                    label=solver.upper())
            row = .149 - j * .05
            ax.plot([.102, .13, .158], [row]*3, transform=fig.transFigure,
                    clip_on=False, markevery=[1], color=color, lw=2.6, ls=line,
                    marker=marker, ms=8 if not j else 6, mfc="white" if not j else color)
            fig.text(.169, row, solver.upper(), va="center", weight="bold", color=color)
            targets = np.union1d(knots, samples)
            targets = targets[(knots[0] <= targets) & (targets <= knots[-1])]
            times = {m: np.exp(np.interp(np.log(targets), np.log(knots), log_t[m]))
                     for m in MESHES}
            values = times["amr"] / times["uniform"]
            table.writerows(zip([solver] * len(targets), targets, times["uniform"],
                                times["amr"], values))
            labels = {t: f"{v:.4f}" for t, v in zip(targets, values)}
            for pos, target in zip(columns, samples):
                fig.text(pos, row, labels.get(target, "—"), ha="center", va="center",
                         fontsize=11.5, color=INK)
    ax.legend(loc="upper left", bbox_to_anchor=(.015, .925), frameon=False,
              handlelength=4.5, fontsize=11)
    fig.text(.05, .026, f"AstroTiger {revision[:7]}   ·   CPU {cpu}   ·   Five runs per point"
             "   ·   Log–log interpolation within measured ranges", color=MUTED)
    fig.savefig(output / "mean_runtime_ratio.png", dpi=175)
    plt.close(fig)


def draw(source, output):
    data, (cpu, revision) = read_matched(source)
    style()
    fig, ax = plt.subplots(figsize=(12.6, 8.4))
    fig.subplots_adjust(left=.11, right=.963, top=.827, bottom=.348)
    fig.text(.049, .922, "Relativistic Sod shock tube", fontsize=22, weight="bold")
    fig.text(.05, .872, f"Rest density, velocity and pressure   ·   t = {TIME}"
             "   ·   Five runs per point   ·   Logarithmic axes", fontsize=12, color=MUTED)
    ax.set_xlabel("Median wall time (seconds)", fontsize=12, labelpad=8)
    ax.set_ylabel("Geometric mean L₁ error", fontsize=12, labelpad=10)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.minorticks_off()
    xticks = [1, 2, 3, 5, 10, 20, 30, 50, 80]
    yticks = [.004, .005, .006, .008, .010, .012, .016, .020]
    ax.set_xticks(xticks, [str(t) for t in xticks])
    ax.set_yticks(yticks, [f"{t:.3f}" for t in yticks])
    ax.set_xlim(.73, 105)
    ax.set_ylim(.0038, .0205)
    ax.tick_params(pad=6)
    ax.grid(axis="y", color="#dfe7ef", lw=.85)
    ax.grid(axis="x", color="#eef2f6", lw=.7)
    # The two solvers nearly coincide. Keep the solid line visible through the dashes.
    series = [
        ("uniform", "hll", BLUE, "o"), ("uniform", "hllc", TEAL, "D"),
        ("amr", "hll", ORANGE, "s"), ("amr", "hllc", PURPLE, "^"),
    ]
    columns = [.411, .643, .875]
    curves = {"hll": {}, "hllc": {}}
    fig.text(.109, .231, "Mesh and solver", color=MUTED, weight="bold")
    for n, pos in zip(WIDTHS, columns):
        fig.text(pos, .231, f"{n}²   ·   Time / mean error", ha="center", color=MUTED, weight="bold")
    with (output / "mean_error.csv").open("w", newline="") as stream:
        table = csv.writer(stream, lineterminator="\n")
        table.writerow(["mesh", "solver", "width", "median_wall_s", "rho_L1", "vx_L1",
                        "p_L1", "geometric_mean_L1"])
        for j, (mesh, solver, color, marker) in enumerate(series):
            errors, times = data[mesh]
            row = .198 - .043 * j
            x, y = [], []
            for n, pos in zip(WIDTHS, columns):
                key = n, solver
                fields = [float(errors[key][k]) for k in ("rho_L1", "vx_L1", "p_L1")]
                x.append(times[key])
                y.append(geometric_mean(fields))
                table.writerow([mesh, solver, n, x[-1], *fields, y[-1]])
                fig.text(pos, row, f"{x[-1]:.3f} s   /   {y[-1]:.6f}",
                         ha="center", va="center", fontsize=11, color=INK)
            if not np.all(np.diff(y) < 0):
                raise ValueError("Mean error must decrease with resolution")
            curves[solver][mesh] = np.array(y[::-1]), np.array(x[::-1])
            hll = solver == "hll"
            line = dict(color=color, ls="-" if hll else (0, (4, 2.4)),
                        lw=3.2 if hll else 2.0, marker=marker, ms=8 if hll else 6,
                        mfc="white" if hll else color, mec=color if hll else "white",
                        mew=1.7 if hll else .65)
            # Separate the HLLC dashes from the underlying HLL line.
            effects = [] if hll else [patheffects.withStroke(linewidth=3.6, foreground="white")]
            ax.plot(x, y, path_effects=effects, **line)
            ax.plot([.056, .081, .106], [row]*3, transform=fig.transFigure,
                    clip_on=False, markevery=[1], **line)
            fig.text(.12, row, f"{MESHES[mesh]}   ·   {solver.upper()}",
                     va="center", weight="bold", fontsize=11, color=color)
            if mesh == "uniform" and not hll:
                for n, t, error in zip(WIDTHS, x, y):
                    ax.annotate(f"{n}²", (t, error), xytext=(12, 6), textcoords="offset points",
                                fontsize=11.5, color=MUTED, weight="bold")
    fig.text(.05, .018, f"AstroTiger {revision[:7]}   ·   CPU {cpu}   ·   "
             "Resolutions give the finest equivalent grid. Lines connect measured points.",
             color=MUTED, fontsize=10)
    fig.savefig(output / "mean_error.png", dpi=175)
    plt.close(fig)
    draw_ratio(output, curves, cpu, revision)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="output directory")
    parser.add_argument("--input", type=Path, default=Path(__file__).with_name("mesh_comparison"),
                        help="parent of the matched uniform and amr measurement directories")
    args = parser.parse_args()
    args.directory.mkdir(exist_ok=True, parents=True)
    draw(args.input, args.directory)
