"""Radial density and stage symmetry for the smooth Helmholtz Sedov sweep."""
import csv
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, NullLocator, PercentFormatter
import numpy as np

from sweep import EPSILONS, OUT, SOLVERS

ink, slate, grid = "#102e43", "#486173", "#d9e3ea"
colors = ("#af3829", "#ca7714", "#5235a1", "#1675b2", "#008266")
markers = ("v", "s", "o", "D", "^")
mpl.rcParams.update({"font.size": 10.5, "text.color": ink, "axes.labelcolor": slate,
                     "xtick.color": slate, "ytick.color": slate, "axes.spines.right": False,
                     "axes.spines.top": False, "axes.spines.left": False,
                     "axes.edgecolor": grid, "pdf.fonttype": 42})


def history(name):
    visits = np.loadtxt(OUT / (name + "_symmetry.csv"), delimiter=",", skiprows=1)
    # Two initialization visits, then three RK evaluations and the final combination.
    worst = visits[2:, 1:].reshape(-1, 4, 3).max(axis=(1, 2))
    records = (Path(name) / "run.log").read_text().splitlines()
    times = [float(row[2]) + float(row[3]) for row in
             (line.split(",") for line in records if line.startswith("cfl,"))]
    assert len(times) == len(worst) and times[-1] == 0.1
    return times, np.where(worst > 0, worst, np.nan)


def symmetry_maps():
    fig, axes = plt.subplots(2, len(EPSILONS), figsize=(12, 6.6))
    fig.subplots_adjust(left=.08, right=.98, top=.781, bottom=.171, wspace=.075, hspace=.14)
    fig.text(.043, .921, "Sedov blast  |  Density symmetry at t = 0.1",
             weight="bold", fontsize=19)
    fig.text(.045, .864, "Each cell shows its largest absolute density difference under "
             "x reflection, y reflection or exchange of x and y.", fontsize=11, color=slate)
    cmap = mpl.colormaps["inferno"].copy()
    cmap.set_bad(cmap(0.0))
    for row, solver in enumerate(SOLVERS):
        for col, value in enumerate(EPSILONS):
            ax = axes[row, col]
            final = Path(f"eps_{value}_{solver}/final.csv")
            rho = np.loadtxt(final, skiprows=1, delimiter=",", usecols=2).reshape(64, 64)
            err = np.maximum.reduce([abs(rho - a) for a in (rho[::-1], rho[:, ::-1], rho.T)])
            image = ax.imshow(err.T, cmap=cmap, norm=mpl.colors.LogNorm(1.e-14, 1),
                              origin="lower", interpolation="nearest")
            ax.set(xticks=[], yticks=[])
            if not row:
                ax.set_title(f"ε = {float(value):.4g}", fontsize=11.5, color=colors[col],
                             weight="bold", pad=9)
            if not col:
                ax.set_ylabel(solver.upper(), color=ink, fontsize=13, weight="bold", labelpad=12)
            ax.text(.5, .032, f"max {err.max():.2g}", color="white", ha="center", fontsize=9,
                    transform=ax.transAxes)
    bar = fig.colorbar(image, cax=fig.add_axes([.18, .101, .7, .026]), orientation="horizontal",
                       ticks=np.logspace(-14, 0, 8))
    bar.ax.tick_params(length=0, pad=3)
    bar.outline.set_visible(False)
    fig.text(.53, .012, "Absolute difference in cell-mean density  /  Darkest shade includes zero",
             fontsize=10, ha="center", color=slate)
    fig.savefig(OUT / "sweep_symmetry.png", dpi=145)
    fig.savefig(OUT / "sweep_symmetry.pdf")


def main():
    with (OUT / "sweep_profiles.csv").open() as source:
        reader = csv.reader(source)
        profile = {key: np.array(column, dtype=float) for key, column in
                   zip(next(reader), zip(*reader), strict=True)}
    fig, axes = plt.subplots(3, 2, figsize=(12, 10), sharey="row",
                             gridspec_kw={"height_ratios": [1, 1.1, 1.15]})
    fig.subplots_adjust(left=.101, right=.978, top=.799, bottom=.085, wspace=.14, hspace=.53)
    fig.text(.054, .944, "Sedov blast  |  Sensitivity to the limiter transition",
             weight="bold", fontsize=19)
    fig.text(.056, .902, "Helmholtz EOS    /    64 × 64 cells    /    P2 DG    /    8 neighbors    /    "
             "radial means at t = 0.1", fontsize=11.5, color=slate)
    for ax in axes.flat:
        ax.set_axisbelow(True)
        ax.tick_params(length=0, pad=5)
        ax.grid(axis="y", color=grid, lw=.85)

    for column, solver in enumerate(SOLVERS):
        shock, delta, symmetry = axes[:, column]
        shock.set_title(solver.upper(), fontsize=14, weight="bold", loc="left", pad=10)
        shock.set(xlim=(.206, .36), xlabel="Radius", ylim=(0, 3.45), yticks=[0, 1, 2, 3])
        delta.set(xlim=(0, .38), xlabel="Radius", xticks=np.arange(8) / 20)
        delta.axvspan(9 / 64, 10 / 64, color="#f7e8be", zorder=-1)
        delta.yaxis.set_major_formatter(PercentFormatter(xmax=100, decimals=0))
        symmetry.set(xlim=(0, .1), xlabel="Simulation time", yscale="log")
        symmetry.yaxis.set_major_locator(LogLocator(base=10, numticks=7))
        symmetry.yaxis.set_minor_locator(NullLocator())
        reference = profile["eps_0.01_" + solver]
        for value, color, marker in zip(EPSILONS, colors, markers, strict=True):
            name = f"eps_{value}_{solver}"
            rho = profile[name]
            shock.plot(profile["mean_r"], rho, color=color, marker=marker, ms=5, lw=1.7,
                       mfc="white" if value != "0.01" else color, mew=1.15,
                       label=f"{float(value):.4g}")
            delta.plot(profile["mean_r"], 100 * (rho / reference - 1), color=color,
                       lw=1.85, ls="--" if value == "0.01" else "-")
            times, errors = history(name)
            symmetry.plot(times, errors, color=color, lw=1.35)

    axes[0, 0].set_ylabel("Annular density")
    axes[1, 0].set_ylabel("Density change\nrelative to ε = 0.01")
    axes[2, 0].set_ylabel("Largest symmetry error\nin each step")
    fig.text(.056, .848, "ε", fontsize=14, weight="bold")
    fig.legend(*axes[0, 0].get_legend_handles_labels(), ncol=5, frameon=False,
               loc="center left", bbox_to_anchor=(.08, .855), columnspacing=2.1, handlelength=3.1)
    fig.text(.102, .014, "Gold bands mark the annulus near r = 0.15. Symmetry uses absolute "
             "differences of cell means under axis reflections and exchange.", color=slate, fontsize=9.5)
    fig.savefig(OUT / "sweep.png", dpi=145)
    fig.savefig(OUT / "sweep.pdf")
    plt.close(fig)
    symmetry_maps()


if __name__ == "__main__":
    main()
