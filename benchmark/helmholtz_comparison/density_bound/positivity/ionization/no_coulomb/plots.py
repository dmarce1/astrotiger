"""Draw the carbon study and differences on the same physical axes."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MaxNLocator

published = Path(__file__).resolve().parent.parent


def rows(file):
    with open(file) as f:
        return list(csv.DictReader(f))


def column(data, name):
    return np.array([float(row[name]) for row in data])


models = [("full", "Fully ionized", "#677588", (0, (1, 2))),
          ("saha", "Saha with Coulomb", "#be571b", (0, (5, 3))),
          ("off", "Saha without Coulomb", "#006b72", "-")]
solvers = ("hll", "hllc")
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.spines.left": False,
                     "axes.spines.bottom": False, "text.color": "#172a42",
                     "axes.labelcolor": "#172a42", "xtick.color": "#314a60",
                     "ytick.color": "#314a60"})


def panel(title, subtitle, height, ratios):
    fig, axes = plt.subplots(len(ratios), 2, figsize=(10, height), sharey="row",
                             gridspec_kw={"height_ratios": ratios}, squeeze=False)
    fig.subplots_adjust(left=.128, right=.97, top=1-1.65/height, bottom=.65/height,
                        wspace=.14, hspace=.44)
    fig.text(.067, 1-.33/height, title, fontsize=16, weight="bold")
    fig.text(.067, 1-.61/height, subtitle, fontsize=10.4)
    for ax in axes.flat:
        ax.grid(axis="y", color="#e2e9f0", linewidth=.8)
        ax.tick_params(length=0, pad=6)
    for ax, solver in zip(axes[0], solvers):
        ax.set_title(solver.upper(), fontsize=12, weight="bold", loc="left", pad=8)
    return fig, axes


def finish(fig, axes, height, filename):
    fig.legend(*axes[0, 0].get_legend_handles_labels(), ncol=3,
               bbox_to_anchor=(.055, 1-.75/height), loc="upper left",
               frameon=False, handlelength=3, columnspacing=2.3)
    fig.savefig(filename, dpi=165)
    plt.close(fig)


def density():
    data = rows("profiles.csv")
    r = column(data, "r")
    fig, axes = panel("Carbon Sedov density at t = 0.1",
                      "Each point averages the cells in a radial bin of width 1/64.", 8, [1, .75, .85])
    interior_max = max(column(data, k + "_" + s)[r < .20].max() for k, *_ in models for s in solvers)
    for i, solver in enumerate(solvers):
        a, b, c = axes[:, i]
        for key, label, color, dash in models:
            p = column(data, key + "_" + solver)
            for ax in (a, b):
                ax.plot(r, p, label=label, color=color, ls=dash, lw=1.5,
                        marker={"full": "s", "saha": "o", "off": "o"}[key],
                        mfc="none" if key != "off" else color,
                        ms={"full": 7, "saha": 5, "off": 2.8}[key])
        d = column(data, "off_" + solver) - column(data, "saha_" + solver)
        c.axhline(0, color="#64758b", lw=.9)
        c.plot(r, d, color="#006b72", marker="o", ms=3, lw=1.6)
        a.set(xlim=(0, .41), ylim=(0, None))
        b.set(xlim=(0, .19), ylim=(0, 1.08*interior_max))
        c.set(xlim=(0, .41), xlabel="Radius")
        for ax in (a, b, c):
            ax.xaxis.set_major_locator(MaxNLocator(6))
            ax.yaxis.set_major_locator(MaxNLocator(5))
    axes[0, 0].set_ylabel("Mean density")
    axes[1, 0].set_ylabel("Interior density")
    axes[2, 0].set_ylabel("Saha difference\noff − on")
    finish(fig, axes, 8, "density.png")


def symmetry():
    data = rows(published / "steps.csv") + rows("steps.csv")
    fig, axes = panel("Loss of density symmetry during the blast",
                      "Largest absolute cell-mean mismatch across two reflections and the diagonal.", 6.8, [1, .82])
    top = 1.08 * max(column(data, "peak"))
    for i, solver in enumerate(solvers):
        a, b = axes[:, i]
        for key, label, color, dash in models:
            selected = [d for d in data if d["case"] == key + "_" + solver]
            x = column(selected, "time")
            y = column(selected, "peak")
            a.plot(x, y, color=color, ls=dash, lw=1.45, label=label)
            b.plot(x, np.where(y > 0, y, np.nan), color=color, ls=dash, lw=1.45)
        a.set(xlim=(0, .10), ylim=(0, top))
        b.set(xlim=(0, .03), yscale="log", ylim=(1.e-16, 1), xlabel="Simulation time")
        b.set_yticks([1.e-16, 1.e-12, 1.e-8, 1.e-4, 1])
    axes[0, 0].set_ylabel("Peak error per step")
    axes[1, 0].set_ylabel("Early evolution")
    finish(fig, axes, 6.8, "symmetry.png")


if __name__ == "__main__":
    density()
    symmetry()
