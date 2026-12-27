"""Plot the final annular means and the symmetry history of the four runs."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np


def data(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def column(rows, key):
    return np.array([float(row[key]) for row in rows])


root = Path(__file__).resolve().parent.parent
previous = data(root / "steps.csv")
profiles = data(Path("profiles.csv"))
r = column(profiles, "r")
view = r <= 0.42
ink = "#18364a"
controls = "#ae5726"
trial = "#00756b"
plt.rcParams.update({"font.size": 10, "text.color": ink, "axes.labelcolor": ink,
                     "axes.edgecolor": "#a8bac4", "xtick.color": ink, "ytick.color": ink,
                     "axes.spines.top": False, "axes.spines.right": False})
fig, axes = plt.subplots(3, 2, figsize=(11, 8.5), sharey="row",
                         gridspec_kw={"height_ratios": [1, .65, 1.08]})
fig.subplots_adjust(top=.82, bottom=.075, left=.096, right=.968, hspace=.38, wspace=.10)
fig.text(.053, .944, "Sedov with density-only limiting", fontsize=19, weight="bold")
fig.text(.054, .91, "Carbon  /  64 × 64 P2 DG  /  fixed Saha inversion  /  Coulomb off  /  eight neighbors",
         fontsize=11, color="#4f6b78")
maximum = 0
for j, solver in enumerate(("hll", "hllc")):
    density, change, symmetry = axes[:, j]
    density.set_title(solver.upper(), loc="left", color=ink, weight="bold", fontsize=14)
    ref = "guard_" + solver
    new = "density_" + solver
    for key, label, color, ls, width in [(ref, "Smooth coupling (ε = 0.0031623)", controls, "--", 2),
                                         (new, "Density only", trial, "-", 1.55)]:
        density.plot(r[view], column(profiles, key)[view], label=label, c=color, ls=ls, lw=width)
        trace = ([s for s in previous if s["case"] == ref] if key == ref
                 else data(Path(solver + "_steps.csv")))
        symmetry.semilogy(column(trace, "time"), column(trace, "peak"), c=color, ls=ls, lw=width)
        symmetry.scatter(.1, float(trace[-1]["peak"]), color=color, s=14, zorder=3)
    diff = column(profiles, new) - column(profiles, ref)
    maximum = max(maximum, abs(diff).max())
    change.axhline(0, lw=.8, c="#8c9aa3")
    change.plot(r[view], diff[view], ".-", color=ink, ms=4.5, lw=1.2)
    change.yaxis.set_major_locator(MaxNLocator(5, symmetric=True))
    for ax in (density, change):
        ax.set_xlim(0, .42)
        ax.set_xticks(np.arange(5)*.1)
    change.set_xlabel("Radius at t = 0.1")
    symmetry.set_xlim(0, .102)
    symmetry.set_xlabel("Time")
    symmetry.set_ylim(1e-16, 1.)
    symmetry.set_yticks([1e-16, 1e-12, 1e-8, 1e-4, 1.])
    for ax in axes[:, j]:
        ax.grid(axis="y", alpha=.24)
        ax.tick_params(length=0, labelsize=9, pad=4)
axes[1, 0].set_ylim(-1.1*maximum, 1.1*maximum)
axes[0, 0].set_ylabel("Annular mean density")
axes[1, 0].set_ylabel("Density only − smooth")
axes[2, 0].set_ylabel("Peak density mismatch\nper accepted step")
fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper right", ncol=2, frameon=False,
           bbox_to_anchor=(.97, .898), handlelength=3, fontsize=10)
fig.savefig("comparison.png", dpi=165)
