"""Render direct comparisons using the archived bins and all per-step peaks."""
import csv

import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np


def read(file):
    with open(file + ".csv") as stream:
        return list(csv.DictReader(stream))


def data(table, key):
    return np.array([float(row[key]) for row in table])


profiles = read("profiles")
steps = read("steps")
r = data(profiles, "r")
# Use the same radial extent for the density and difference panels.
in_view = r <= 0.42
colors = ["#b75023", "#006da0"]
ink = "#193447"
fig, ax = plt.subplots(3, 2, figsize=(11, 8.6), gridspec_kw={"height_ratios": [1.1, .68, 1]})
fig.subplots_adjust(left=.088, right=.975, top=.849, bottom=.085, hspace=.46, wspace=.23)
fig.text(.045, .949, "Sedov with a safeguarded Saha inversion", fontsize=18, color=ink, weight="bold")
fig.text(.045, .91, "64²   /   carbon-12   /   Coulomb off   /   ε = 0.00316228   /   final time 0.1",
         color="#476474", fontsize=11)
for j, solver in enumerate(("hll", "hllc")):
    density, difference, error = ax[:, j]
    density.set_title(solver.upper(), loc="left", color=ink, fontsize=14, weight="bold")
    for n, (model, label) in enumerate([("off", "Previous"), ("guard", "Safeguarded")]):
        key = model + "_" + solver
        values = data(profiles, key)
        trace = [s for s in steps if s["case"] == key]
        style = dict(color=colors[n], ls="-" if n else "--", lw=1.5 if n else 2.2, label=label)
        density.plot(r[in_view], values[in_view], **style)
        error.semilogy(data(trace, "time"), data(trace, "peak"), **style)
    density.set_ylim(-.06, 3.34)
    change = data(profiles, "guard_" + solver) - data(profiles, "off_" + solver)
    difference.axhline(0, color="#687684", lw=.7)
    difference.plot(r[in_view], change[in_view], ".-", color=ink, ms=4, lw=1.2)
    difference.yaxis.set_major_locator(MaxNLocator(4, symmetric=True))
    for p in (density, difference):
        p.set_xlim(0, .42)
        p.set_xticks([0, .1, .2, .3, .4])
    difference.set_xlabel("Radius")
    error.set_xlim(0, .1)
    error.set_ylim(1.e-16, 1.)
    error.set_yticks([1.e-16, 1.e-12, 1.e-8, 1.e-4, 1.])
    error.set_xlabel("Time")
    for p in ax[:,j]:
        p.spines[["top", "right"]].set_visible(False)
        p.spines[["left", "bottom"]].set_color("#a8b8c3")
        p.grid(axis="y", alpha=.25)
        p.tick_params(length=0, labelsize=9, pad=4)
ax[0,0].set_ylabel("Annular mean density")
ax[1,0].set_ylabel("New − previous")
ax[2,0].set_ylabel("Peak symmetry error\nper time step")
fig.legend(*ax[0,0].get_legend_handles_labels(), loc="upper right", bbox_to_anchor=(.98,.965),
           frameon=False, fontsize=11, ncol=2)
fig.savefig("comparison.png", dpi=160)
