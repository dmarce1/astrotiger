"""Plot the radial means at t=0.1 and cumulative step savings."""
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

out = Path("results")
data = np.genfromtxt(out / "profiles.csv", names=True, delimiter=",")
steps = np.genfromtxt(out / "steps.csv", names=True, delimiter=",")
colors = {"hll": "#006b85", "hllc": "#c74d1f"}
ink, slate, grid = "#112e41", "#455f70", "#dbe4e9"
mpl.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "text.color": ink,
                     "axes.labelcolor": slate, "xtick.color": slate, "ytick.color": slate,
                     "axes.spines.right": False, "axes.spines.top": False,
                     "axes.spines.left": False, "axes.edgecolor": grid, "pdf.fonttype": 42})
fig, axes = plt.subplots(2, 2, figsize=(12.5, 8.9))
fig.subplots_adjust(left=.086, right=.958, top=.774, bottom=.086, wspace=.29, hspace=.56)
fig.text(.053, .936, "Sedov blast  |  Effect of the density bound", weight="bold", fontsize=21)
fig.text(.055, .893, "Helmholtz EOS    /    64 × 64 cells    /    third-order DG    /    "
         "cell means averaged in radial bins of width 1/64 at t = 0.1", fontsize=11.5, color=slate)

for ax, title in zip(axes.flat, ["Full radial profile", "Density through the shell",
                                 "Interior density on a log scale", "Cumulative steps saved"]):
    ax.grid(axis="y", color=grid, lw=.85)
    ax.set_axisbelow(True)
    ax.tick_params(axis="both", length=0, pad=6)
    ax.set_title(title, fontsize=14, weight="bold", loc="left", pad=12)
    ax.set_xlabel("Radius", labelpad=5)
    ax.set_ylabel("Density", labelpad=6)

for solver, color in colors.items():
    for kind, label, style in [("control", "original", (0, (4, 2))), ("bounded", "bounded", "-")]:
        key = kind + "_" + solver
        for ax in list(axes.flat)[:3]:
            ax.plot(data["mean_r"], data[key], lw=2 if kind == "bounded" else 1.7,
                    color=color, ls=style, label=f"{solver.upper()}  {label}",
                    marker="o" if ax is axes[0, 1] and kind == "bounded" else None,
                    markersize=4, alpha=1 if kind == "bounded" else .72)
    saved = steps["control_" + solver] - steps["bounded_" + solver]
    ax = axes[1, 1]
    ax.plot(steps["time"], saved, color=color, lw=2.2)
    ax.scatter(.1, saved[-1], color=color, s=28)
    ax.text(.103, saved[-1], f'{int(saved[-1])}', color=color, va="center", weight="bold", fontsize=11)

axes[0, 0].set(xlim=(0, .71), ylim=(0, 3.55), yticks=[0, 1, 2, 3])
axes[0, 1].set(xlim=(.225, .355), ylim=(0, 3.55), yticks=[0, 1, 2, 3])
axes[1, 0].set(yscale="log", xlim=(0, .205), ylim=(.006, .2))
axes[1, 0].yaxis.set_major_locator(FixedLocator([.01, .02, .05, .1, .2]))
axes[1, 0].yaxis.set_minor_locator(NullLocator())
axes[1, 0].yaxis.set_major_formatter(FuncFormatter(lambda v, p: f"{v:g}"))
axes[1, 0].set_xticks([0, .05, .10, .15, .20])
axes[1, 1].set(xlim=(0, .113), xlabel="Simulation time", ylabel="Original steps − bounded steps")
axes[1, 1].axhline(0, lw=.8, color=slate)
fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper left", ncol=4,
           bbox_to_anchor=(.044, .872), frameon=False, handlelength=3.5, columnspacing=2.7)
fig.savefig(out / "density.png", dpi=155)
fig.savefig(out / "density.pdf")
