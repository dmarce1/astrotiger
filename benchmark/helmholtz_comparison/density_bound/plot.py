"""Compare the three radial profiles and step histories for each flux."""
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import PercentFormatter

out = Path("results")
data = np.genfromtxt(out / "profiles.csv", names=True, delimiter=",")
steps = np.genfromtxt(out / "steps.csv", names=True, delimiter=",")
styles = {
    "control": ("Original", "#526374", (0, (2, 2)), "s"),
    "bounded": ("4 face neighbors", "#bf5422", (0, (5, 2)), "^"),
    "eight": ("8 neighbors", "#006d80", "-", "o"),
}
ink, slate, grid = "#112e41", "#455f70", "#dbe4e9"
mpl.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "text.color": ink,
                     "axes.labelcolor": slate, "xtick.color": slate, "ytick.color": slate,
                     "axes.spines.right": False, "axes.spines.top": False,
                     "axes.spines.left": False, "axes.edgecolor": grid, "pdf.fonttype": 42})
fig, axes = plt.subplots(3, 2, figsize=(12.2, 10.5), sharey="row",
                         gridspec_kw={"height_ratios": [1.3, 1, .9]})
fig.subplots_adjust(left=.092, right=.966, top=.795, bottom=.07, wspace=.16, hspace=.5)
fig.text(.055, .946, "Sedov blast  |  Density bounds with four and eight neighbors",
         weight="bold", fontsize=20)
fig.text(.057, .906, "Helmholtz EOS    /    64 × 64 cells    /    P2 DG    /    "
         "radial bins of width 1/64 at t = 0.1", fontsize=11.5, color=slate)

for ax in axes.flat:
    ax.grid(axis="y", color=grid, lw=.85)
    ax.set_axisbelow(True)
    ax.tick_params(axis="both", length=0, pad=6)
    ax.set_xlabel("Radius", labelpad=5)
for col, solver in enumerate(("hll", "hllc")):
    shell, change, saved = axes[:, col]
    shell.set_title(solver.upper(), fontsize=15, weight="bold", loc="left", pad=12)
    shell.set(xlim=(.21, .36), ylim=(0, 3.45), yticks=[0, 1, 2, 3])
    change.set(xlim=(0, .38), xticks=np.arange(8) / 20)
    change.yaxis.set_major_formatter(PercentFormatter(xmax=100, decimals=0))
    saved.margins(y=.14)
    saved.set(xlim=(0, .112), xlabel="Simulation time", xticks=np.arange(6) / 50)
    for ax in (change, saved):
        ax.axhline(0, color=slate, lw=.9)
    base = "control_" + solver
    for kind, (label, color, style, marker) in styles.items():
        key = kind + "_" + solver
        line = dict(color=color, ls=style, lw=2.2 if kind == "eight" else 1.8)
        shell.plot(data["mean_r"], data[key], **line, label=label, marker=marker,
                   ms=5, mfc=color if kind == "eight" else "white", mew=1.2)
        if kind == "control":
            continue
        change.plot(data["mean_r"], 100 * (data[key] / data[base] - 1), **line)
        gain = steps[base] - steps[key]
        saved.plot(steps["time"], gain, **line)
        saved.scatter(.1, gain[-1], color=color, s=25, marker=marker)
        saved.text(.103, gain[-1], f"{gain[-1]:.0f}", color=color,
                   va="bottom" if kind == "bounded" else "top",
                   weight="bold", fontsize=11)

axes[0, 0].set_ylabel("Shell density")
axes[1, 0].set_ylabel("Density change\nfrom original")
axes[2, 0].set_ylabel("Steps saved\nvs. original")
fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper left", ncol=3,
           bbox_to_anchor=(.046, .89), frameon=False, handlelength=3.5, columnspacing=2.7)
fig.savefig(out / "density.png", dpi=150)
fig.savefig(out / "density.pdf")
