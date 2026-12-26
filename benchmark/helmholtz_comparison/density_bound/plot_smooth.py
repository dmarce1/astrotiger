"""Compare the three eight-neighbor variants and track the new runs by RK step."""
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import LogLocator, NullLocator, PercentFormatter

out = Path("results")
profile = np.genfromtxt(out / "profiles.csv", delimiter=",", names=True)
styles = {
    "eight": ("Density only", "#007382", (0, (5, 2)), "^"),
    "common": ("Common factor", "#c65421", (0, (2, 1.5)), "s"),
    "smooth": ("Smooth coupling (1%)", "#52339d", "-", "o"),
}
ink, slate, grid = "#112e41", "#455f70", "#dbe4e9"
mpl.rcParams.update({"font.size": 11, "text.color": ink, "axes.labelcolor": slate,
                     "xtick.color": slate, "ytick.color": slate, "axes.spines.right": False,
                     "axes.spines.top": False, "axes.spines.left": False,
                     "axes.edgecolor": grid, "pdf.fonttype": 42})
fig, axes = plt.subplots(3, 2, figsize=(12, 10.3), sharey="row",
                         gridspec_kw={"height_ratios": [1, 1, .95]})
fig.subplots_adjust(left=.103, right=.966, top=.795, bottom=.08, wspace=.14, hspace=.56)
fig.text(.055, .946, "Sedov blast  |  Smooth limiting of momentum and energy",
         weight="bold", fontsize=19)
fig.text(.057, .906, "Helmholtz EOS    /    64 × 64 cells    /    P2 DG    /    8 neighbors    /    "
         "radial means at t = 0.1", fontsize=11.5, color=slate)

for ax in axes.flat:
    ax.grid(axis="y", color=grid, lw=.85)
    ax.set_axisbelow(True)
    ax.tick_params(axis="both", length=0, pad=6)

for col, solver in enumerate(("hll", "hllc")):
    shell, delta, symmetry = axes[:, col]
    shell.set_title(solver.upper(), fontsize=15, weight="bold", loc="left", pad=12)
    shell.set(xlabel="Radius", xlim=(.21, .36), ylim=(0, 3.5), yticks=[0, 1, 2, 3])
    delta.set(xlabel="Radius", xlim=(0, .38), xticks=np.arange(8) / 20)
    delta.yaxis.set_major_formatter(PercentFormatter(xmax=100, decimals=0))
    delta.axhspan(-.1, .1, color=slate, lw=0)
    delta.axvspan(9 / 64, 10 / 64, color="#f8e8bd", zorder=-1)
    for kind, (label, color, ls, marker) in styles.items():
        rho = profile[kind + "_" + solver]
        line = dict(color=color, ls=ls, lw=2.15 if kind == "smooth" else 1.8)
        shell.plot(profile["mean_r"], rho, **line, label=label, marker=marker,
                   ms=5, mfc=color if kind == "smooth" else "white", mew=1.2)
        delta.plot(profile["mean_r"], 100 * (rho / profile["control_" + solver] - 1), **line)

    # Two initial checks, then RK1, RK2, RK3 and the final combination. No retries.
    history = np.loadtxt(out / f"smooth_{solver}_symmetry.csv", delimiter=",", skiprows=1)
    errors = history[2:, 1:].reshape(-1, 4, 3).max(axis=1)
    steps = 1 + np.arange(len(errors))
    symmetry.set(yscale="log", xlabel="Accepted step", xlim=(0, steps[-1]))
    symmetry.yaxis.set_major_locator(LogLocator(base=10, numticks=6))
    symmetry.yaxis.set_minor_locator(NullLocator())
    for y, label, color in [(errors[:, 1:].max(axis=1), "Axis reflection", "#8f439c"),
                            (errors[:, 0], "Swap x and y", "#215d98")]:
        symmetry.plot(steps, np.where(y > 0, y, np.nan), color=color, lw=1.1, label=label)
    symmetry.legend(frameon=False, fontsize=9, loc="upper left", ncol=2, bbox_to_anchor=(0, 1.19))

axes[0, 0].set_ylabel("Shell density")
axes[1, 0].set_ylabel("Density change vs.\noriginal run")
axes[2, 0].set_ylabel("Smooth run only\nMax. density mismatch")
fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper left", ncol=3,
           bbox_to_anchor=(.045, .89), frameon=False, handlelength=3.5, columnspacing=2.5)
fig.savefig(out / "smooth.png", dpi=140)
fig.savefig(out / "smooth.pdf")
