"""Compare the original, density-only and common-factor Sedov profiles."""
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator, PercentFormatter

out = Path("results")
data = np.genfromtxt(out / "profiles.csv", delimiter=",", names=True)
styles = {
    "control": ("Original", "#566574", (0, (2, 2)), "s"),
    "eight": ("8 neighbors, density only", "#006d80", (0, (5, 2)), "^"),
    "common": ("8 neighbors, all fields", "#bd461a", "-", "o"),
}
ink, slate, grid, shade = "#112e41", "#455f70", "#dbe4e9", "#f8e8bd"
mpl.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "text.color": ink,
                     "axes.labelcolor": slate, "xtick.color": slate, "ytick.color": slate,
                     "axes.spines.right": False, "axes.spines.top": False,
                     "axes.spines.left": False, "axes.edgecolor": grid, "pdf.fonttype": 42})
fig, axes = plt.subplots(3, 2, figsize=(12, 10.3), sharey="row",
                         gridspec_kw={"height_ratios": [1, 1, .95]})
fig.subplots_adjust(left=.094, right=.968, top=.796, bottom=.077, wspace=.14, hspace=.51)
fig.text(.055, .946, "Sedov blast  |  Sharing the density limiter across fields",
         weight="bold", fontsize=20)
fig.text(.057, .906, "Helmholtz EOS    /    64 × 64 cells    /    P2 DG    /    "
         "radial means at t = 0.1    /    shaded bin at r ≈ 0.15", fontsize=11.5, color=slate)

for ax in axes.flat:
    ax.grid(axis="y", color=grid, lw=.85)
    ax.set_axisbelow(True)
    ax.tick_params(axis="both", length=0, pad=6)
    ax.set_xlabel("Radius", labelpad=5)

for col, solver in enumerate(("hll", "hllc")):
    shell, interior, delta = axes[:, col]
    shell.set_title(solver.upper(), fontsize=15, weight="bold", loc="left", pad=12)
    shell.set(xlim=(.21, .36), ylim=(0, 3.55), yticks=[0, 1, 2, 3])
    interior.set(xlim=(0, .21), xticks=np.arange(5) / 20, yscale="log", ylim=(.006, .22))
    interior.yaxis.set_major_locator(FixedLocator([.01, .02, .05, .1, .2]))
    interior.yaxis.set_minor_locator(NullLocator())
    interior.yaxis.set_major_formatter(FuncFormatter(lambda x, p: f"{x:g}"))
    delta.set(xlim=(0, .38), xticks=np.arange(8) / 20)
    delta.yaxis.set_major_formatter(PercentFormatter(xmax=100, decimals=0))
    delta.axhline(0, color=slate, lw=.9)
    for ax in (interior, delta):
        ax.axvspan(9 / 64, 10 / 64, color=shade, zorder=-1)
    for kind, (label, color, style, marker) in styles.items():
        rho = data[kind + "_" + solver]
        line = dict(color=color, ls=style, lw=2.25 if kind == "common" else 1.8)
        shell.plot(data["mean_r"], rho, **line, label=label, marker=marker,
                   ms=5, mfc=color if kind == "common" else "white", mew=1.2)
        interior.plot(data["mean_r"], rho, **line)
        if kind != "control":
            delta.plot(data["mean_r"], 100 * (rho / data["control_" + solver] - 1), **line)

axes[0, 0].set_ylabel("Shell density")
axes[1, 0].set_ylabel("Interior density\n(log scale)")
axes[2, 0].set_ylabel("Density change\nfrom original")
fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper left", ncol=3,
           bbox_to_anchor=(.045, .89), frameon=False, handlelength=3.5, columnspacing=2.5)
fig.savefig(out / "common.png", dpi=145)
fig.savefig(out / "common.pdf")
