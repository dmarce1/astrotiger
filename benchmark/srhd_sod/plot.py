"""Plot one of the two mirror-image Riemann fans and a refined density detail."""
import argparse
from pathlib import Path

import matplotlib as mpl
import numpy as np

from compare import CONTACT_X, FRONTS, SHOCK_X, SOLVERS, compare, exact, numerical

mpl.use("Agg")
import matplotlib.pyplot as plt

INK = "#162c43"
MUTED = "#51697e"
BLUE = "#1769ac"
ORANGE = "#d85518"


def plot(directory):
    profiles = compare(directory)
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10.5, "text.color": INK,
        "axes.labelcolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED,
        "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#c3d0da",
        "axes.axisbelow": True, "xtick.major.size": 0, "ytick.major.size": 0,
        "axes.titlelocation": "left", "axes.titleweight": "bold", "axes.titlepad": 10,
    })
    fig, axes = plt.subplots(2, 2, figsize=(12, 7.5))
    fig.subplots_adjust(left=.068, right=.977, top=.803, bottom=.093, hspace=.43, wspace=.16)
    fig.text(.066, .938, "Relativistic Sod shock tube", fontsize=21, weight="bold")
    fig.text(.067, .891, r"$\gamma=5/3$    ·    $t=0.125$    ·    $c=1$    ·    Periodic square, left wave pattern",
             color=MUTED, fontsize=11.5)
    edges = np.sort(np.r_[np.linspace(0, .5, 1001), FRONTS, np.nextafter(FRONTS, 0)])
    reference = exact(edges)
    traces = {}
    for width in (64, 256):
        # Approach each cell face from both sides so DG jumps stay visible.
        x = (np.arange(width // 2)[:, None] + np.linspace(0, 1 - 1e-10, 21)) / width
        x = x.ravel()
        traces[width] = x, [numerical(profiles[width, solver], x) for solver in SOLVERS]

    panels = [
        (0, 64, "Rest density  ρ", (0.08, 1.09)),
        (0, 256, "Rest density  ρ   ·   detail", (0.09, .59)),
        (2, 64, "Pressure  p", (.05, 1.08)),
        (1, 64, "Velocity  vₓ", (-.025, .5)),
    ]
    for ax, (field, width, title, limits) in zip(axes.flat, panels):
        detail = width == 256
        ax.set_title(title, fontsize=12.5)
        ax.text(1, 1.046, f"{width}² cells", transform=ax.transAxes, ha="right", va="bottom",
                color=MUTED, fontsize=10.5)
        ax.set_xlim((.262, .382) if detail else (.105, .416))
        ax.set_ylim(limits)
        ax.set_xticks(np.arange(.27, .39, .02) if detail else np.arange(.1, .41, .05)[1:])
        ax.grid(axis="y", color="#e5ecf1", lw=.85)
        for x0 in (CONTACT_X, SHOCK_X):
            ax.axvline(x0, color="#bbc9d3", linestyle=":", lw=1.1)
        if detail:
            for x0, name in [(CONTACT_X, "Contact"), (SHOCK_X, "Shock")]:
                ax.text(x0, .556, name, color=MUTED, ha="center", va="center", fontsize=10,
                        bbox={"facecolor": "white", "edgecolor": "none", "pad": 1})
        else:
            ax.axvspan(*FRONTS[:2], color="#eff4f8", zorder=-1)
            if field == 0:
                ax.text(np.mean(FRONTS[:2]), 1.04, "Fan", color=MUTED, ha="center", fontsize=10)
        x, (hll, hllc) = traces[width]
        ax.plot(x, hll[field], label="HLL", lw=2.5, color=BLUE)
        ax.plot(x, hllc[field], label="HLLC", color=ORANGE, lw=2.1, linestyle=(0, (4, 2)))
        ax.plot(edges, reference[field], label="Exact", color="#17202a", lw=1.15)
        if field:
            ax.set_xlabel("Position  x", labelpad=6)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper right", bbox_to_anchor=(.987, .966), frameon=False,
               ncols=3, fontsize=11.5, handlelength=2.4, columnspacing=1.45)
    fig.savefig(directory / "profiles.png", dpi=175)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    plot(parser.parse_args().directory)
