"""Complement the overlaid radiation profiles with same-scale 2D maps."""
from pathlib import Path
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from radiation import INK, COLORS, reshape, triplet


def render(data, out):
    rows = [
        ("crossing_beams", "Crossing beams", (0, 4, 0, 1)),
        ("single_shadow", "Single shadow", (-.5, .5, -.3, .3)),
        ("double_shadow", "Double shadow", (-.5, .5, -.3, .3)),
        ("line_source", "Scattering line source", (-2, 2, -2, 2)),
    ]
    fig = plt.figure(figsize=(12.6, 11.6), layout="constrained")
    fig.suptitle("Radiation energy density on the final mesh", fontsize=19, color=INK)
    grid = fig.add_gridspec(4, 4, width_ratios=[1, 1, 1, .045],
                            height_ratios=[.86, 1.49, 1.49, 2.05])
    for i, (base, title, extent) in enumerate(rows):
        fields = triplet(data, base)
        vmax = max(t["E"].max() for t in fields)
        for k, t in enumerate(fields):
            ax = fig.add_subplot(grid[i, k])
            if i == 0:
                ax.set_title(f"M{k + 1}", color=COLORS[k], fontsize=16, fontweight="bold")
            e = reshape(t, "E")
            image = ax.imshow(e.T if i == 0 else e, origin="lower", extent=extent,
                              cmap="magma", vmin=0, vmax=vmax, interpolation="nearest")
            if i == 3:
                ax.set_xlim(-1.45, 1.45)
                ax.set_ylim(-1.45, 1.45)
                ax.set_xticks([-1, 0, 1])
                ax.set_yticks([-1, 0, 1])
                ax.add_patch(plt.Circle((0, 0), 1, ls="--", lw=.9, fill=False, color="white"))
            if k == 0:
                ax.set_ylabel(title + ("\nx" if i == 0 else "\ny"), color=INK, fontsize=10)
            ax.set_xlabel("y" if i == 0 else "x", color=INK, fontsize=9, labelpad=1)
            ax.tick_params(colors=INK, labelsize=9, length=3)
        bar = fig.colorbar(image, cax=fig.add_subplot(grid[i, 3]))
        bar.ax.tick_params(labelsize=9)
        bar.set_label("E", rotation=0, color=INK)
    fig.savefig(out, dpi=165, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    render(args.data, args.out)
