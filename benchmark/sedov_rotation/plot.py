"""Plot the fixed and rotating spherical means on common scales at all four resolutions."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, MultipleLocator
import numpy as np

BLUE, ORANGE, PURPLE = "#115686", "#d45513", "#633d8d"
COLORS = (BLUE, ORANGE, "#087b60", PURPLE)
INK, MUTED, GRID = "#16283b", "#475e71", "#dce5eb"
HERE = Path(__file__).resolve().parent


def read_pairs(path):
    data = np.loadtxt(path, skiprows=1, delimiter=",")
    if data.shape != (200 * len(COLORS), 5) or not np.isfinite(data).all():
        raise ValueError("Expected four complete profiles of 200 radii each")
    for level in range(1, len(COLORS) + 1):
        radius, fixed, rotating, delta = data[data[:, 0] == level, 1:].T
        np.testing.assert_array_equal(radius, np.arange(1, 201) / 400)
        np.testing.assert_allclose(rotating - fixed, delta, rtol=0, atol=5e-15)
        if min(fixed.min(), rotating.min()) <= 0:
            raise ValueError("Nonpositive density")
        yield radius, fixed, rotating, delta


def draw(pairs, output):
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 12, "text.color": INK,
        "axes.labelcolor": INK, "axes.spines.top": False, "axes.spines.right": False,
        "axes.spines.left": False, "axes.edgecolor": "#aebdcb", "axes.axisbelow": True,
        "xtick.color": MUTED, "ytick.color": MUTED, "pdf.fonttype": 42,
    })
    fig, axes = plt.subplots(2, len(pairs), sharex=True, sharey="row", figsize=(16, 6.7),
                             gridspec_kw={"height_ratios": [3.1, 1.2], "hspace": .16, "wspace": .14})
    fig.subplots_adjust(left=.079, right=.98, top=.756, bottom=.136)
    fig.text(.043, .921, "3D Sedov blast", fontsize=22, weight="bold")
    fig.text(.043, .865, "Spherical mean density   ·   t = 0.01   ·   16³ base mesh", color=MUTED,
             fontsize=13)

    for j, (radius, fixed, rotating, delta) in enumerate(pairs):
        upper, lower = axes[:, j]
        levels = "1 level" if j == 0 else f"{j+1} levels"
        upper.set_title(f"{levels}   ·   {32 << j}³ locally", fontsize=13.6,
                        weight="bold", loc="left", pad=10)
        upper.plot(radius, fixed, color=BLUE, lw=2.9, label="Fixed grid")
        upper.plot(radius, rotating, color=ORANGE, lw=2.5, ls=(0, (4, 2.3)),
                   label="90° about (1, 1, 1)")
        lower.axhline(0, lw=1.0, color=MUTED)
        lower.fill_between(radius, delta, 0, color=PURPLE, alpha=.13)
        lower.plot(radius, delta, color=PURPLE, lw=2.0)
        print(f"{levels}   fixed {fixed.max():.7f} at {radius[fixed.argmax()]:.4f}"
              f"   rotating {rotating.max():.7f} at {radius[rotating.argmax()]:.4f}"
              f"   peak deficit {100*(1-rotating.max()/fixed.max()):.4f}%"
              f"   max |difference| {abs(delta).max():.7f} at {radius[abs(delta).argmax()]:.4f}")

    for a in axes.flat:
        a.set_xlim(0, .307)
        a.xaxis.set_major_locator(MultipleLocator(.1))
        a.grid(color=GRID, lw=.8)
        a.tick_params(length=0, pad=7, labelsize=11)
    peak = max(max(p[1].max(), p[2].max()) for p in pairs)
    limit = 1.15 * max(abs(p[3]).max() for p in pairs)
    axes[0, 0].set_ylim(0, 1.12*peak)
    axes[1, 0].set_ylim(-limit, limit)
    axes[0, 0].yaxis.set_major_locator(MaxNLocator(6, steps=[1, 2, 2.5, 5, 10]))
    axes[1, 0].yaxis.set_major_locator(MaxNLocator(4, steps=[1, 2, 2.5, 5, 10], symmetric=True))
    axes[0, 0].set_ylabel(r"Mean density  $\langle\rho\rangle$", labelpad=12)
    axes[1, 0].set_ylabel("Rotating\n− fixed", labelpad=12)
    fig.align_ylabels()
    fig.text(.535, .046, "Radius from the blast center  (code units)", ha="center", fontsize=12.5)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, bbox_to_anchor=(.98, .935), loc="upper right",
               ncol=2, frameon=False, fontsize=12.6, handlelength=3.0)
    output.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(output / f"sedov_rotation.{ext}", dpi=170, facecolor="white")
    plt.close(fig)

    # Compare refinement levels on one set of axes over the entire sampled sphere.
    fig, ax = plt.subplots(figsize=(10, 5.9))
    fig.subplots_adjust(left=.11, right=.96, top=.78, bottom=.14)
    fig.text(.06, .905, "3D Sedov blast", fontsize=21, weight="bold")
    fig.text(.06, .844, "Spherical mean density   ·   t = 0.01   ·   16³ base mesh   ·   Rotation about (1, 1, 1)",
             color=MUTED, fontsize=12.5)
    for j, (radius, fixed, rotating, _) in enumerate(pairs):
        color = COLORS[j]
        label = f"{32 << j}³"
        ax.plot(radius, fixed, color=color, lw=2.2, label=f"{label}   Fixed")
        ax.plot(radius, rotating, color=color, lw=2.15, ls=(0, (4, 2.3)),
                label=f"{label}   90°")
    ax.set(xlim=(0, .5), ylim=(0, 1.08*peak))
    ax.set_xlabel("Radius from the blast center  (code units)", labelpad=8)
    ax.set_ylabel(r"Mean density  $\langle\rho\rangle$", labelpad=8)
    ax.tick_params(length=0, pad=7, labelsize=11)
    ax.grid(color=GRID, lw=.8)
    handles, labels = ax.get_legend_handles_labels()
    order = [*range(0, len(handles), 2), *range(1, len(handles), 2)]
    ax.legend([handles[i] for i in order], [labels[i] for i in order],
              loc="upper right", title="Finest local resolution", frameon=False,
              fontsize=11, handlelength=3, ncol=2, labelspacing=.55)
    for ext in ("png", "pdf"):
        fig.savefig(output / f"overlay.{ext}", dpi=170, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path, default=HERE / "profiles.csv")
    parser.add_argument("--output", type=Path, default=Path.cwd())
    args = parser.parse_args()
    draw(list(read_pairs(args.csv)), args.output)
