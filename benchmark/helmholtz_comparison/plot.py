"""Plot the compact CSVs in results/ from the benchmark or a new run."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

OUT = Path("results")
INK = "#162d40"
BLUE = "#016da0"
ORANGE = "#cd5119"
GRAY = "#536476"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10, "text.color": INK,
    "axes.labelcolor": GRAY, "axes.titlecolor": INK, "axes.titleweight": "bold",
    "axes.edgecolor": "#bac8d2", "axes.spines.top": False, "axes.spines.right": False,
    "xtick.color": GRAY, "ytick.color": GRAY, "xtick.major.size": 0, "ytick.major.size": 0,
    "axes.axisbelow": True, "pdf.fonttype": 42,
})


def read(name):
    return np.genfromtxt(OUT / (name + ".csv"), names=True, delimiter=",", encoding="utf-8")


def panel(ax, title, xlim, xlabel, ylabel):
    ax.set_title(title, loc="left", pad=12, fontsize=12)
    ax.set(xlim=xlim, xlabel=xlabel, ylabel=ylabel)
    ax.grid(axis="y", color="#e1eaf0", linewidth=0.7)


def curves(ax, data, xkey, zoom=False):
    x = data[xkey]
    if xkey == "x":
        edges = np.arange(65) / 64
        ax.stairs(data["reference_rho"], edges, baseline=None, color=GRAY, lw=1.35)
    ax.plot(x, data["hll_rho"], "--s", color=ORANGE, lw=1.7, ms=5 if zoom else 3.6,
            markerfacecolor="white", markeredgewidth=1.1)
    ax.plot(x, data["hllc_rho"], "-o", color=BLUE, lw=1.5, ms=4.6 if zoom else 2.7)


def main():
    sod = read("sod_profile")
    sedov = read("sedov_profile")
    log = read("sedov_fallback")
    steps = log[log["accepted"] == 1]
    width = read("sod_errors")["contact_width_cells"]
    fig, axs = plt.subplots(2, 2, figsize=(11, 7.5))
    fig.subplots_adjust(top=.822, bottom=.123, left=.077, right=.971, hspace=.56, wspace=.23)
    fig.text(.04, .938, "Helmholtz EOS   /   HLLC and HLL", weight="bold", fontsize=18)
    fig.text(.04, .899, "64 × 64 periodic cells     •     order 3 DG     •     carbon     •     code units",
             color=GRAY, fontsize=10.5)
    fig.legend(handles=[
        Line2D([], [], color=BLUE, marker="o", ms=4, label="HLLC"),
        Line2D([], [], color=ORANGE, ls="--", marker="s", mfc="white", ms=4, label="HLL"),
        Line2D([], [], color=GRAY, lw=1.35, label="Sod reference")],
        ncol=3, loc="upper right", bbox_to_anchor=(.985, .985), frameon=False, columnspacing=1.5)

    a, b, c, d = axs.flat
    panel(a, "Sod at t = 0.125", (0, .5), "Position x  ·  left half of the tube", "Density")
    a.axvspan(.299, .415, color="#eff5f7")
    curves(a, sod, "x")
    a.set_ylim(.08, 1.055)
    panel(b, "Sod contact", (.299, .415), "Position x", "Density")
    curves(b, sod, "x", True)
    b.set_ylim(.225, .515)
    b.text(.04, .92, f"10–90% width     HLLC  {width[1]:.2f} cells     HLL  {width[0]:.2f} cells",
           transform=b.transAxes, fontsize=9)
    panel(c, "Sedov at t = 0.1", (0, .45), "Radius r", "Mean density in annulus")
    curves(c, sedov, "mean_r", True)
    c.set_ylim(bottom=-.08)
    c.set_xticks(np.arange(0, .46, .1))
    panel(d, "Sedov fallback by step", (0, .1), "Simulation time at start of step",
          "HLL fallbacks per step")
    d.vlines(steps["t_start"], 0, steps["fallback"], color=BLUE, linewidth=.95)
    d.set_ylim(0, 1.24 * max(steps["fallback"]))
    d.text(.04, .91, f'{int(steps["fallback"].sum()):,} fallbacks in '
           f'{np.count_nonzero(steps["fallback"]):,} of {len(steps):,} steps',
           transform=d.transAxes, fontsize=9.5)
    fig.text(.04, .025, "Each step evaluates 98,304 face points. Sod had no HLLC fallbacks."
             "    Sedov bins are one cell wide.", color=GRAY, fontsize=9.5)
    fig.savefig(OUT / "comparison.png", dpi=165)
    fig.savefig(OUT / "comparison.pdf")
    plt.close(fig)


if __name__ == "__main__":
    main()
