"""Render the MrCharlie CPU comparison from the two published tables."""

import csv
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import LogLocator, NullLocator


HERE = Path(__file__).resolve().parent
STYLES = {
    "mg": dict(color="#cc5721", marker="s", markersize=8, markerfacecolor="white"),
    "mg_multipole": dict(color="#cc5721", marker="s", markersize=8, markerfacecolor="white"),
    "mg_james": dict(color="#6044a5", marker="D", markersize=3.9, linestyle="--"),
    "fmm": dict(color="#00756d", marker="o", markersize=5.5),
}


def table(name):
    with (HERE / name).open() as stream:
        return list(csv.DictReader(stream))


def plot(order, rows):
    fig, axes = plt.subplots(2, 3, figsize=(13, 7.8))
    fig.subplots_adjust(left=.092, right=.98, bottom=.105, top=.795, hspace=.28, wspace=.25)
    ink = "#172f43"
    muted = "#496277"
    title = {2: "Second order", 4: "Fourth order"}[order]
    fig.text(.035, .948, f"{title}   /   Gravity on one MrCharlie CPU core", color=ink,
             fontsize=19, weight="bold", va="top")
    note = "Median time per solve and relative L₂ errors over the full cube."
    if order == 4:
        note += " The 128³ points measure accuracy only."
    fig.text(.035, .878, note, color=muted, fontsize=11)
    legend = [Line2D([], [], label=label, linewidth=2, markeredgewidth=1.5, **STYLES[key])
              for key, label in [("fmm", "FMM"), ("mg", "MG periodic or multipole"),
                                 ("mg_james", "MG James")]]
    fig.legend(handles=legend, loc="upper right", bbox_to_anchor=(.988, .966), ncol=3,
               frameon=False, handlelength=1.8, columnspacing=1.2, fontsize=10)
    for i, (boundary, label) in enumerate([("periodic", "Periodic wave"),
                                            ("isolated", "Isolated sphere")]):
        methods = ("mg", "fmm") if i == 0 else ("mg_multipole", "mg_james", "fmm")
        for j, (key, name) in enumerate([("median_ms", "Solve time (ms)"),
                                         ("phi_l2", "Potential error"),
                                         ("g_l2", "Acceleration error")]):
            ax = axes[i, j]
            widths = [8, 16, 32, 64] + ([128] if order == 4 and j > 0 else [])
            for method in methods:
                points = [r for r in rows if r["boundary"] == boundary and
                          int(r["order"]) == order and r["method"] == method and key in r]
                points.sort(key=lambda r: int(r["n"]))
                values = [float(r[key]) for r in points]
                ax.plot(widths, values, linewidth=1.9, markeredgewidth=1.5, **STYLES[method])
                if j == 0:
                    lo = [y - float(r["min_ms"]) for r, y in zip(points, values)]
                    hi = [float(r["max_ms"]) - y for r, y in zip(points, values)]
                    ax.errorbar(widths, values, yerr=[lo, hi], fmt="none", capsize=2,
                                color=STYLES[method]["color"], linewidth=1, zorder=1)
            ax.set_xscale("log", base=2)
            ax.set_yscale("log")
            ax.yaxis.set_major_locator(LogLocator(numticks=6))
            ax.yaxis.set_minor_locator(NullLocator())
            ax.set_xticks(widths, [f"{w}³" for w in widths])
            ax.set_xlim(8 / 1.22, widths[-1] * 1.22)
            ax.tick_params(colors=muted, labelsize=10, length=0, pad=6)
            ax.grid(axis="y", color="#dfe6ec")
            ax.set_axisbelow(True)
            for spine in ax.spines.values():
                spine.set_visible(False)
            if i == 0:
                ax.set_title(name, fontsize=13, weight="bold", color=ink, pad=11)
            if j == 0:
                ax.set_ylabel(label, fontsize=12, weight="bold", color=ink, labelpad=12)
    fig.text(.036, .025, "Whiskers span the observed timing range. The two isolated MG error "
                         "curves nearly coincide.", color=muted, fontsize=10)
    fig.savefig(HERE / f"order{order}.png", dpi=150, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    data = table("summary.csv") + table("accuracy_128.csv")
    for stencil in (4, 2):
        plot(stencil, data)
