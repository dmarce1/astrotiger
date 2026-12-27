"""Plot the fourth-order targets against the matched current controls."""

import csv
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter


ROOT = Path(__file__).resolve().parent
WIDTHS = (8, 16, 32, 64)
NAVY = "#152f49"
TEAL = "#01756c"
ORANGE = "#bf4a15"
BLUE = "#2068b2"
PURPLE = "#804993"
GRAY = "#708296"


def read(file):
    with file.open() as stream:
        return {(row["boundary"], int(row["n"]), row["method"]): row
                for row in csv.DictReader(stream) if row["order"] == "4"}


def main():
    current = read(ROOT / "tuned/results.csv")
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.8), sharex=True, sharey="row",
                             gridspec_kw={"height_ratios": (1.45, 1)})
    fig.subplots_adjust(left=.095, right=.975, bottom=.14, top=.79, wspace=.095, hspace=.14)
    fig.text(.045, .945, "Gravity at fourth-order multigrid accuracy", color=NAVY,
             fontsize=20, weight="bold")
    fig.text(.045, .902, "MrCharlie  /  One Xeon Gold 5118 core  /  Median solve + full acceleration pass",
             color=NAVY, fontsize=11)
    methods = [("fmm4", "Tuned FMM", TEAL, "o"), ("fmm_smooth", "FMM, original parameters", GRAY, "s"),
               ("mg", "Multigrid", BLUE, "^"), ("james", "Multigrid, James", PURPLE, "D")]
    handles = [Line2D([], [], color=c, marker=m, label=label) for _, label, c, m in methods]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(.035, .89),
               ncol=4, frameon=False, fontsize=10)
    for col, bc in enumerate(("periodic", "isolated")):
        top, bottom = axes[:, col]
        top.set_title("Periodic wave" if col == 0 else "Isolated sphere", color=NAVY,
                      fontsize=13, fontweight="bold", pad=9)
        for ax in (top, bottom):
            ax.set_yscale("log")
            ax.set_xticks(range(4), labels=[f"{n}³" for n in WIDTHS])
            ax.set_xlim(-.17, 3.17)
            ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f"{y:g}"))
            ax.set_axisbelow(True)
            ax.grid(axis="y", which="major", color="#dce4eb")
            ax.spines[:].set_visible(False)
            ax.tick_params(which="both", length=0, pad=6, colors=NAVY)
        for method, label, color, marker in methods:
            if bc == "periodic" and method == "james":
                continue
            y = [float(current[bc, n, method]["total_ms"]) for n in WIDTHS]
            top.plot(range(4), y, lw=2.4 if method == "fmm4" else 1.7, color=color,
                     marker=marker, markersize=7, markeredgecolor="white", zorder=5 if method == "fmm4" else 3)
        bottom.axhline(1, color=NAVY, lw=1.15, ls="--")
        bottom.set_ylim(top=1.6, auto=False)
        refs = ("mg",) if col == 0 else ("mg", "james")
        for field, color, marker, delta in (("phi_l2", TEAL, "o", -.095), ("g_l2", ORANGE, "s", .095)):
            ratios = [float(current[bc, n, "fmm4"][field]) /
                      min(float(current[bc, n, ref][field]) for ref in refs) for n in WIDTHS]
            bottom.scatter([i + delta for i in range(4)], ratios, c=color, s=58, marker=marker, zorder=4)
        bottom.set_xlabel("Grid size", color=NAVY, labelpad=6)
    ymin = min(point[1] for ax in axes[1] for data in ax.collections for point in data.get_offsets())
    axes[1, 0].set_ylim(bottom=ymin * .6, top=1.6)
    axes[0, 0].set_ylabel("Milliseconds", color=NAVY, labelpad=8)
    axes[1, 0].set_ylabel("FMM error / MG limit", color=NAVY, labelpad=8)
    keys = [Line2D([], [], lw=0, color=c, marker=m, label=k, markersize=7) for c, m, k in
            ((TEAL, "o", "Potential"), (ORANGE, "s", "Acceleration"))]
    keys.append(Line2D([], [], color=NAVY, ls="--", lw=1.15, label="Accuracy limit (lower is better)"))
    fig.legend(handles=keys, loc="lower center", bbox_to_anchor=(.51, .012),
               ncol=3, fontsize=10, frameon=False)
    fig.savefig(ROOT / "tuned/matched.png", dpi=150)


if __name__ == "__main__":
    main()
