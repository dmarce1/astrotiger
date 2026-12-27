"""Compare Helmholtz Sedov positivity treatments from profiles.csv and steps.csv."""
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, NullLocator
import numpy as np

SOLVERS = ("hll", "hllc")
STYLES = {
    "zero": dict(label="Zero higher modes", color="#b84520", ls="--", lw=2.1),
    "scaled": dict(label="Scale higher modes", color="#086a82", ls="-", lw=1.6),
}
INK, SLATE, GRID = "#112e41", "#455f70", "#dbe4e9"
mpl.rcParams.update({"font.size": 10.5, "text.color": INK, "axes.labelcolor": SLATE,
                     "xtick.color": SLATE, "ytick.color": SLATE, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.spines.left": False, "axes.edgecolor": GRID})


def panels(rows, title, subtitle):
    height = 2.2 + 2.55 * rows
    fig, axes = plt.subplots(rows, 2, figsize=(11.5, height), sharey="row", squeeze=False)
    fig.subplots_adjust(left=.098, right=.974, wspace=.12, hspace=.31,
                        top=1 - 1.55 / height, bottom=.88 / height)
    fig.text(.05, 1 - .33 / height, title, fontsize=18, weight="bold")
    fig.text(.05, 1 - .62 / height, "Helmholtz EOS    /    64 × 64 cells    /    "
             r"$\epsilon = 10^{-2.5}$    /    " + subtitle, color=SLATE, fontsize=11)
    for ax in axes.flat:
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=GRID, lw=.85)
        ax.tick_params(length=0, pad=5)
    for ax, solver in zip(axes[0], SOLVERS):
        ax.set_title(solver.upper(), loc="left", weight="bold", fontsize=13, pad=8)
    return fig, axes


def save(fig, axes, name, note):
    h = fig.get_figheight()
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="center left", ncol=2,
               bbox_to_anchor=(.04, 1 - .92 / h), frameon=False, handlelength=3.4)
    fig.text(.05, .1 / h, note, color=SLATE, fontsize=9.5)
    fig.savefig(name, dpi=165)
    plt.close(fig)


def density():
    p = np.genfromtxt("profiles.csv", names=True, delimiter=",")
    fig, axes = panels(3, "Sedov blast  |  Radial density", "Annular means at t = 0.1")
    markers = {"zero": dict(marker="s", ms=7, mfc="white", mew=1.3),
               "scaled": dict(marker="o", ms=4)}
    for row, (label, lo, hi) in enumerate((("Full profile", 0, p["r"].max() + 1 / 128),
                                           ("Interior", 6 / 64, 12 / 64),
                                           ("Shock", .21, .36))):
        axes[row, 0].set_ylabel(label + "\nMean density")
        keep = (p["r"] >= lo) & (p["r"] <= hi)
        for ax, solver in zip(axes[row], SOLVERS):
            ax.set_xlim(lo, hi)
            if row == 1:
                ax.axvspan(9 / 64, 10 / 64, color="#f8e8bd", zorder=-1)
            for method, style in STYLES.items():
                ax.plot(p["r"][keep], p[solver + "_" + method][keep], **style,
                        **(markers[method] if row else {}))
        axes[row, 0].set_ylim(bottom=0)
    for ax in axes[-1]:
        ax.set_xlabel("Radius")
    save(fig, axes, "density.png", "The gold band marks the annulus at 9/64 ≤ r < 10/64. "
         "Each marker represents one annulus of width 1/64.")


def symmetry():
    steps = np.genfromtxt("steps.csv", names=True, delimiter=",", dtype=None, encoding="utf-8")
    fig, axes = panels(1, "Sedov blast  |  Density symmetry", "Largest error per accepted step")
    for ax, solver in zip(axes[0], SOLVERS):
        ax.set(xlim=(0, .1), yscale="log", xlabel="Time at start of step")
        ax.yaxis.set_major_locator(LogLocator(base=10, numticks=7))
        ax.yaxis.set_minor_locator(NullLocator())
        for method, style in STYLES.items():
            s = steps[(steps["solver"] == solver) & (steps["method"] == method)]
            s.sort(order="time")
            ax.plot(s["time"], np.where(s["error"] > 0, s["error"], np.nan), **style)
    axes[0, 0].set_ylabel("Max. absolute difference\nin cell-mean density")
    save(fig, axes, "symmetry.png", "Each step includes all RK stages and the final combination. "
         "Errors compare reflections and axis exchange. Exact zeros are omitted.")


if __name__ == "__main__":
    density()
    symmetry()
