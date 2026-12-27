"""Use the scaled positivity study's plotting style and the same radial bins."""
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from plot import panels, save, LogLocator, NullLocator

styles = {
    "full": dict(label="Fully ionized", color="#b84520", ls="--", lw=2.0),
    "saha": dict(label="Partial ionization", color="#086a82", ls="-", lw=1.6),
}


def profile():
    data = np.genfromtxt("profiles.csv", names=True, delimiter=",")
    fig, axes = panels(3, "Carbon Sedov blast  |  Density", "Annular means at t = 0.1")
    r = data["r"]
    zoom = {"full": dict(marker="s", ms=6.5, mfc="white", mew=1.3),
            "saha": dict(marker="o", ms=4)}
    for row, (label, lo, hi) in enumerate((("Full profile", 0, 45/64),
                                            ("Interior", 0, 12/64), ("Shock", 13/64, 24/64))):
        axes[row, 0].set_ylabel(label + "\nMean density")
        keep = (r > lo) & (r < hi)
        for ax, solver in zip(axes[row], ("hll", "hllc")):
            ax.set_xlim(lo, hi)
            if row == 1:
                ax.axvspan(9 / 64, 10 / 64, color="#f8e8bd", zorder=-1)
            for model, style in styles.items():
                ax.plot(r[keep], data[model + "_" + solver][keep], **style,
                        **(zoom[model] if row else {}))
        axes[row, 0].set_ylim(bottom=0)
    for ax in axes[-1]:
        ax.set_xlabel("Radius")
    save(fig, axes, "density.png", "Each annulus is 1/64 wide. The gold band marks "
         "9/64 ≤ r < 10/64. Both runs use the same central energy deposit.")


def symmetry():
    steps = np.genfromtxt("steps.csv", names=True, delimiter=",", dtype=None, encoding="utf-8")
    fig, axes = panels(1, "Carbon Sedov blast  |  Density symmetry", "Largest error per step")
    for ax, solver in zip(axes[0], ("hll", "hllc")):
        ax.set(xlim=(0, .1), yscale="log", xlabel="Time at end of step")
        ax.yaxis.set_major_locator(LogLocator(base=10, numticks=7))
        ax.yaxis.set_minor_locator(NullLocator())
        for model, style in styles.items():
            run = steps[steps["case"] == model + "_" + solver]
            ax.plot(run["time"], np.where(run["peak"] > 0, run["peak"], np.nan), **style)
    axes[0, 0].set_ylabel("Max. absolute difference\nin cell-mean density")
    save(fig, axes, "symmetry.png", "Maximum over the three RK stages, final combination, "
         "both reflections and axis exchange. Exact zeros are omitted.")


def fields():
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize

    solvers = ("hll", "hllc")
    data = {}
    for solver in solvers:
        for model in ("full", "saha"):
            folder = Path(f"carbon_{model}_{solver}")
            if model == "full" and not folder.exists():
                folder = Path("../positivity", solver)
            rho = np.loadtxt(folder / "final.csv", delimiter=",", skiprows=1, usecols=2)
            data[solver, model] = rho.reshape(64, 64).T
        data[solver, "delta"] = data[solver, "saha"] - data[solver, "full"]
    high = max(data[s, m].max() for s in solvers for m in ("full", "saha"))
    change = max(np.abs(data[s, "delta"]).max() for s in solvers)

    fig, axes = plt.subplots(2, 3, figsize=(10.8, 7.9), sharex=True, sharey=True)
    fig.subplots_adjust(left=.085, right=.985, wspace=.09, hspace=.08, top=.84, bottom=.17)
    fig.text(.045, .944, "Carbon Sedov blast  |  Cell-mean density", fontsize=18, weight="bold")
    fig.text(.045, .902, "64 × 64 cells    /    t = 0.1    /    Red shows higher density "
             "with partial ionization. Blue shows lower density.", color="#455f70", fontsize=10.5)
    for ax, title in zip(axes[0], ("Fully ionized", "Partial ionization", "Partial minus full")):
        ax.set_title(title, weight="bold", pad=10)
    for row, solver in zip(axes, solvers):
        row[0].set_ylabel(solver.upper(), weight="bold", fontsize=13)
        for ax, model in zip(row, ("full", "saha", "delta")):
            delta = model == "delta"
            image = ax.imshow(data[solver, model], origin="lower", interpolation="nearest",
                              extent=[0, 1, 0, 1], cmap="RdBu_r" if delta else "magma",
                              norm=Normalize(-change, change) if delta else Normalize(0, high))
            ax.set(xticks=[0, .5, 1], yticks=[0, .5, 1])
            ax.tick_params(length=0, pad=4)
            if model == "saha":
                density = image
    for im, pos, label in ((density, [.12, .087, .53, .018], "Density"),
                            (image, [.715, .087, .24, .018], "Density difference")):
        bar = fig.colorbar(im, cax=fig.add_axes(pos), orientation="horizontal")
        bar.set_label(label)
        bar.outline.set_visible(False)
    fig.savefig("fields.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    profile()
    symmetry()
    fields()
