"""Create comparison tables and figures from the recorded runs."""
import csv
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

from run import CASES

NAMES = {"streaming_front": "Streaming front", "streaming_wave": "Oblique wave",
         "single_shadow": "Single shadow", "double_shadow": "Double shadow",
         "crossing_beams": "Crossing beams", "line_source": "Scattering line",
         "marshak": "Marshak wave", "radiation": "Moving gas",
         "gaussian_diffusion": "3D Gaussian", "gaussian_pulse": "1D Gaussian"}
INK = "#152940"
COLORS = ["#11776e", "#cc5500", "#3368ba", "#942d7e"]
MODEL = ["M1", "M2", "M3", "M4"]


def read(file):
    with Path(file).open() as f:
        return list(csv.DictReader(f))


def key(row):
    return row["case"], int(row["width"]), float(row["time"]), int(row["model"])


def summarize():
    accuracy = {key(r): r for r in read("errors.csv")}
    times = {}
    for row in read("samples.csv"):
        k = key(row)
        assert row["steps"] == accuracy[k]["steps"]
        rounds = times.setdefault(k, {})
        assert int(row["round"]) not in rounds
        rounds[int(row["round"])] = 1000 * float(row["seconds"])
    assert len(times) == 4 * len(CASES)
    rows = []
    for k, records in sorted(times.items()):
        assert len(records) >= 3
        baseline = times[(*k[:3], 1)]
        assert records.keys() == baseline.keys()
        ms = list(records.values())
        rows.append(dict(accuracy[k], median_ms=median(ms), min_ms=min(ms), max_ms=max(ms),
                         relative_to_M1=median(ms) / median(baseline.values())))
    with Path("summary.csv").open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return {key(r): r for r in rows}


def figure(title, subtitle, size):
    fig = plt.figure(figsize=size, facecolor="white")
    fig.text(.04, .94, title, color=INK, fontsize=21, weight="bold")
    fig.text(.04, .901, subtitle, color="#425970", fontsize=11)
    return fig


def fmt(x):
    return f"{x:.3g}" if x < 1000 else f"{x:,.0f}"


def heat(table):
    fig = figure("Which angular order earns its cost?",
                 "Single-core CPU runs  /  Lower is better in both tables  /  Darker cells are closer to the best result in their row",
                 (14.5, 8.1))
    ax = fig.add_axes([.035, .145, .93, .71])
    ax.set(xlim=(0, 11.8), ylim=(10, -1.8))
    ax.axis("off")
    for i, (name, _, _) in enumerate(CASES):
        keys = sorted(k for k in table if k[0] == name)
        _, n, t, _ = keys[0]
        if name.startswith("streaming_"):
            grid = f"{n} planes"
        elif name == "gaussian_diffusion":
            grid = f"{n}³"
        elif name in ("single_shadow", "double_shadow"):
            grid = f"{n} × {(3*n+2)//5}"
        elif name == "crossing_beams":
            grid = f"{n} × {4*n}"
        else:
            grid = f"{n}²" if name == "line_source" else str(n)
        label = NAMES[name] + (" *" if name == "line_source" else "")
        ax.text(.05, i+.47, label, size=11, weight="bold", color=INK, va="center")
        ax.text(2.95, i+.47, grid, ha="right", va="center", color="#465d70", size=10)
        ax.text(3.46, i+.47, f"{t:g}", ha="right", va="center", color="#465d70", size=10)
        ax.plot([0, 3.55], [i, i], lw=.7, color="#d8e2e6")
        for left, field, color, title in [
                (3.65, "error", "#006d66", "Relative energy error (%) *"),
                (7.85, "median_ms", "#264977", "Median wall time (ms)")]:
            if not i:
                ax.text(left + 2, -1.32, title, ha="center", color=color, size=14, weight="bold")
            values = np.array([float(table[k][field]) for k in keys])
            if field == "error" and name != "line_source":
                values *= 100
            for j, v in enumerate(values):
                if not i:
                    ax.text(left+j+.5, -.35, MODEL[j], ha="center", size=11,
                            weight="bold", color=INK)
                alpha = .06 + .89 * (max(min(values), 1e-15) / max(v, 1e-15))**.9
                ax.add_patch(Rectangle((left+j, i), .985, .96, facecolor=color, alpha=alpha))
                ax.text(left+j+.49, i+.48, fmt(v), color="white" if alpha > .62 else INK,
                        weight="bold" if alpha > .935 else "normal", size=11, ha="center", va="center")
    for x, title in [(.05, "Problem"), (2.95, "Grid"), (3.46, "t")]:
        ax.text(x, -.35, title, ha="left" if x < 1 else "right", color=INK, weight="bold", size=11)
    fig.text(.04, .084, "* The line source uses an absolute enclosed-energy integral in length units. Gaussian errors exclude the uniform background from the denominator.", fontsize=10, color=INK)
    fig.text(.04, .048, "AstroTiger  /  ebdbb6d     •     MrCharlie, Xeon Gold 5118     •     GCC 13.3, native Release     •     1D Gaussian uses DG3, all other cases use first order.", size=10, color=INK)
    fig.savefig("comparison.png", dpi=165)
    plt.close(fig)


def profiles():
    rows = read("cuts.csv")
    fig = figure("Where the moment models differ",
                 "Full physical time for each test. Solid gray shows the transport reference. Curves can overlap to plotting precision.",
                 (13, 15))
    axes = fig.subplots(5, 2).ravel()
    fig.subplots_adjust(top=.833, bottom=.064, left=.086, right=.966, wspace=.22, hspace=.65)
    for ax, (name, n, t) in zip(axes, CASES):
        data = [r for r in rows if (r["case"], int(r["width"]), float(r["time"])) == (name, n, t)]
        x, ref, *vals = np.array([[float(r[k]) for k in ("coordinate", "reference", *MODEL)]
                                  for r in data]).T
        offset = 1. if name == "gaussian_diffusion" else 0.
        ax.plot(x, ref-offset, lw=3, color="#a7b0b9", label="Transport")
        for j, y in enumerate(vals):
            ax.plot(x, y-offset, color=COLORS[j], linestyle=["-", "--", "-.", ":"][j],
                    lw=1.65, label=MODEL[j])
        axis = {"streaming_wave": "phase", "line_source": "r"}.get(name, "x")
        field = {"line_source": "Enclosed energy", "gaussian_diffusion": "E − 1"}.get(name, "E")
        ax.set(xlabel=axis, ylabel=field)
        if name == "marshak":
            ax.set_xlim(0, .24)
        ax.set_title(f"{NAMES[name]}    /    t = {t:g}", size=12, loc="left", weight="bold", color=INK)
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(True, alpha=.22)
        ax.tick_params(labelsize=9)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", frameon=False,
               bbox_to_anchor=(.5, .888), ncol=5)
    fig.text(.04, .016, "Planar cuts use the rows nearest y = 0 for shadows and y = 1 for beams. The cube cut uses y = z = 1/N. Error tables use all cells.", color=INK, fontsize=10)
    fig.savefig("profiles.png", dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    heat(summarize())
    profiles()
