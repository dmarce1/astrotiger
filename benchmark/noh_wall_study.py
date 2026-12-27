#!/usr/bin/env python3
"""Check planar Noh wall diagnostics on a line and a cube at t=0.6.

See literature_hydro.md for the 1D command line. Use the same study root
for 'noh_wall' as for volume_convergence.py's 'noh_wall_3d' runs.
"""
import argparse
import csv
import math
from pathlib import Path

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

from volume_plots import INK, MUTED, error_axis
from volume_results import scalar


def measurements(root):
    for name, widths in (("noh_wall", (50, 100, 200, 400, 800)), ("noh_wall_3d", (16, 32, 64))):
        prev = None
        for n in widths:
            path = root / name / str(n) / "run.log"
            log = path.read_text()
            fields = ("t", "nx", "ny", "order", "rho_l1", "velocity_l1", "shock_x",
                      "shock_exact", "rho_wall", "rho_post", "p_wall", "p_post", "e_wall",
                      "e_post", "mass_error", "energy_error")
            m = {k: scalar(log, k) for k in fields}
            if (not all(math.isfinite(v) for v in m.values())
                    or m["nx"] != n or m["ny"] != (1 if name == "noh_wall" else n)
                    or m["order"] != 2 or m["t"] != .6 or m["rho_l1"] <= 0
                    or abs(m["mass_error"]) > 2.e-9 or abs(m["energy_error"]) > 1.e-9
                    or not math.isclose(m["shock_exact"], .20000075, abs_tol=1.e-10)
                    or abs(m["shock_x"]-m["shock_exact"]) > 2/n):
                raise ValueError(f"Inconsistent planar Noh results at {path}")
            if name == "noh_wall_3d" and (scalar(log, "nz") != n
                    or scalar(log, "max_z_density_jump") > 1.e-11):
                raise ValueError(f"Lost transverse symmetry at {path}")
            m["wall_excess_percent"] = 100*(m["e_wall"]/m["e_post"]-1)
            m["rate"] = None if prev is None else math.log2(prev/m["rho_l1"])
            prev = m["rho_l1"]
            yield dict(problem=name, **m)


def plot(rows, path):
    fig = Figure(figsize=(10.6, 4.9), facecolor="#eff4f8")
    FigureCanvasAgg(fig)
    fig.text(.055, .884, "Planar Noh wall shock", size=19, weight="bold", color=INK)
    fig.text(.057, .802, "t = 0.6    /    HLLC, piecewise-linear finite volumes and SSP-RK2"
             "    /    Exact shock position x = 0.20000075", size=10, color=MUTED)
    for i, (key, label) in enumerate((("rho_l1", "Mean absolute density error"),
                                      ("wall_excess_percent", "Excess wall specific internal energy (%)"))):
        ax = fig.add_axes([.09+.48*i, .20, .376, .475])
        ax.set_title(label, loc="left", color=INK, pad=9, size=11, weight="semibold")
        ax.set_xscale("log")
        if i == 0:
            error_axis(ax, [r[key] for r in rows])
        else:
            ax.axhline(0, color=MUTED, linewidth=1)
        for name, color, marker, desc in (("noh_wall", "#185caa", "o", "1D"),
                                          ("noh_wall_3d", "#b74b04", "s", "3D")):
            data = [r for r in rows if r["problem"] == name]
            ax.plot([m["nx"] for m in data], [m[key] for m in data], color=color, linewidth=1.7,
                    marker=marker, markersize=6, label=desc)
        ticks = sorted(int(m["nx"]) for m in rows)
        ax.set_xticks(ticks, labels=ticks)
        ax.minorticks_off()
        ax.set_axisbelow(True)
        ax.tick_params(colors=MUTED, labelsize=8.5, length=0, pad=6)
        ax.grid(color="#d8e3ed", linewidth=.75)
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.set_xlabel("Cells across x", color=MUTED, size=9)
    fig.legend(*ax.get_legend_handles_labels(), loc="upper right", bbox_to_anchor=(.94,.965),
               ncol=2, frameon=False, labelcolor=INK)
    fig.text(.056, .032, "Wall excess compares the first cell with the exact gas behind the shock."
             " Density error averages over the full domain.", color=MUTED, size=9)
    fig.savefig(path, dpi=155)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    rows = list(measurements(args.study))
    with (args.out/"noh_wall.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    plot(rows, args.out/"noh_wall.png")
