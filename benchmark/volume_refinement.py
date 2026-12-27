#!/usr/bin/env python3
"""Compare full 3D energy fields across grids and moment closures.

Run after volume_results.py. Both scripts use the same final volumes:
    python3 benchmark/volume_refinement.py study results.csv figures
"""
import argparse
import csv
import itertools
import json
from pathlib import Path

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator
import numpy as np

from volume_plots import CLOSURES, INK, MUTED


CASES = {"crossing_beams": ("Crossing beams", "Ray solution", 6.),
         "emitting_sphere": ("Emitting sphere", "Steady transport", 5.)}


def energy(root, case, n, closure, digest):
    name = f"{case}_3d_{closure.lower()}"
    folder = root / name / str(n)
    record = json.loads((folder / "success.json").read_text())
    flags = dict(x.split("=", 1) for x in record["flags"] if "=" in x)
    if (record["sha256"] != digest or flags["--run.problem"] != name
            or int(flags["--grid.cellsPerAxis"]) != n
            or float(flags["--run.finalTime"]) != CASES[case][2]):
        raise ValueError(f"Inconsistent run metadata in {folder}")
    beams = case == "crossing_beams"
    shape = (n, 4*n if beams else n, n)
    h, origin = (1/n, 0) if beams else (4/n, -2)
    # Final CSVs are x-fastest. Check physical coordinates before restriction.
    data = np.empty(shape)
    with (folder / (name + ".csv")).open() as stream:
        if stream.readline().split(",")[:4] != ["x", "y", "z", "E"]:
            raise ValueError(f"Unexpected volume columns in {folder}")
        x = origin + h*(np.arange(n)+.5)
        y = origin + h*(np.arange(shape[1])+.5)
        for k, plane in enumerate(data):
            block = np.loadtxt(stream, delimiter=",", max_rows=plane.size, usecols=(0, 1, 2, 3))
            xx, yy, zz, values = block.T.reshape(4, *plane.shape)
            plane[:] = values
            if (not np.allclose(xx, x, atol=1.e-13, rtol=0)
                    or not np.allclose(yy, y[:, None], atol=1.e-13, rtol=0)
                    or not np.allclose(zz, x[k], atol=1.e-13, rtol=0)):
                raise ValueError(f"Unexpected coordinates in {folder} plane {k}")
        if stream.readline() or np.min(data) < 0 or not np.isfinite(data).all():
            raise ValueError(f"Invalid energy field in {folder}")
    return data


def restrict(fine):
    """Conservative 2:1 restriction of Cartesian cell means."""
    z, y, x = fine.shape
    return fine.reshape(z//2, 2, y//2, 2, x//2, 2).mean(axis=(1, 3, 5))


def l1(a, b):
    if a.shape != b.shape:
        raise ValueError("Cannot compare different meshes directly")
    return float(np.mean(np.abs(a-b)))


def band(n, count, lo, hi):
    """Volume weights for the part of each cell in a sampling interval."""
    left = np.arange(count)/n
    area = np.maximum(0, np.minimum(left+1/n, hi) - np.maximum(left, lo))
    return area / (hi-lo)


def beam_cut(field):
    # The 2D study's band immediately after the first crossing, also
    # restricted in z to the inlet height. Only touch intersecting planes.
    n = field.shape[0]
    wy, wz = band(n, 4*n, .45, .55), band(n, n, .45, .55)
    y, z = np.flatnonzero(wy), np.flatnonzero(wz)
    cells = field[z[0]:z[-1]+1, y[0]:y[-1]+1, :]
    return np.einsum("i,j,ijk->k", wz[z], wy[y], cells)


def compare(root, table, cuts, *, cases=CASES, sphere_lines=None):
    with table.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    for case in cases:
        end = CASES[case][2]
        matched = {}
        for row in rows:
            if row["problem"].startswith(case + "_3d_m"):
                key = row["problem"][-2:].upper()
                group = matched.setdefault(int(row["width"]), {})
                metric = "ray_E_l1" if case == "crossing_beams" else "transport_sphere_E_l1"
                if key in group or float(row["time"]) != end or row["metric"] != metric:
                    raise ValueError(f"Unexpected row {row}")
                group[key] = row
        if not matched or any(set(m) != set(CLOSURES) for m in matched.values()):
            raise ValueError(f"Missing matched runs for {case}")
        coarse = {}
        for n, group in sorted(matched.items()):
            item = dict(problem=case, width=n, time=end)
            fields = {}
            for key in CLOSURES:
                item["error_" + key] = float(group[key]["error"])
                fields[key] = energy(root, case, n, key, group[key]["executable_sha256"])
            parent = coarse.pop(n, None)
            for key in CLOSURES:
                item["change_" + key] = l1(restrict(fields[key]), parent[key]) if parent else None
            for a, b in itertools.combinations(CLOSURES, 2):
                item[f"gap_{a}_{b}"] = l1(fields[a], fields[b])
            item["source_volume_relative_bias"] = None
            if case == "emitting_sphere":
                if sphere_lines is not None:
                    # Retain two short lines, never a view that pins the full volume.
                    j = n//2
                    i = np.arange(j, n)
                    sphere_lines[n] = {
                        "axis": {k: v[j, j, j:].copy() for k, v in fields.items()},
                        "diagonal": {k: v[i, i, i] for k, v in fields.items()},
                    }
                # Match Setup::initial, including the strict cutoff at r = 1.
                d = ((np.arange(n)+.5-.5*n)*(4/n))**2
                count = np.count_nonzero(d[:, None, None]+d[None, :, None]+d < 1)
                item["source_volume_relative_bias"] = count*(4/n)**3 / (4*np.pi/3) - 1
            for key in CLOSURES:
                item["dark_E_" + key] = None
                if case == "crossing_beams":
                    cut = beam_cut(fields[key])
                    cuts.setdefault(n, {})[key] = cut
                    item["dark_E_" + key] = float(cut @ band(n, n, .4, .6))
            if 2*n in matched:
                coarse[2*n] = fields
            yield item


def plot_beams(cuts, rows, target):
    fig = Figure(figsize=(13.8, 5), facecolor="#eff4f8")
    FigureCanvasAgg(fig)
    n = max(cuts)
    fig.text(.05, .89, "After the first beam crossing", size=20, weight="bold", color=INK)
    fig.text(.05, .816, "Mean radiation energy density at t = 6, averaged over 0.45 ≤ y, z ≤ 0.55."
             " The shaded band should stay dark.", size=11, color=MUTED)
    widths = sorted(cuts)
    sample = [r for r in rows if r["problem"] == "crossing_beams"]
    x = (np.arange(n)+.5)/n
    ray = np.linspace(0, 1, 501)
    exact = sum(np.maximum(0, 1-abs(ray-c)/.1) for c in (.25, .75))
    for j, label in enumerate((f"Full scale at N = {n}", "Numerical profiles enlarged",
                               "Mean energy in the dark band")):
        ax = fig.add_axes([.06+.322*j, .24, .263, .44])
        ax.set_title(label, size=11, pad=10, loc="left", color=INK, weight="semibold")
        if j < 2:
            ax.axvspan(.4, .6, color="#e2e9f2")
            ax.set_xlim(0, 1)
            ax.set_xlabel("Position x", color=MUTED)
            if not j:
                ax.plot(ray, exact, color=MUTED, ls="--", lw=1.6, label="Continuum rays")
        else:
            ax.set_xticks(widths)
            ax.set_xlabel("Grid width N", color=MUTED)
        for key, (color, marker, size, style) in CLOSURES.items():
            a = [r["dark_E_"+key] for r in sample] if j == 2 else cuts[n][key]
            ax.plot(widths if j == 2 else x, a, color=color, label=key, linestyle=style,
                    marker=marker, linewidth=1.8, markersize=size, markevery=1 if j == 2 else 5,
                    markerfacecolor=color if key == "M3" else "none", markeredgewidth=1.3)
        ax.set_ylim(bottom=0)
        ax.tick_params(colors=MUTED, labelsize=9, length=0, pad=5)
        ax.grid(color="#d8e3ed", linewidth=.65)
        ax.set_axisbelow(True)
        for spine in ax.spines.values():
            spine.set_visible(False)
        if not j:
            fig.legend(*ax.get_legend_handles_labels(), loc="upper right", ncol=4,
                       frameon=False, labelcolor=INK, bbox_to_anchor=(.96,.974))
    fig.text(.05, .072, "At y = 0.5, the exact beams are centered at x = 0.25 and 0.75."
             " The third panel averages the region 0.4 ≤ x ≤ 0.6.", color=INK, size=10)
    fig.text(.05, .026, "Numerical diffusion spreads light in z. Coarse cells can overlap the sampling edges."
             " M2 and M3 can represent both directions.", color=MUTED, size=9.5)
    fig.savefig(target, dpi=155)


def plot(rows, target):
    fig = Figure(figsize=(13.8, 8.1), facecolor="#eff4f8")
    FigureCanvasAgg(fig)
    fig.text(.045, .939, "Do the 3D radiation fields converge?", size=21, weight="bold", color=INK)
    fig.text(.046, .896, "Mean absolute difference in energy density   /   Uniform finite volumes   /   "
             "GLF, CFL 0.8   /   Forward Euler transport", size=10.5, color=MUTED)
    titles = ("Error vs. reference", "Change on doubling N", "Gap between closures")
    pairs = list(itertools.combinations(CLOSURES, 2))
    for i, (case, (label, ref, end)) in enumerate(CASES.items()):
        sample = [r for r in rows if r["problem"] == case]
        top = .823 - .392*i
        fig.text(.046, top, label, size=14, weight="bold", color=INK)
        mesh = "N × 4N × N" if case == "crossing_beams" else "N³"
        fig.text(.218, top, f"{mesh}    /    t = {end:g}    /    {ref}", size=10, color=MUTED)
        for j, title in enumerate(titles):
            ax = fig.add_axes([.076+.319*j, top-.283, .262, .214])
            ax.set_title(title, size=11, loc="left", color=INK, pad=9, weight="semibold")
            data = [r for r in sample if j != 1 or r["change_M1"] is not None]
            widths = [r["width"] for r in data]
            for k, (rank, (color, marker, size, line)) in enumerate(CLOSURES.items()):
                key = ("error_"+rank, "change_"+rank, "gap_"+"_".join(pairs[k]))[j]
                legend = rank if j != 2 else "–".join(pairs[k])
                ax.plot(widths, [r[key] for r in data], color=color, marker=marker,
                        markersize=size, markeredgewidth=1.4, linestyle=line, linewidth=1.7,
                        markerfacecolor="none" if rank != "M3" else color, label=legend)
            ax.set_xticks(widths)
            ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
            ax.tick_params(colors=MUTED, labelsize=9, length=0, pad=5)
            ax.grid(color="#d8e3ed", linewidth=.65)
            ax.set_axisbelow(True)
            if j == 2:
                ax.set_ylim(bottom=-.06*ax.get_ylim()[1])
            for spine in ax.spines.values():
                spine.set_visible(False)
            if i == 1:
                ax.legend(loc="upper left", bbox_to_anchor=(0, -.16), ncol=3, fontsize=8,
                          labelcolor=INK, frameon=False, borderaxespad=0, columnspacing=1.2)
    fig.text(.046, .064, "N is the fine grid width. Each doubled grid is averaged onto its parent "
             "before subtraction. Each closure gap compares fields on the same grid.", size=10, color=INK)
    fig.text(.046, .031, "The sphere uses a thick-cell flux correction and backward Euler for sources. "
             "Reference errors include closure effects. The vertical scales vary by panel.", size=9.5, color=MUTED)
    fig.savefig(target, dpi=155)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("table", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    cuts = {}
    results = list(compare(args.root, args.table, cuts))
    with (args.out / "refinement.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(results[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    plot(results, args.out / "refinement.png")
    plot_beams(cuts, results, args.out / "beam_cut.png")
