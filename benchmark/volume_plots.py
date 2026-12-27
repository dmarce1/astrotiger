#!/usr/bin/env python3
"""Plot one convergence figure per family from a volume study results CSV.

    python3 benchmark/volume_plots.py results.csv OUTDIR

Rows may be in any order. M1, M2 and M3 share axes within each problem.
The displayed rate comes from the finest row of each series.
"""
import argparse
import csv
from pathlib import Path
import re

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator, NullLocator
import numpy as np


FAMILIES = {
    "hydro": ("Hydrodynamics", "#006d78"),
    "mhd": ("Magnetohydrodynamics", "#6142a4"),
    "radiation": ("Radiation transport", "#1a5492"),
    "gravity": ("Gravity", "#93500d"),
}
PROBLEMS = {
    "sod": "Sod shock tube",
    "sedov": "Sedov blast",
    "gravity_periodic": "Periodic gravity",
    "gravity_sphere": "Isolated sphere",
    "noh": "Spherical Noh implosion",
    "noh_wall": "Planar Noh wall shock",
    "gresho": "Gresho vortex",
    "advected_square": "Advected cube · fast",
    "advected_square_slow": "Advected cube · slow",
    "leblanc": "LeBlanc shock tube",
    "acoustic_left": "Acoustic wave · left",
    "acoustic_right": "Acoustic wave · right",
    "acoustic_standing": "Acoustic wave · standing",
    "ryu_jones_2a": "Ryu–Jones 2A",
    "mhd_vortex": "Magnetic vortex",
    "alfven_wave": "Alfvén wave",
    "su_olson": "Su–Olson",
    "radiative_acoustic": "Radiative acoustic wave",
    "maclaurin_spheroid": "Maclaurin spheroid",
}
METRICS = {
    "density_l1": "Density L₁",
    "density_relative_error": "Relative central density",
    "telegraph_relative_l1_excess": "Relative excess energy L₁",
    "rho_l1": "Density L₁",
    "velocity_l1": "Velocity L₁",
    "B_l1": "Magnetic field L₁",
    "wave_l1": "Wave L₁",
    "transport_cdf_l1": "Radial CDF L₁",
    "linear_wave_rho_scaled_l1": "Scaled density L₁",
    "diffusion_tube_Ptot_rel_l1": "Relative total pressure L₁",
    "kinetic_front_E_scaled_l1": "Scaled energy L₁",
    "l2_E": "Energy L₂",
    "phi_relative_l2": "Relative potential L₂",
    "g_relative_l2": "Relative acceleration L₂",
}
INK, MUTED = "#14263d", "#4b6075"
# Concentric markers keep coincident closure results visible.
CLOSURES = {
    "M1": ("#185caa", "o", 8.5, "-"),
    "M2": ("#b74b04", "s", 5.0, "--"),
    "M3": ("#007667", "D", 2.7, ":"),
}


def read_results(path):
    families = {}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            family = row["family"]
            if not re.fullmatch(r"[a-zA-Z0-9_]+", family):
                raise ValueError(f"Invalid family {family!r}")
            name = row["problem"]
            rank = re.search(r"_(m[123])$", name)
            key = rank[1].upper() if rank else ""
            base = (name[:rank.start()] if rank else name).removesuffix("_3d")
            group = families.setdefault(family, {})
            time = float(row["time"])
            label = (row["metric"], row["reference"], time)
            old, series = group.setdefault(base, (label, {}))
            if label != old or (series and bool(key) != bool(next(iter(series)))):
                raise ValueError(f"Inconsistent measurements for {name}")
            width, error = int(row["width"]), float(row["error"])
            rate = float(row["rate"]) if row["rate"].strip() else None
            if width <= 0 or error < 0 or not np.isfinite([time, error]).all():
                raise ValueError(f"Invalid result for {name}, N = {width}")
            points = series.setdefault(key, {})
            if width in points:
                raise ValueError(f"Duplicate result for {name}, N = {width}")
            points[width] = (error, rate)
    if not families:
        raise ValueError(f"No results in {path}")
    return families


def error_axis(ax, errors):
    """Choose readable ticks even for a plateau much narrower than a decade."""
    ax.set_yscale("log")
    ax.yaxis.set_minor_locator(NullLocator())
    positive = [e for e in errors if e > 0]
    if not positive:
        ax.set_ylim(.1, 1)
        ax.set_yticks([])
        return
    low, high = np.log10([min(positive), max(positive)])
    padding = max(.12 * (high - low), (.32 - (high - low)) / 2)
    low, high = low - padding, high + padding
    bottom, top = 10.**low, 10.**high
    span = high - low
    if span < .8:
        ticks = MaxNLocator(nbins=4).tick_values(bottom, top)
    else:
        multipliers = [1, 2, 5] if span < 2 else [1, 3] if span < 3 else [1]
        powers = np.arange(np.floor(low), np.ceil(high), max(1, int(np.ceil(span/5))))
        ticks = (10.**powers[:, None] * multipliers).ravel()
    ticks = [x for x in ticks if bottom <= x <= top]
    ax.set_yticks(ticks)
    ax.set_yticklabels([f"{x:.3g}" for x in ticks])
    ax.set_ylim(bottom, top)


def plot_family(family, group, target):
    title, accent = FAMILIES.get(family, (family.replace("_", " ").capitalize(), "#006d78"))
    columns = min(len(group), 2 if len(group) == 4 else 3)
    rows = (len(group) + columns - 1) // columns
    dx, dy = 4.15, 3.30
    width, height = columns * dx + .15, rows * dy + 1.28
    fig = Figure(figsize=(width, height), facecolor="#eef3f8")
    FigureCanvasAgg(fig)

    def text(x, y, label, size=9, color=INK, **kwargs):
        fig.text(x/width, y/height, label, fontsize=size, color=color, va="center", **kwargs)

    text(.22, height-.22, "ASTROTIGER    /    3D    /    CONVERGENCE", 9, accent, weight="bold")
    text(.20, height-.56, title, 18, weight="bold")
    text(.22, height-.90, "Grid width N (x) and error (y) use log scales.", 9, MUTED)
    text(.22, height-1.07, "p is the rate between the two finest grids.", 9, MUTED)
    has_zeros = False
    for index, (problem, ((metric, ref, time), series)) in enumerate(group.items()):
        row, col = divmod(index, columns)
        x, y = col * dx + .14, (rows-row-1) * dy + .14
        fig.add_artist(Rectangle((x/width, y/height), (dx-.13)/width, (dy-.13)/height,
                                 transform=fig.transFigure, facecolor="white",
                                 edgecolor="#dce5ee", linewidth=.6, zorder=-1))
        name = PROBLEMS.get(problem, problem.replace("_", " ").capitalize())
        field = METRICS.get(metric, "Energy L₁" if metric.endswith("_E_l1") else metric)
        text(x+.19, y+2.91, name, 12, weight="bold")
        text(x+.19, y+2.63, f"{field}   ·   {ref}   ·   t = {time:.5g}", 8.6, MUTED)
        ax = fig.add_axes([(x+.71)/width, (y+.68)/height, 3.09/width, 1.69/height])
        ax.set_xscale("log")
        ax.xaxis.set_minor_locator(NullLocator())
        widths = sorted({n for points in series.values() for n in points})
        ax.set_xticks(widths)
        ax.set_xticklabels([str(n) for n in widths], rotation=35 if len(widths) > 6 else 0)
        pad = max(1.05, (widths[-1]/widths[0])**.085)
        ax.set_xlim(widths[0]/pad, widths[-1]*pad)
        error_axis(ax, [e for points in series.values() for e, _ in points.values()])
        ax.set_axisbelow(True)
        ax.grid(color="#dce4ed", linewidth=.7)
        ax.tick_params(colors=MUTED, labelsize=8.5, length=0, pad=5)
        for spine in ax.spines.values():
            spine.set_visible(False)

        for key, points in sorted(series.items()):
            ns = sorted(points)
            values = np.array([points[n][0] for n in ns])
            color, marker, size, line = CLOSURES.get(key, (accent, "o", 5, "-"))
            style = dict(color=color, marker=marker, markersize=size, linestyle=line,
                         linewidth=1.7, markeredgewidth=1.3,
                         markerfacecolor="none" if key in ("M1", "M2") else color)
            ax.plot(ns, np.where(values > 0, values, np.nan), **style)
            if (values == 0).any():
                # Keep zero values out of the log transform and break the curve.
                has_zeros = True
                offset = {"M1": -.016, "M3": .016}.get(key, 0)
                for n in np.array(ns)[values == 0]:
                    ax.plot(n, offset, "v", color=color, markersize=5,
                            transform=ax.get_xaxis_transform(), clip_on=False)
            rate = points[ns[-1]][1]
            number = f"{rate:.2f}" if rate is not None and np.isfinite(rate) else "—"
            if key:
                left = x + .16 + 1.27*(int(key[-1])-1)
                fig.add_artist(Line2D([left/width, (left+.11)/width, (left+.22)/width],
                                      [(y+.20)/height]*3, markevery=[1],
                                      transform=fig.transFigure, **style))
                text(left+.30, y+.20, f"{key}  p={number}", 8.4, color, weight="bold")
            else:
                if len(ns) > 1:
                    text(x+.71, y+.20, f"N = {ns[-2]} → {ns[-1]}", 9, MUTED)
                text(x+3.80, y+.20, f"p = {number}", 10, color, ha="right", weight="bold")

    if has_zeros:
        text(width-.18, height-.22, "▼  Zero error", 8, MUTED, ha="right")
    fig.savefig(target, dpi=165, facecolor=fig.get_facecolor())
    fig.clear()


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("results", type=Path)
    parser.add_argument("outdir", type=Path)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    for family, group in read_results(args.results).items():
        target = args.outdir / f"{family}.png"
        plot_family(family, group, target)
        print(f"{target} ({len(group)} panels)")


if __name__ == "__main__":
    main()
