#!/usr/bin/env python3
"""Compare the 3D FV and P2 DG studies on their common meshes.

    python3 benchmark/volume_dg_plots.py dg dg/results.csv dg/refinement.csv fv plots

The two input tables per method follow volume_results.py and volume_refinement.py.
The largest common beam grid provides the profiles. A root can instead be
the beam_profiles.csv produced by measuring that study on another host.
Use --beams 8 16 32 and --sphere 4 8 16 to select particular grid widths.
"""
import argparse
import csv
from itertools import combinations
from pathlib import Path

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, NullLocator
import numpy as np

from volume_plots import CLOSURES, INK, MUTED, error_axis
from volume_refinement import CASES, band, beam_cut, energy


FV, DG = "First-order FV", "P2 DG + SSPRK3"
BEAMS, SPHERE = "crossing_beams", "emitting_sphere"
GAPS = [f"gap_{a}_{b}" for a, b in combinations(CLOSURES, 2)]
HERE = Path(__file__).resolve().parent


def read_study(results, refinement):
    """Join the existing scalar and field comparisons by case, N and closure."""
    names = {f"{case}_3d_{k.lower()}": (case, k) for case in CASES for k in CLOSURES}
    scalar = {}
    with results.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if row["problem"] not in names:
                continue
            case, k = names[row["problem"]]
            key = case, int(row["width"]), k
            metric = "ray_E_l1" if case == BEAMS else "transport_sphere_E_l1"
            if key in scalar or row["metric"] != metric or float(row["time"]) != CASES[case][2]:
                raise ValueError(f"Inconsistent result for {key} in {results}")
            scalar[key] = row
    study = {case: {} for case in CASES}
    with refinement.open(newline="") as stream:
        for row in csv.DictReader(stream):
            case, n = row["problem"], int(row["width"])
            if case not in CASES:
                continue
            if n <= 0 or n in study[case] or float(row["time"]) != CASES[case][2]:
                raise ValueError(f"Inconsistent {case} N={n} in {refinement}")
            values = {k: float(v) for k, v in row.items() if v and k != "problem"}
            for k in CLOSURES:
                source = scalar[case, n, k]
                e = values["error_" + k]
                if not e > 0 or not np.isclose(e, float(source["error"]), rtol=1e-10, atol=0):
                    raise ValueError(f"Inconsistent error for {case} N={n} {k}")
                values["digest_" + k] = source["executable_sha256"]
            study[case][n] = values
    return study


def match(studies, case, chosen):
    common = studies[FV][case].keys() & studies[DG][case].keys()
    if chosen is not None:
        if not set(chosen) <= common:
            raise ValueError(f"Unmatched {case} grids: {sorted(set(chosen) - common)}")
        common = set(chosen)
    if not common:
        raise ValueError(f"No matched {case} grids")
    return sorted(common)


def figure(title, subtitle, height, legend=True):
    fig = Figure(figsize=(14.4, height), facecolor="#eff4f8")
    FigureCanvasAgg(fig)
    fig.text(.045, 1-.48/height, title, size=19, weight="bold", color=INK)
    fig.text(.046, 1-.82/height, subtitle, size=10.5, color=MUTED)
    if legend:
        keys = [Line2D([], [], **style(method, INK), label=method) for method in (FV, DG)]
        fig.legend(handles=keys, loc="upper right", bbox_to_anchor=(.97, .984), ncol=2,
                   frameon=False, labelcolor=INK, fontsize=10)
    return fig


def axes(fig, rect, title, widths=None, *, color=INK, log=False):
    ax = fig.add_axes(rect)
    ax.set_title(title, loc="left", pad=9, fontsize=11, color=color, weight="semibold")
    ax.tick_params(colors=MUTED, labelsize=9, length=0, pad=5)
    ax.set_axisbelow(True)
    ax.grid(color="#d8e3ed", linewidth=.65)
    for spine in ax.spines.values():
        spine.set_visible(False)
    if widths is not None:
        if log:
            ax.set_xscale("log")
            ax.xaxis.set_minor_locator(NullLocator())
        ax.set_xticks(widths, labels=widths)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
    return ax


def style(method, color, size=5):
    if method == FV:
        return dict(color=MUTED, ls="--", lw=1.6, marker="o", ms=size+1,
                    markerfacecolor="white", markeredgewidth=1.3)
    return dict(color=color, ls="-", lw=2, marker="D", ms=size, markeredgewidth=.8)


def row_heading(fig, case, height):
    title, ref, end = CASES[case]
    grid = "N × 4N × N" if case == BEAMS else "N³"
    fig.text(.046, height, title, size=14, weight="bold", color=INK)
    fig.text(.215, height, f"{grid}    /    t = {end:g}    /    {ref}", size=10, color=MUTED)


def convergence(studies, grids, path):
    fig = figure("Radiation energy error on matched grids",
                 "Mean absolute error over the full volume. Grid width N and error use log scales.", 8.25)
    for i, case in enumerate(CASES):
        top = .823 - .393*i
        row_heading(fig, case, top)
        ns = grids[case]
        errors = [s[case][n]["error_"+k] for s in studies.values() for n in ns for k in CLOSURES]
        for j, (k, (color, *_)) in enumerate(CLOSURES.items()):
            left = .078 + .316*j
            ax = axes(fig, [left, top-.27, .26, .203], k, ns, color=color, log=True)
            error_axis(ax, errors)
            rates = []
            for method, study in studies.items():
                values = [study[case][n]["error_"+k] for n in ns]
                ax.plot(ns, values, **style(method, color))
                if len(ns) > 1:
                    p = np.log(values[-2]/values[-1])/np.log(ns[-1]/ns[-2])
                    rates.append(f"{'FV' if method == FV else 'DG'}  p = {p:.2f}")
            if rates:
                label = f"N = {ns[-2]} → {ns[-1]}      " + "      ".join(rates)
                fig.text(left, top-.324, label, size=9, color=MUTED)
    fig.text(.046, .044, "p uses the last two matched grids. Beam errors compare cell means with "
             "rays. Sphere errors use the steady transport solution at cell centers.", size=10, color=INK)
    fig.savefig(path, dpi=155)


def refinement(studies, grids, path):
    fig = figure("Grid changes and closure differences",
                 "Mean absolute differences in radiation energy density. Each adjacent pair of panels "
                 "shares its vertical scale.", 8.25, legend=False)
    for i, case in enumerate(CASES):
        top = .823 - .382*i
        row_heading(fig, case, top)
        for group, fields in enumerate(([f"change_{k}" for k in CLOSURES], GAPS)):
            ns = grids[case]
            if not group:
                ns = [n for n in ns if n % 2 == 0 and n//2 in ns]
            limits = []
            for j, (method, study) in enumerate(studies.items()):
                label = "Closure gap" if group else "Grid change"
                left = .063 + .24*(2*group+j)
                ax = axes(fig, [left, top-.279, .19, .21], f"{label}   /   {method}", ns)
                if not ns:
                    ax.text(.5, .5, "No matching grid doublings", transform=ax.transAxes,
                            ha="center", va="center", color=MUTED)
                    ax.set_yticks([])
                    continue
                for field, (color, marker, size, ls) in zip(fields, CLOSURES.values()):
                    series = [study[case][n][field] for n in ns]
                    legend = field.split("_", 1)[1].replace("_", "–")
                    ax.plot(ns, series, color=color, marker=marker, ms=size, ls=ls, lw=1.8,
                            markerfacecolor=color if marker == "D" else "none",
                            markeredgewidth=1.3, label=legend)
                limits.append(ax)
                if j == 0:
                    ax.legend(loc="upper center", bbox_to_anchor=(1.13, -.17), ncol=3,
                              fontsize=9, frameon=False, labelcolor=INK, borderaxespad=0)
            if limits:
                high = max(ax.get_ylim()[1] for ax in limits)
                for ax in limits:
                    ax.set_ylim(-.06*high, high)
    fig.text(.046, .063, "N is the fine grid width. For each doubling, eight fine cell means "
             "are averaged onto the parent cell before subtraction.", size=10, color=INK)
    fig.text(.046, .028, "Closure gaps compare fields at identical N. Curves can coincide. "
             "The grid change includes the effect of sampling the emitting region.", size=9.5, color=MUTED)
    fig.savefig(path, dpi=155)


def beam_profiles(studies, roots, ns, path):
    n = ns[-1]
    x = (np.arange(n)+.5)/n
    ray = np.linspace(0, 1, 501)
    exact = sum(np.maximum(0, 1-abs(ray-c)/.1) for c in (.25, .75))
    profiles = {}
    for method, root in roots.items():
        data = studies[method][BEAMS][n]
        if root.is_file():
            table = np.genfromtxt(root, delimiter=",", names=True)
            table = table[table["width"] == n]
            if len(table) != n or not np.allclose(table["x"], x, atol=1.e-13, rtol=0):
                raise ValueError(f"Inconsistent beam coordinates in {root}")
        for k in CLOSURES:
            cut = table[k] if root.is_file() else beam_cut(energy(root, BEAMS, n, k, data["digest_" + k]))
            if not np.isclose(cut @ band(n, n, .4, .6), data["dark_E_" + k], rtol=1e-9, atol=1e-14):
                raise ValueError(f"Dark-band data mismatch for {method} {k} N={n}")
            profiles[method, k] = cut
    peak = max(max(cut) for cut in profiles.values())
    dark = max(s[BEAMS][w]["dark_E_"+k] for s in studies.values() for w in ns for k in CLOSURES)
    fig = figure("Light after the first crossing",
                 f"N = {n}   /   t = 6   /   Profiles average cell means over 0.45 ≤ y, z ≤ 0.55. "
                 "The shaded band should stay dark.", 9.8)
    for i, (k, (color, *_)) in enumerate(CLOSURES.items()):
        bottom = .68 - .285*i
        for j, title in enumerate(("Continuum rays and simulation", "Numerical profiles",
                                   "Mean energy in the dark band")):
            left = .073 + .318*j
            profile = j != 2
            ax = axes(fig, [left, bottom, .262, .175], f"{k}    /    {title}",
                      None if profile else ns, color=color)
            if profile:
                ax.axvspan(.4, .6, color="#e2e9f2")
                ax.set_xlim(0, 1)
                if j == 0:
                    ax.plot(ray, exact, color=INK, ls=":", lw=1.8)
            for method, study in studies.items():
                values = (profiles[method, k] if profile else
                          [study[BEAMS][w]["dark_E_"+k] for w in ns])
                ax.plot(x if profile else ns, values, markevery=max(1, n//15) if profile else 1,
                        **style(method, color, 3.8 if profile else 5))
            upper = (max(1, peak), peak, dark)[j]
            ax.set_ylim(0, 1.08*upper if upper > 0 else 1)
            ax.set_xlabel("Position x" if profile else "Grid width N", color=MUTED, fontsize=9)
    fig.text(.046, .031, "Dotted triangles show the continuum ray solution. The dark band covers "
             "0.4 ≤ x ≤ 0.6. Coarse cells can straddle the edges of the sampling region.",
             color=INK, size=10)
    fig.savefig(path, dpi=155)


def sphere_profiles(studies, roots, n, out):
    """Cut along +x through the same central z plane shown in the movie."""
    from volume_radiation_reference import _sphere

    center = n//2
    x = (np.arange(center)+.5)*4/n
    radius = np.sqrt(x*x + 2*(2/n)**2)
    exact = _sphere(radius, 8.)[0]
    profiles = {}
    for method, root in roots.items():
        for k in CLOSURES:
            if root.is_file():
                name = f"{SPHERE}_3d_{k.lower()}"
                path = root.parent / name / str(n) / (name + ".npz")
                with np.load(path, allow_pickle=False) as frames:
                    t = frames["times"]
                    plane = frames[str(len(t)-1)]
                    if (not np.isclose(t[-1], CASES[SPHERE][2], atol=1.e-12, rtol=0)
                            or tuple(frames["grid"]) != (n,)*3 or plane.shape != (n, n)):
                        raise ValueError(f"Unexpected frame in {path}")
            else:
                digest = studies[method][SPHERE][n]["digest_" + k]
                plane = energy(root, SPHERE, n, k, digest)[center]
            profiles[method, k] = plane[center, center:].copy()

    with (out/"sphere_profiles.csv").open("w", newline="") as f:
        table = csv.writer(f, lineterminator="\n")
        table.writerow(["width", "x", "y", "z", "r", "transport",
                        *(f"{m}_{k}" for m in ("FV", "DG") for k in CLOSURES)])
        for i in range(center):
            table.writerow([n, x[i], 2/n, 2/n, radius[i], exact[i],
                            *(v[i] for v in profiles.values())])

    fig = figure("Emission across the sphere surface",
                 f"N = {n}   /   t = 5   /   Cut along +x with y = z = {2/n:.5g}. "
                 "Shading marks the interior. The dotted curve is steady transport.", 8.)
    extent = max(np.max(np.abs(cut - exact)) for cut in profiles.values())
    fine = np.linspace(0, 2, 1001)
    transport = _sphere(fine, 8.)[0]
    for j, (k, (color, *_)) in enumerate(CLOSURES.items()):
        for delta in (0, 1):
            title = "E minus transport" if delta else "Radiation energy E"
            ax = axes(fig, [.075 + .316*j, .544 - .388*delta, .26, .25],
                      f"{k}    /    {title}", color=color)
            ax.axvspan(0, 1, color="#e4edf5")
            ax.set_xlim(0, 2)
            if delta:
                ax.axhline(0, color=INK, lw=1)
                ax.set_ylim(-1.12*extent, 1.12*extent)
                ax.set_xlabel("Radius", color=MUTED, size=10)
            else:
                ax.plot(fine, transport, color=INK, ls=":", lw=1.8)
                ax.set_ylim(0, 1.06)
            for method in studies:
                values = profiles[method, k]
                ax.plot(radius, values - exact if delta else values, **style(method, color))
    fig.text(.046, .039, "Markers are cell means plotted at their center radii. "
             "Signed differences use the transport value at the cell center.", size=10, color=INK)
    fig.savefig(out/"dg_sphere_cut.png", dpi=155)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("dg_root", type=Path)
    parser.add_argument("dg_results", type=Path)
    parser.add_argument("dg_refinement", type=Path)
    parser.add_argument("fv_root", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--fv-results", type=Path, default=HERE/"volume_results.csv")
    parser.add_argument("--fv-refinement", type=Path, default=HERE/"volume_figures/refinement.csv")
    parser.add_argument("--sphere-cut", action="store_true",
                        help="Plot the finest sphere cut from raw volumes or packed movie frames")
    parser.add_argument("--beams", nargs="+", type=int, metavar="N")
    parser.add_argument("--sphere", nargs="+", type=int, metavar="N")
    args = parser.parse_args()
    studies = {FV: read_study(args.fv_results, args.fv_refinement),
               DG: read_study(args.dg_results, args.dg_refinement)}
    grids = {BEAMS: match(studies, BEAMS, args.beams), SPHERE: match(studies, SPHERE, args.sphere)}
    args.out.mkdir(parents=True, exist_ok=True)
    print("Matched grid widths", grids)
    convergence(studies, grids, args.out/"dg_convergence.png")
    refinement(studies, grids, args.out/"dg_refinement.png")
    roots = {FV: args.fv_root, DG: args.dg_root}
    if args.sphere_cut:
        sphere_profiles(studies, roots, grids[SPHERE][-1], args.out)
    beam_profiles(studies, roots, grids[BEAMS],
                  args.out/"dg_beam_cut.png")


if __name__ == "__main__":
    main()
