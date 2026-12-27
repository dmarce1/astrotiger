#!/usr/bin/env python3
"""Plot P2 sphere convergence and direction-dependent profiles.

python3 benchmark/volume_dg_sphere_plots.py measured output

The first-order reference points are shown only where actual finite-volume
results exist. All field comparisons are between P2 solutions.
"""
import argparse
from pathlib import Path

from matplotlib.lines import Line2D
import numpy as np

from volume_dg_plots import GAPS, HERE, SPHERE, axes, figure, read_study
from volume_plots import CLOSURES, INK, MUTED, error_axis


def series(ax, x, y, k, label=None):
    color, marker, size, ls = CLOSURES[k]
    ax.plot(x, y, c=color, marker=marker, ms=size, ls=ls, lw=1.8,
            markeredgewidth=1.4, markerfacecolor=color if marker == "D" else "none",
            label=label or k)


def convergence(study, fv, path):
    ns = sorted(study)
    levels = [n for n in ns if n % 2 == 0 and n//2 in study]
    common = sorted(study.keys() & fv.keys())
    if len(levels) < 2:
        raise ValueError("Need at least two complete pairs of doubled grids")
    fig = figure("Emitting sphere   /   Does the solution converge?",
                 "P2 DG   ·   SSPRK3   ·   t = 5   ·   Mean absolute differences in energy density "
                 "over the full cube. N is the number of cells per axis.", 9, legend=False)
    cols = (.073, .392, .711)
    errors = [data[n]["error_"+k] for data, widths in ((study, ns), (fv, common))
              for n in widths for k in CLOSURES]
    for j, k in enumerate(CLOSURES):
        color = CLOSURES[k][0]
        ax = axes(fig, [cols[j], .602, .255, .206], f"{k}    /    Error against transport",
                  ns, color=color, log=True)
        error_axis(ax, errors)
        if common:
            ax.plot(common, [fv[n]["error_"+k] for n in common], c=MUTED,
                    marker="o", ls="--", lw=1.3, markerfacecolor="white", ms=4.5)
        err = np.array([study[n]["error_"+k] for n in ns])
        ax.plot(ns, err, c=color, marker="D", ms=4, lw=2)
        p = np.log(err[-2]/err[-1])/np.log(ns[-1]/ns[-2])
        fig.text(cols[j], .546, f"N = {ns[-1]}     {err[-1]:.5f}        "
                 f"p ({ns[-2]} → {ns[-1]}) = {p:.2f}", size=9, color=MUTED)

    keys = [Line2D([], [], c=INK, marker="D", lw=2, ms=5, label="P2 DG")]
    if common:
        keys.append(Line2D([], [], c=MUTED, marker="o", ls="--", markerfacecolor="white",
                           label=f"First-order FV through N = {common[-1]}"))
    fig.legend(handles=keys, loc="upper right", bbox_to_anchor=(.97, .983),
               frameon=False, ncol=2, labelcolor=INK, fontsize=9)

    ax1 = axes(fig, [cols[0], .207, .255, .226], "Grid change    /    N÷2 → N", levels, log=True)
    ax2 = axes(fig, [cols[1], .207, .255, .226], "Closure gap    /    same N", ns, log=True)
    samples = []
    for key, field in zip(CLOSURES, GAPS):
        changes = [study[n]["change_"+key] for n in levels]
        gaps = [study[n][field] for n in ns]
        samples.extend(changes + gaps)
        series(ax1, levels, changes, key)
        series(ax2, ns, gaps, key, field[4:].replace("_", "–"))
    for ax in (ax1, ax2):
        error_axis(ax, samples)
        ax.legend(loc="upper center", bbox_to_anchor=(.5, -.10), ncol=3, frameon=False,
                  fontsize=8, labelcolor=INK, handletextpad=.5, columnspacing=1.1)

    bias = np.array([100*study[n]["source_volume_relative_bias"] for n in ns])
    ax = axes(fig, [cols[2], .207, .255, .226], "Emitting volume bias    /    %")
    x = np.arange(len(ns))
    ax.axhline(0, c=INK, lw=.8)
    ax.bar(x, bias, width=.64, color=np.where(bias < 0, "#ac4e29", "#347c83"))
    ax.set_xticks(x, labels=ns)
    fig.text(cols[2], .141, f"N = {ns[-1]}     {bias[-1]:+.3f}%    relative to 4π/3",
             color=MUTED, size=9)
    fig.text(.047, .077, "Transport errors use steady values at cell centers. The rate p uses "
             "two grids. Grid changes compare each parent with eight averaged children.",
             size=9.5, color=INK)
    fig.text(.047, .041, "The two difference panels share a log scale. For N ≥ 32 the cell optical "
             "depth is at most one, so the thick-face correction is inactive.",
             size=9.5, color=MUTED)
    fig.savefig(path, dpi=155)


def profiles(study, widths, path, target):
    from volume_radiation_reference import _sphere

    if not 1 <= len(widths) <= 4 or not set(widths).issubset(study):
        raise ValueError("Select one to four measured sphere grids")
    lines = np.genfromtxt(path, delimiter=",", names=True, dtype=None, encoding="utf-8")
    curves = {}
    bound = 0
    for n in widths:
        for name in ("axis", "diagonal"):
            cut = lines[(lines["width"] == n) & (lines["line"] == name)]
            x = (np.arange(n//2)+.5)*4/n
            y = x if name == "diagonal" else 2/n
            if (len(cut) != len(x) or not np.allclose(cut["x"], x)
                    or not np.allclose(cut["y"], y) or not np.allclose(cut["z"], y)
                    or not np.allclose(cut["r"], np.sqrt(x*x+2*y*y))
                    or not np.allclose(cut["transport"], _sphere(cut["r"], 8.)[0])):
                raise ValueError(f"Invalid sphere line {name} at N={n}")
            curves[n, name] = cut
            for k in CLOSURES:
                if not np.isfinite(cut[k]).all() or cut[k].min() < 0:
                    raise ValueError(f"Invalid {k} energy in {name} at N={n}")
                bound = max(bound, np.abs(cut[k]-cut["transport"]).max())

    fig = figure("Radiation near the sphere surface",
                 "P2 DG   ·   SSPRK3   ·   t = 5   ·   Markers indicate cell means at their "
                 "center radii. Shading marks the source interior.", 10, legend=False)
    fine = np.linspace(0, 2, 1501)
    exact = _sphere(fine, 8.)[0]
    colors = ("#8796a6", "#cc6417", "#1464ae", "#00816b")[-len(widths):]
    for j, k in enumerate(CLOSURES):
        for i, (direction, title) in enumerate((("axis", "Energy along +x"),
                                              ("axis", "E − transport along +x"),
                                              ("diagonal", "E − transport on diagonal"))):
            ax = axes(fig, [.074+.318*j, .647-.258*i, .255, .176],
                      f"{k}    /    {title}", color=INK)
            ax.axvspan(0, 1, color="#e4edf5")
            if i:
                ax.set_xlim(0.4, 2 if i == 1 else 3.5)
                ax.axhline(0, c=INK, lw=.8)
                ax.set_ylim(-1.08*bound, 1.08*bound)
            else:
                ax.set_xlim(0, 2)
                ax.plot(fine, exact, c=INK, lw=1.7, ls=":", label="Transport")
                ax.set_ylim(0, 1.06)
            for idx, (n, color) in enumerate(zip(widths, colors)):
                cut = curves[n, direction]
                values = cut[k]-cut["transport"] if i else cut[k]
                ax.plot(cut["r"], values, color=color, marker="os^D"[idx], ms=3.4,
                        lw=1.4 if n != widths[-1] else 2, label=f"N = {n}")
            if i == j == 0:
                fig.legend(*ax.get_legend_handles_labels(), loc="upper right", ncol=5,
                           frameon=False, labelcolor=INK, fontsize=9, handletextpad=.5,
                           columnspacing=1, bbox_to_anchor=(.97, .982))
            if i == 2:
                ax.set_xlabel("Radius", color=MUTED, size=9)
    fig.text(.046, .046, "The +x cut has y = z = 2/N. The diagonal has x = y = z. "
             "The signed differences share one vertical scale across both directions.",
             size=10, color=INK)
    fig.savefig(target, dpi=155)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("measured", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--widths", type=int, nargs="+", default=[24, 32, 48, 64],
                        help="Widths to display on the profile plot only")
    parser.add_argument("--fv-results", type=Path, default=HERE/"volume_results.csv")
    parser.add_argument("--fv-refinement", type=Path, default=HERE/"volume_figures/refinement.csv")
    args = parser.parse_args()
    study = read_study(args.measured/"results.csv", args.measured/"refinement.csv")[SPHERE]
    fv = read_study(args.fv_results, args.fv_refinement)[SPHERE]
    args.out.mkdir(parents=True, exist_ok=True)
    convergence(study, fv, args.out/"sphere_convergence.png")
    profiles(study, sorted(set(args.widths)), args.measured/"sphere_lines.csv",
             args.out/"sphere_profiles.png")


if __name__ == "__main__":
    main()
