"""Compare P1 sphere treatments. See bow_shock_primitive.md and follow-up studies."""
import argparse
import csv
import math
from pathlib import Path

import bow_shock_meshes as mesh


# Each study compares against its immediate predecessor.
STUDIES = {
    "primitive": ("adaptive", "Conserved", "Primitive"),
    "bounds": ("primitive", "Uniform", "By field"),
    "directional": ("bounds", "By field", "Directional viscosity"),
    "relaxation": ("directional", "Previous", "Revised"),
    "selective": ("relaxation", "Relaxed", "Selective"),
    "projected": ("selective", "Selective", "Projected"),
    "focused": ("projected", "Projected", "Focused"),
    "oblique": ("focused", "Focused", "Oblique"),
    "acoustic": ("oblique", "Oblique", "Acoustic"),
    "settled": ("acoustic", "Acoustic", "Settled"),
    "shaped": ("settled", "Settled", "Shaped"),
}

TARGET_STUDIES = ("selective", "projected", "focused", "oblique", "acoustic", "settled", "shaped")


def result_stem(method):
    # The earlier HLLC acoustic compression study uses bow_shock_acoustic.
    return "bow_shock_acoustic_startup" if method == "acoustic" else f"bow_shock_{method}"


def sector_rms(density, n):
    """Use the nose mirror norm on every cell in the spherical sector."""
    error = norm = 0.
    for i in range(n):
        di = (n - 1 - 2*i) * n*n
        for j in range(n):
            dj = (n - 1 - 2*j) * n
            start = (i*n + j) * n
            for k in range(start, start + n):
                rho = density[k]
                error += (rho - density[k+di])**2 + (rho - density[k+dj])**2
                norm += 2 * rho*rho
    return math.sqrt(error / norm)


def compare(work, out, method="primitive"):
    reference = STUDIES[method][0]
    primary, repeats, norms, samples = [], [], [], []
    previous = {}
    drift = []
    for n in mesh.SIZES:
        times = (16, 32, 40) if n == 49 else (16, 32)
        base = work / "data" / f"{method}_{n}_12345"
        control = work / "data" / f"{reference}_{n}"
        h = mesh.history(base.with_suffix(".csv"), n, times[-1])
        old = mesh.history(control.with_suffix(".csv"), n, times[-1])
        assert h["mirror_rms"][0] == old["mirror_rms"][0]
        if method in ("relaxation", *TARGET_STUDIES):
            for end in range(4, times[-1] + 1, 4):
                row = dict(n=n, end=end)
                for label, history in ((reference, old), (method, h)):
                    # Both endpoints belong to the standoff interval.
                    a = history["standoff"][(end-4)*4*n:end*4*n+1]
                    row[label + "_range"] = max(a) - min(a)
                    row[label + "_drift"] = a[-1] - a[0]
                drift.append(row)
        keep = set(range(0, 4*n*times[-1]+1, n))
        if n == 61:
            keep.add(round(8.65*4*n))
        for end in times:
            suffix = ".bin" if end == times[-1] else f"_{end}.bin"
            state = mesh.field(base.with_name(base.name + suffix), n)
            metrics = mesh.windows(n, end, h)
            primary.append(dict(n=n, end=end, **metrics, **mesh.shape(n, state, h, end)))
            keep.update((metrics["peak_step"], mesh.windows(n, end, old)["peak_step"]))
            if end in previous:
                m, fields = previous[end]
                norms.append(dict(end=end, first=method, n=m, second=method, m=n,
                                  **mesh.distances(fields, m, state, n)))
            previous[end] = n, state
            ref = mesh.field(control.with_name(control.name + suffix), n)
            if method in ("directional", "relaxation", *TARGET_STUDIES):
                primary[-1]["sector_rms"] = sector_rms(state[0], n)
                primary[-1][reference + "_sector_rms"] = sector_rms(ref[0], n)
            norms.append(dict(end=end, first=reference, n=n, second=method, m=n,
                              **mesh.distances(ref, n, state, n)))
        for i in sorted(keep):
            samples.append(dict(n=n, step=i, time=i/(4*n), **{
                reference: old["mirror_rms"][i], method: h["mirror_rms"][i]}))
        if method in TARGET_STUDIES and n != 49:
            continue
        for seed in ((12346, 12347, 12348) if n == 49 else (12346,)):
            rep = mesh.history(work / "data" / f"{method}_{n}_{seed}.csv", n, 16)
            initial = rep["mirror_rms"][0]
            assert initial != h["mirror_rms"][0]
            repeats.append(dict(n=n, seed=seed, initial=initial, **mesh.windows(n, 16, rep)))
    out.mkdir(parents=True, exist_ok=True)
    if method in ("relaxation", *TARGET_STUDIES):
        mesh.write(out / f"{result_stem(method)}_standoff.csv", drift)
    for suffix, rows in [("", primary), ("_seeds", repeats), ("_history", samples),
                         ("_l1", norms), ("_waves", mesh.waves(work, (method,)))]:
        mesh.write(out / f"{result_stem(method)}{suffix}.csv", rows)


def plot_windows(out, plt, table):
    """Compare both time windows to the acoustic startup baseline."""
    style = (("settled", "Settled", "#ae502d", "s"),
             ("shaped", "Shaped", "#067569", "D"))
    nrows = len(mesh.SIZES)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.75), sharex=True)
    fig.subplots_adjust(left=.082, right=.97, top=.72, bottom=.185, wspace=.22)
    navy, gray = "#162f46", "#486176"
    fig.text(.034, .91, "Mach 20 sphere    /    Axial standoff variation", color=navy,
             fontsize=16, weight="bold")
    fig.text(.034, .84, "Range divided by the acoustic startup range on the same grid."
             "  Smaller is better.", color=gray, fontsize=11)
    windows = {}
    for method in ("acoustic", "settled", "shaped"):
        windows[method] = {(int(r["n"]), int(r["end"])): float(r[method + "_range"])
                           for r in table(method, "_standoff")}
    for ax, end in zip(axes, (28, 32), strict=True):
        ax.set_title(f"t = {end - 4}–{end}", loc="left", color=navy,
                     weight="bold", fontsize=12)
        ax.axvline(1., lw=1.3, color="#47668c", ls="--", zorder=0)
        ax.set_yticks(range(nrows), [f"{n}³" for n in mesh.SIZES])
        ax.set_ylim(nrows-.5, -.5)
        ax.grid(axis="x", color="#dfe6ed")
        for j, (method, label, color, mark) in enumerate(style):
            values = [windows[method][n, end] / windows["acoustic"][n, end]
                      for n in mesh.SIZES]
            ax.scatter(values, [k + (j-.5)*.26 for k in range(nrows)], label=label,
                       s=48, color=color, marker=mark, zorder=3)
        ax.set_xlim(left=0.)
        ax.tick_params(colors=gray, axis="both", labelsize=10, length=0, pad=6)
        ax.spines[:].set_visible(False)
    fig.legend(*axes[0].get_legend_handles_labels(), frameon=False, loc="upper right",
               bbox_to_anchor=(.98, .986), ncol=2, columnspacing=1., handletextpad=.3)
    fig.text(.034, .045, "Each range includes both endpoints and every intervening step."
             "  The dashed line marks acoustic startup.", color=gray, fontsize=10)
    fig.savefig(out / "bow_shock_shaped.png", dpi=160)
    plt.close(fig)


def plot_targets(out, plt, study):
    """Compare each diagnostic to its target at the matching time and seed."""
    def table(method, suffix=""):
        path = out / f"{result_stem(method)}{suffix}.csv"
        if method != study and not path.exists():
            path = Path(__file__).parent / "results" / path.name
        with path.open() as f:
            return list(csv.DictReader(f))

    if study == "shaped":
        return plot_windows(out, plt, table)

    standoff_grids = (37, 61) if study == "settled" else (37,)

    def measurements(method):
        primary = {(int(r["n"]), int(r["end"])): r for r in table(method)}
        peaks = {int(r["seed"]): float(r["peak"]) for r in table(method, "_seeds")
                 if r["n"] == "49"}
        peaks[12345] = float(primary[49, 16]["peak"])
        pressure = {(int(r["n"]), int(r["m"])): float(r["p_rel_L1"])
                    for r in table(method, "_l1") if r["end"] == "32"}
        return [
            [peaks[seed] for seed in range(12345, 12349)],
            [pressure[pair] for pair in zip(mesh.SIZES, mesh.SIZES[1:])],
            [float(primary[61, 32]["axis_excess_pct"])],
            [float(primary[n, 32]["standoff_range_last4"]) for n in standoff_grids],
        ]

    navy, gray = "#162f46", "#486176"
    first = "directional" if study == "selective" else "selective"
    if study == "settled":
        first = "oblique"
    settling, label = {
        "settled": ("acoustic", "Acoustic"),
        "acoustic": ("oblique", "Oblique"),
        "oblique": ("focused", "Focused"),
        "focused": ("projected", "Projected"),
    }.get(study, ("relaxation", "Relaxed"))
    styles = [(first, first.capitalize(), "#365eae", "o"),
              (settling, label, "#b95026", "s"),
              (study, STUDIES[study][2], "#007360", "D")]
    data = [measurements(style[0]) for style in styles]
    fig, axes = plt.subplots(2, 2, figsize=(11.3, 6.5))
    fig.subplots_adjust(left=.105, right=.97, top=.755, bottom=.135, hspace=.63, wspace=.32)
    fig.text(.04, .92, "Mach 20 sphere    /    Four grids",
             weight="bold", fontsize=16, color=navy)
    fig.text(.04, .867, "Each point is a measurement divided by its target. Smaller is better.",
             fontsize=11, color=gray)
    labels = [("49³    Early mirror RMS by seed", ["12345", "12346", "12347", "12348"]),
              ("Pressure L¹ at t = 32", ["25³–37³", "37³–49³", "49³–61³"]),
              ("61³    Axial density excess at t = 32", ["61³"]),
              ("37³    Standoff range over t = 28–32", ["37³"])]
    if study == "settled":
        labels[3] = ("Standoff range over t = 28–32", [f"{n}³" for n in standoff_grids])
    for i, ax in enumerate(axes.flat):
        title, rows = labels[i]
        if study == "settled":
            # Pressure and the 61³ range use oblique. Hold the other
            # three diagnostics to the newer acoustic startup results.
            oblique, acoustic, _ = data
            target = (acoustic[0], oblique[1], acoustic[2], [acoustic[3][0], oblique[3][1]])[i]
        else:
            target = data[int(i >= (1 if study == "acoustic" else 2))][i]
        ax.set_title(title, loc="left", fontsize=12, color=navy, weight="bold", pad=10)
        ax.axvline(1., color="#8699ae", lw=1.2, ls="--", zorder=0)
        ax.set_yticks(range(len(rows)), rows)
        ax.set_ylim(len(rows)-.5, -.5)
        ax.grid(axis="x", color="#dfe6ed")
        for j, (_, legend, color, marker) in enumerate(styles):
            values = [x/y for x, y in zip(data[j][i], target, strict=True)]
            yy = [k + (j-1)*(.19 if i < 2 else .25) for k in range(len(rows))]
            ax.scatter(values, yy, label=legend, s=43, color=color, marker=marker, zorder=3)
        if study == "settled" and i in (1, 2):
            ax.ticklabel_format(axis="x", useOffset=False, style="plain")
            ax.locator_params(axis="x", nbins=4)
        if i == 0 or (i == 3 and study != "settled"):
            ax.set_xscale("log")
            ax.minorticks_off()
            x0, x1 = ax.get_xlim()
            ticks = [x for x in (.05, .1, .2, .5, 1., 2., 5., 10., 20., 50., 100., 200., 500.)
                     if x0 <= x <= x1]
            ax.set_xticks(ticks, [f"{x:g}" for x in ticks])
        ax.tick_params(colors=gray, axis="both", labelsize=10, length=0, pad=6)
        ax.spines[:].set_visible(False)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), frameon=False, loc="upper right",
               bbox_to_anchor=(.98, .977), ncol=3, columnspacing=1.05, handletextpad=.35)
    targets = ("Mirror RMS uses the selective target. Other targets use the oblique run."
               if study == "acoustic" else
               f"Top row targets use the {first} run. Bottom row targets use the {label.lower()} run.")
    if study == "settled":
        targets = "Pressure and 61³ standoff use oblique. Other targets use acoustic startup."
    fig.text(.04, .038, targets + " Mirror RMS covers 7 < t ≤ 16.", fontsize=10, color=gray)
    fig.savefig(out / f"{result_stem(study)}.png", dpi=160)
    plt.close(fig)


def plot(out, method="primitive"):
    import matplotlib as mpl
    mpl.use("Agg")
    import matplotlib.pyplot as plt

    if method in TARGET_STUDIES:
        plot_targets(out, plt, method)
        return
    reference, old, new = STUDIES[method]
    flux = method in ("directional", "relaxation")
    bounds = method == "bounds"
    with (out / f"{result_stem(method)}_history.csv").open() as f:
        rows = list(csv.DictReader(f))
    navy, gray = "#172f46", "#4d6173"
    mpl.rcParams.update({"font.size": 10, "text.color": navy, "axes.labelcolor": gray,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.spines.left": False, "axes.edgecolor": "#becad3",
                         "axes.axisbelow": True, "ytick.major.size": 0,
                         "xtick.color": gray, "ytick.color": gray})
    fig, axes = plt.subplots(2, 2, figsize=(10.8, 6.1), sharey=True)
    fig.subplots_adjust(left=.08, right=.972, top=.765, bottom=.135, hspace=.48, wspace=.13)
    fig.text(.035, .918, "Mach 20 sphere   /   Density reflection error",
             weight="bold", fontsize=16)
    fig.text(.035, .86, "Relative mirror RMS in the nose cone, seed 12345. Lower is better.",
             color=gray, fontsize=11)
    for n, ax in zip(mesh.SIZES, axes.flat):
        data = [r for r in rows if int(r["n"]) == n and float(r["time"]) >= 7]
        ax.axvline(16, color="#91a7b5", ls="--", lw=1)
        ax.grid(axis="y", color="#dee5ea")
        for field, label, color in ((reference, old, "#ba4c23"),
                                    (method, new, "#007766")):
            ax.semilogy([float(r["time"]) for r in data], [float(r[field]) for r in data],
                        color=color, label=label, lw=1.8)
        ax.set_title(f"{n}³", loc="left", fontsize=12, weight="bold", color=navy)
        ax.set_xlim(7, 40 if n == 49 else 32)
        ax.set_xticks([7, 12, 16, 20, 24, 28, 32] + ([36, 40] if n == 49 else []))
        ax.set_ylim(1e-16 if flux else 1e-15, 1e-10 if bounds or flux else 1e-8)
        ax.set_yticks([1e-16, 1e-14, 1e-12, 1e-10] if flux else
                      [1e-14, 1e-12, 1e-10] if bounds else [1e-14, 1e-12, 1e-10, 1e-8])
        ax.minorticks_off()
    title = "Flux treatment" if flux else ("Slope bounds" if bounds else "Slope variables")
    fig.legend(*axes[0, 0].get_legend_handles_labels(),
               title=title, frameon=False,
               loc="upper right", bbox_to_anchor=(.98, .985), ncol=2, columnspacing=1.6)
    fig.text(.035, .038, "Flow time t    ·    Dashed lines mark t = 16. Curves include quarter-time samples and both methods’ window peaks.",
             color=gray)
    fig.savefig(out / f"{result_stem(method)}.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--work", type=Path, help="Analyze raw runs before plotting")
    parser.add_argument("--no-plot", action="store_true")
    parser.set_defaults(method="primitive")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--shaped", dest="method", action="store_const", const="shaped",
                       help="Compare both standoff windows with acoustic startup and settled")
    group.add_argument("--settled", dest="method", action="store_const", const="settled",
                       help="Compare acoustic startup and the subsequent pressure adjustment")
    group.add_argument("--acoustic", dest="method", action="store_const", const="acoustic",
                       help="Compare the oblique and acoustic treatments")
    group.add_argument("--oblique", dest="method", action="store_const", const="oblique",
                       help="Compare the focused and oblique treatments")
    group.add_argument("--focused", dest="method", action="store_const", const="focused",
                       help="Compare the projected and focused corrections")
    group.add_argument("--projected", dest="method", action="store_const", const="projected",
                       help="Compare the selective and projected corrections")
    group.add_argument("--selective", dest="method", action="store_const", const="selective",
                       help="Compare the relaxed and selective corrections")
    group.add_argument("--relaxation", dest="method", action="store_const", const="relaxation",
                       help="Compare the previous and revised directional treatments")
    group.add_argument("--directional", dest="method", action="store_const", const="directional",
                       help="Compare field bounds with and without directional viscosity")
    group.add_argument("--bounds", dest="method", action="store_const", const="bounds",
                       help="Compare field-specific and uniform primitive bounds")
    args = parser.parse_args()
    if args.work:
        compare(args.work, args.out, args.method)
    if not args.no_plot:
        plot(args.out, args.method)
