"""Compare P1 sphere treatments. See bow_shock_primitive.md and follow-up studies."""
import argparse
import csv
import math
from pathlib import Path

import bow_shock_meshes as mesh


def methods(bounds, directional=False):
    if directional:
        return "bounds", "directional"
    if bounds:
        return "primitive", "bounds"
    return "adaptive", "primitive"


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


def compare(work, out, bounds=False, directional=False):
    reference, method = methods(bounds, directional)
    primary, repeats, norms, samples = [], [], [], []
    previous = {}
    for n in mesh.SIZES:
        times = (16, 32, 40) if n == 49 else (16, 32)
        base = work / "data" / f"{method}_{n}_12345"
        control = work / "data" / f"{reference}_{n}"
        h = mesh.history(base.with_suffix(".csv"), n, times[-1])
        old = mesh.history(control.with_suffix(".csv"), n, times[-1])
        assert h["mirror_rms"][0] == old["mirror_rms"][0]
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
            if directional:
                primary[-1].update(sector_rms=sector_rms(state[0], n),
                                   bounds_sector_rms=sector_rms(ref[0], n))
            norms.append(dict(end=end, first=reference, n=n, second=method, m=n,
                              **mesh.distances(ref, n, state, n)))
        for i in sorted(keep):
            samples.append(dict(n=n, step=i, time=i/(4*n), **{
                reference: old["mirror_rms"][i], method: h["mirror_rms"][i]}))
        for seed in ((12346, 12347, 12348) if n == 49 else (12346,)):
            rep = mesh.history(work / "data" / f"{method}_{n}_{seed}.csv", n, 16)
            initial = rep["mirror_rms"][0]
            assert initial != h["mirror_rms"][0]
            repeats.append(dict(n=n, seed=seed, initial=initial, **mesh.windows(n, 16, rep)))
    out.mkdir(parents=True, exist_ok=True)
    for suffix, rows in [("", primary), ("_seeds", repeats), ("_history", samples),
                         ("_l1", norms), ("_waves", mesh.waves(work, (method,)))]:
        mesh.write(out / f"bow_shock_{method}{suffix}.csv", rows)


def plot(out, bounds=False, directional=False):
    import matplotlib as mpl
    mpl.use("Agg")
    import matplotlib.pyplot as plt

    reference, method = methods(bounds, directional)
    labels = ("Uniform", "By field") if bounds else ("Conserved", "Primitive")
    if directional:
        labels = ("By field", "Directional viscosity")
    with (out / f"bow_shock_{method}_history.csv").open() as f:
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
        for field, label, color in ((reference, labels[0], "#ba4c23"),
                                    (method, labels[1], "#007766")):
            ax.semilogy([float(r["time"]) for r in data], [float(r[field]) for r in data],
                        color=color, label=label, lw=1.8)
        ax.set_title(f"{n}³", loc="left", fontsize=12, weight="bold", color=navy)
        ax.set_xlim(7, 40 if n == 49 else 32)
        ax.set_xticks([7, 12, 16, 20, 24, 28, 32] + ([36, 40] if n == 49 else []))
        ax.set_ylim(1e-16 if directional else 1e-15, 1e-10 if bounds or directional else 1e-8)
        ax.set_yticks([1e-16, 1e-14, 1e-12, 1e-10] if directional else
                      [1e-14, 1e-12, 1e-10] if bounds else [1e-14, 1e-12, 1e-10, 1e-8])
        ax.minorticks_off()
    title = "Flux treatment" if directional else ("Slope bounds" if bounds else "Slope variables")
    fig.legend(*axes[0, 0].get_legend_handles_labels(),
               title=title, frameon=False,
               loc="upper right", bbox_to_anchor=(.98, .985), ncol=2, columnspacing=1.6)
    fig.text(.035, .038, "Flow time t    ·    Dashed lines mark t = 16. Curves include quarter-time samples and both methods’ window peaks.",
             color=gray)
    fig.savefig(out / f"bow_shock_{method}.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--work", type=Path, help="Analyze raw runs before plotting")
    parser.add_argument("--no-plot", action="store_true")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--directional", action="store_true",
                       help="Compare field bounds with and without directional viscosity")
    group.add_argument("--bounds", action="store_true",
                       help="Compare field-specific and uniform primitive bounds")
    args = parser.parse_args()
    if args.work:
        compare(args.work, args.out, args.bounds, args.directional)
    if not args.no_plot:
        plot(args.out, args.bounds, args.directional)
