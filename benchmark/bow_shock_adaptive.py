"""Analyze matched sphere histories and P1 cell means. See bow_shock_adaptive.md."""
import argparse
import csv
from pathlib import Path

import bow_shock_meshes as mesh

SOLVERS = ("guarded", "damped", "adaptive")
BASE = "bow_shock_adaptive"


def compare(work, out):
    primary, secondary, norms, samples = [], [], [], []
    previous = {}
    for n in mesh.SIZES:
        finish = 40 if n == 49 else 32
        times = (16, 32, 40) if n == 49 else (16, 32)
        history = {}
        keep = set(range(0, 4*n*finish+1, n))
        if n == 61:
            keep.add(round(8.65*4*n))
        for solver in SOLVERS:
            name = f"{solver}_{n}.csv"
            history[solver] = mesh.history(work / "data" / name, n, finish)
            repeat = mesh.history(work / "second" / name, n, 16)
            assert repeat["mirror_rms"][0] != history[solver]["mirror_rms"][0]
            secondary.append(dict(n=n, solver=solver, initial=repeat["mirror_rms"][0],
                                  **mesh.windows(n, 16, repeat)))
        assert len({h["mirror_rms"][0] for h in history.values()}) == 1
        assert len({row["initial"] for row in secondary[-len(SOLVERS):]}) == 1
        for end in times:
            suffix = "" if end == finish else f"_{end}"
            for solver in ("adaptive", *mesh.SOLVERS):
                state = mesh.field(work / "data" / f"{solver}_{n}{suffix}.bin", n)
                h = history[solver]
                window = mesh.windows(n, end, h)
                keep.add(window["peak_step"])
                primary.append(dict(n=n, solver=solver, end=end, **window,
                                    **mesh.shape(n, state, h, end)))
                if solver == "adaptive":
                    target = state
                    if end in previous:
                        m, prev = previous[end]
                        norms.append(dict(end=end, first=solver, n=m, second=solver, m=n,
                                          **mesh.distances(prev, m, target, n)))
                    previous[end] = n, target
                else:
                    norms.append(dict(end=end, first=solver, n=n, second="adaptive", m=n,
                                      **mesh.distances(state, n, target, n)))
        for step in sorted(keep):
            samples.append(dict(n=n, step=step, time=step/(4*n),
                                **{s: h["mirror_rms"][step] for s, h in history.items()}))
    out.mkdir(parents=True, exist_ok=True)
    for suffix, rows in [("", primary), ("_seed", secondary), ("_history", samples),
                         ("_l1", norms), ("_waves", mesh.waves(work, ("adaptive",)))]:
        mesh.write(out / f"{BASE}{suffix}.csv", rows)


def plot(out):
    import matplotlib as mpl
    mpl.use("Agg")
    import matplotlib.pyplot as plt

    def read(suffix):
        with (out / f"{BASE}{suffix}.csv").open() as f:
            return list(csv.DictReader(f))

    navy, gray = "#162e45", "#496279"
    colors = ("#b54825", "#007660")
    labels = ("Fixed", "Adaptive")
    mpl.rcParams.update({"text.color": navy, "font.size": 10, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.axisbelow": True,
                         "axes.spines.left": False, "axes.edgecolor": "#b6c7d1",
                         "xtick.color": gray, "ytick.color": gray, "ytick.major.size": 0})
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.8), gridspec_kw={"width_ratios": [4, 4, 5]})
    fig.subplots_adjust(left=.052, right=.98, bottom=.17, top=.71, wspace=.23)
    fig.text(.023, .914, "Mach 20 sphere   /   Peak density reflection error",
             size=16, weight="bold")
    fig.text(.023, .843, "Mirror RMS relative to the guard alone. Below 1× is better.",
             size=11, color=gray)
    main, repeat = read(""), read("_seed")
    for ax, data, end, title in zip(axes, (main, repeat, main), (16, 16, 32),
                                   ("7 < t ≤ 16   ·   seed 12345", "7 < t ≤ 16   ·   seed 12346",
                                    "16 < t ≤ 32   ·   seed 12345")):
        peaks = {(r["solver"], int(r["n"]), int(r.get("end", 16))): float(r["peak"])
                 for r in data}
        groups = [(n, end) for n in mesh.SIZES]
        ticks = [f"{n}³" for n in mesh.SIZES]
        if end == 32:
            groups.append((49, 40))
            ticks.append("49³*")
            ax.axvline(3.5, ls=":", color="#9aaab8")
        for i, (solver, color, label) in enumerate(zip(("damped", "adaptive"), colors, labels)):
            ratios = [peaks[solver, n, t]/peaks["guarded", n, t] for n, t in groups]
            x = [k + .155*(2*i-1) for k in range(len(groups))]
            ax.bar(x, [v-1 for v in ratios], width=.28, bottom=1, color=color, label=label)
            ax.scatter(x, ratios, color=color, marker="_", s=135, linewidths=1.6, zorder=4)
        ax.set_yscale("log")
        ax.set_ylim(.045, 15)
        ax.set_yticks([.05, .1, .25, .5, 1, 2, 5, 10],
                      ["0.05×", "0.1×", "0.25×", "0.5×", "1×", "2×", "5×", "10×"])
        ax.minorticks_off()
        ax.grid(axis="y", color="#dbe5e8", lw=.8)
        ax.axhline(1, lw=1, color=navy)
        ax.set_xticks(range(len(groups)), ticks)
        ax.set_title(title, fontsize=11, color=navy, weight="bold", pad=11)
    fig.legend(*axes[0].get_legend_handles_labels(), frameon=False, loc="upper right",
               bbox_to_anchor=(.983, .97), ncol=2, handlelength=1.3, columnspacing=1.6)
    fig.text(.023, .04, "* The last pair on the right covers 32 < t ≤ 40 on 49³ only.",
             color=gray)
    fig.savefig(out / f"{BASE}.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--work", type=Path, help="measure raw runs before plotting")
    parser.add_argument("--no-plot", action="store_true")
    args = parser.parse_args()
    if args.work:
        compare(args.work, args.out)
    if not args.no_plot:
        plot(args.out)
