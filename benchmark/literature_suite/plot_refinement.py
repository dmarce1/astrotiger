"""Plot the three closure comparisons from measure_refinement.py outputs."""
import argparse
import csv
from itertools import combinations
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Rectangle
import numpy as np

MODELS = ("M1", "M2", "M3")
ALL = (*MODELS, "M1_GLF")
PAIRS = tuple(combinations(MODELS, 2))
NAMES = {"R03": "Crossing beams", "R05": "Scattering line source", "R09": "Dusty shell"}
INK, SUB, LIGHT, GRID = "#122f45", "#425e72", "#eef4f7", "#d7e2e8"
TEAL, REF = "#00786d", "#4a5568"
LABEL = dict(M1_GLF="M1 with GLF", ref="Transport", rays="Exact rays")
STYLE = {
    "M1": ("#1460a6", "-", "o", 5.2), "M2": ("#d25812", (0, (5, 2)), "s", 6.0),
    "M3": ("#008572", (0, (1, 1.5)), "D", 3.6), "M1_GLF": ("#8d47a6", "-.", "^", 5.3),
    "ref": (REF, (0, (4, 2, 1, 2)), "", 0), "rays": (REF, (0, (4, 2, 1, 2)), "", 0),
    PAIRS[0]: ("#7953a3", "-", "o", 6), PAIRS[1]: ("#bc3e62", (0, (4, 2)), "^", 4.5),
    PAIRS[2]: ("#007b8b", (0, (1, 1.4)), "s", 4)
}
mpl.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10, "text.color": INK,
    "axes.edgecolor": GRID, "axes.labelcolor": SUB, "axes.labelsize": 9.5,
    "axes.spines.top": False, "axes.spines.right": False, "axes.titleweight": "bold",
    "axes.titlesize": 11, "axes.titlecolor": INK, "xtick.color": SUB, "ytick.color": SUB,
    "xtick.labelsize": 9, "ytick.labelsize": 9, "xtick.major.size": 3,
    "ytick.major.size": 3, "legend.fontsize": 9.5, "legend.frameon": False,
    "axes.formatter.useoffset": False, "pdf.fonttype": 42, "pdf.compression": 9,
    "savefig.dpi": 155, "axes.axisbelow": True, "lines.dash_capstyle": "round",
})


def style(key, mark=False):
    color, ls, symbol, size = STYLE[key]
    label = " / ".join(key) if isinstance(key, tuple) else LABEL.get(key, key)
    return dict(label=label, c=color, lw=1.9 if key != "M3" else 2.25, ls=ls,
                marker=symbol if mark else "", ms=size, mew=1.1,
                mfc="white" if key in ("M2", PAIRS[0]) else color)


def legend(fig, keys, x=.05, y=.84):
    handles = [Line2D([], [], **style(k, True)) for k in keys]
    fig.legend(handles=handles, loc="lower left", ncol=len(keys), borderaxespad=0, borderpad=0,
               bbox_to_anchor=(x, y), columnspacing=1.6, handlelength=3, handletextpad=.7)


def page(title, subtitle, number, note, keys=(), pairs=False):
    fig = plt.figure(figsize=(12.6, 8.25))
    fig.text(.05, .949, "ASTROTIGER    /    GRAY RADIATION", weight="bold", color=TEAL, fontsize=10)
    fig.text(.95, .949, f"QUEEN BEE     /     {number:02d}", ha="right", fontsize=10, color=SUB)
    fig.text(.05, .892, title, fontsize=22, weight="bold")
    fig.text(.05, .855, subtitle, color=SUB, fontsize=11)
    if keys:
        legend(fig, keys, y=.805)
    if pairs:
        legend(fig, PAIRS, x=.626, y=.805)
    fig.add_artist(Line2D([.05, .95], [.091, .091], color=GRID, lw=1))
    fig.text(.05, .061, note, color=SUB, va="top", linespacing=1.35, fontsize=9.5)
    return fig


def panels(fig):
    ax = fig.subplots(2, 3)
    fig.subplots_adjust(left=.073, right=.953, top=.727, bottom=.178, wspace=.284, hspace=.58)
    for a in ax.flat:
        a.grid(axis="y", lw=.65, color=GRID)
    return ax.flat


def axis(a, title, xlabel, ns=None, zero=False):
    a.set_title(title, loc="left", pad=9)
    a.set_xlabel(xlabel)
    if ns is not None:
        a.set_xscale("log", base=2)
        a.set_xticks(ns, [str(n) for n in ns])
        a.minorticks_off()
        a.set_xlim(ns[0] / 1.15, ns[-1] * 1.15)
    if zero:
        a.set_ylim(0, None)
    a.margins(y=.12)


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


class Study:
    def __init__(self, root):
        runs = read(root / "runs.csv")
        self.run = {(r["case"], int(r["N"]), r["model"]): r for r in runs}
        self.ns = {c: sorted({n for k, n, m in self.run if k == c}) for c in NAMES}
        self.pair = {(r["case"], int(r["N"]), r["field"], r["model"], r["other"]): r
                     for r in read(root / "pairs.csv")}
        self.change = {(r["case"], int(r["N"]), r["field"], r["model"]): float(r["self_L1"])
                       for r in read(root / "self.csv")}
        with np.load(root / "profiles.npz") as z:
            self.p = dict(z)
        self.maps = root / "maps.npz"
        self.control = ("R09", self.ns["R09"][-1], ALL[-1]) in self.run

    def series(self, c, m, key):
        return np.array([float(self.run[c, n, m][key]) for n in self.ns[c]])

    def profile(self, c, m, key, n=None):
        return self.p[f"{c}_{n or self.ns[c][-1]}_{m}_{key}"]

    def metric(self, a, c, key, title, factor=1., modes=MODELS, zero=False):
        for m in modes:
            a.plot(self.ns[c], factor * self.series(c, m, key), **style(m, True))
        axis(a, title, "Shells" if c == "R09" else "Cells across x", self.ns[c], zero)

    def compare(self, a, b, c, field="E"):
        ns = self.ns[c]
        for ij in PAIRS:
            g = [100 * float(self.pair[c, n, field, ij[0], ij[1]]["gap"]) for n in ns]
            a.plot(ns, g, **style(ij, True))
        for m in MODELS:
            b.plot(ns[1:], [100 * self.change[c, n, field, m] for n in ns[1:]], **style(m, True))
        x = "Shells" if c == "R09" else "Cells across x"
        axis(a, "Energy gap between models (%)", x, ns, True)
        if c == "R03":
            a.set_ylim(bottom=-.04 * a.get_ylim()[1])
        axis(b, "Change within each model (%)", x + " after doubling", ns[1:], True)

    def summary(self):
        cases = sum(3 * len(ns) for ns in self.ns.values())
        extra = len(self.run) - cases
        fig = page("How much does the grid change the answer?",
                   f"{cases} simulations across three moment closures" +
                   (f" and {extra} flux controls" if extra else "") +
                   ". Each row compares radiation energy at the last two resolutions.", 1,
                   "All columns use volume-weighted absolute differences divided by the first model’s fine-grid energy. A gap can exceed 100%.\n"
                   "The last refinement measures sensitivity to the grid. It cannot establish a unique closure fraction or an error bound.")
        headers = ["Problem", "Fine grid", "Models", "Fine gap", "Projected gap", "Gap change", "Sum of changes"]
        xs = [.06, .286, .407, .54, .672, .806, .941]
        for j, (x, h) in enumerate(zip(xs, headers)):
            fig.text(x, .775, h, color=SUB, weight="bold", fontsize=10, ha="left" if j < 3 else "right")
        for k, (c, title) in enumerate(NAMES.items()):
            n = self.ns[c][-1]
            size = dict(R03=f"{n} × {4*n}", R05=f"{n} × {n}", R09=f"{n} shells")[c]
            top = .754 - k * .162
            if k % 2 == 0:
                fig.add_artist(Rectangle((.05, top-.156), .90, .156, transform=fig.transFigure,
                                         fc=LIGHT, ec="none", zorder=-1))
            for j, ij in enumerate(PAIRS):
                y = top - .035 - j * .048
                if not j:
                    fig.text(xs[0], y, title, fontsize=11, weight="bold")
                    fig.text(xs[1], y, size, fontsize=10)
                fig.text(xs[2], y, " / ".join(ij), color=STYLE[ij][0], fontsize=10.5, weight="bold")
                row = self.pair[c, n, "E", ij[0], ij[1]]
                for col, key in enumerate(("gap", "projected_gap", "gap_change", "sum_change"), 3):
                    v = 100 * float(row[key])
                    s = f"{v:.2f}%" if v else "0"
                    fig.text(xs[col], y, s, ha="right", weight="bold" if col == 3 else "normal",
                             fontsize=11, color=INK if col < 6 else SUB)
        fig.text(.06, .217, "Reading the columns", weight="bold", fontsize=12, color=TEAL)
        fig.text(.06, .18,
                 "Fine gap compares the two finest fields. Projected gap compares their averages on the preceding mesh.\n"
                 "Gap change measures how much the signed difference field moved on that mesh. Sum of changes adds the two models’\n"
                 "individual refinement shifts, so a gap larger than that sum exceeds both observed shifts combined.",
                 va="top", fontsize=10.3, linespacing=1.38)
        return fig

    def beams(self):
        c = "R03"
        n = self.ns[c][-1]
        fig = page("Crossing beams", f"Two 45° beams in a periodic strip at t = 6. The finest grid has {n} × {4*n} cells.", 2,
                   "The cut averages E over 0.45 ≤ y ≤ 0.55. The shaded band lies between both exact rays after their first crossing.\n"
                   "M2 and M3 preserve the same two incident directions in this problem. Their curves and their gaps relative to M1 overlap.",
                   (*MODELS, "rays"), True)
        a, b, d, e, f, g = panels(fig)
        a.axvspan(.4, .6, color=GRID, alpha=.6)
        a.plot([0, .15, .25, .35, .65, .75, .85, 1], [0, 0, 1, 0, 0, 1, 0, 0], **style("rays"))
        for m in MODELS:
            a.plot(self.profile(c, m, "x"), self.profile(c, m, "E"), **style(m))
        axis(a, "Energy after the crossing", "Transverse coordinate x", zero=True)
        a.set_xlim(0, 1)
        b.axhline(0, **style("rays"))
        self.metric(b, c, "dark_E", "Mean E in shaded band", zero=True)
        d.axhline(100, **style("rays"))
        self.metric(d, c, "exit_flux", "Exit flux / exact flux (%)", factor=100 * np.sqrt(2) / .2)
        self.metric(e, c, "ray_L1", "Mean |E − exact rays|", zero=True)
        self.compare(f, g, c)
        return fig

    def line(self):
        c = "R05"
        n = self.ns[c][-1]
        fig = page("Scattering line source", f"A unit isotropic pulse at t = 1 on [−2, 2]². The finest grid has {n} × {n} cells.", 3,
                   "The transport curve integrates the singular front over rings (Bennett & McClarren, Eqs. 38–41). The dashed vertical marks r = 1.\n"
                   "The pulse starts in four cells whose width shrinks with refinement. The second moment can agree even when radial profiles differ.",
                   (*MODELS, "ref"), True)
        a, b, d, e, f, g = panels(fig)
        for ax in a, b:
            ax.axvline(1, color="#9aa9b4", ls="--", lw=1.1)
        r = self.profile(c, "M1", "radius")
        h = 4 / n
        exact = self.p[f"R05_{n}_exact"]
        for m in ("ref", *MODELS):
            y = exact if m == "ref" else self.profile(c, m, "enclosed")
            density = np.diff(y, prepend=0) / h if m == "ref" else self.profile(c, m, "dEdr")
            a.plot(r - h / 2, density, **style(m))
            b.plot(np.r_[0, r], np.r_[0, y], **style(m))
        axis(a, "Energy per unit radius", "Radius", zero=True)
        axis(b, "Enclosed energy", "Radius", zero=True)
        for ax in a, b:
            ax.set_xlim(0, 1.35)
        d.axhline(4 / (3 * np.e), **style("ref"))
        self.metric(d, c, "mean_r2", "Second moment  ∫ r² E dA")
        self.metric(e, c, "cdf_L1", "Integrated enclosed energy error", zero=True)
        self.compare(f, g, c)
        return fig

    def dust(self):
        c = "R09"
        n = self.ns[c][-1]
        note = ("The flux control tests the M1 sensitivity." if self.control else "Use caution when interpreting the differences.")
        fig = page("Dusty shell", f"Radiation pressure at t = 0.125 r₀ / (2 km/s). The finest grid has {n:,} shells, with r₀ = 5 pc and a fixed reduced light speed.", 4,
                   "Mass per unit radius integrates to one in r / r₀. Radius and signed gas velocity use shell mass as the weight.\n"
                   "M1 uses HLL radiation fluxes. M2 and M3 use unit signal speeds. " + note,
                   MODELS, True)
        a, b, d, e, f, g = panels(fig)
        for m in MODELS:
            r = self.profile(c, m, "r")
            a.semilogy(r, self.profile(c, m, "E") * 1e9, **style(m))
            b.plot(r, self.profile(c, m, "mass"), **style(m))
        axis(a, "Radiation E  (10⁻⁹ erg cm⁻³)", "Radius / r₀")
        a.set_xlim(0, 4)
        axis(b, "Mass per unit radius", "Radius / r₀", zero=True)
        cen = np.mean([self.series(c, m, "radius")[-1] for m in MODELS])
        span = 4 * max(self.series(c, m, "width")[-1] for m in MODELS)
        b.set_xlim(cen - span, cen + span)
        self.metric(d, c, "radius", "Mean radius / r₀")
        self.metric(e, c, "speed", "Mean radial velocity (km/s)")
        self.compare(f, g, c)
        return fig

    def maps_page(self):
        n, l = self.ns["R03"][-1], self.ns["R05"][-1]
        fig = page("Where the energy goes", f"Crossing beams at {n} × {4*n} (top) and line source at {l} × {l} (bottom). Each row uses one linear scale.", 5,
                   "Top row shows the full strip, with the direction of propagation running left to right. Bottom row shows the central part of the square.\n"
                   "The white circle marks the unit-speed light front. The full-domain comparisons use every cell, including the region outside this crop.")
        with np.load(self.maps) as arrays:
            for i, (c, left, bottom, width, height) in enumerate((
                    ("R03", .073, .650, .242, .095), ("R05", .073, .174, .242, .370))):
                keys = [c + "_" + m for m in MODELS]
                if keys[-1] not in arrays and float(self.pair[c, self.ns[c][-1], "E", "M2", "M3"]["gap"]) == 0:
                    keys[-1] = keys[1]  # Only stored once if identical in double precision.
                vmax = max(arrays[key].max() for key in set(keys))
                for j, m in enumerate(MODELS):
                    a = fig.add_axes([left + j * .281, bottom, width, height])
                    u = arrays[keys[j]]
                    if not i:
                        a.set_title(m, fontsize=13, color=STYLE[m][0], pad=10)
                        a.set_xlabel("y")
                        a.set_yticks([0, .5, 1])
                        if not j:
                            a.set_ylabel("x")
                    else:
                        a.add_patch(Circle((0, 0), 1, ec="white", ls=(0, (3, 3)), lw=1, fill=False))
                        a.set_xlim(-1.3, 1.3)
                        a.set_ylim(-1.3, 1.3)
                        a.set_xlabel("x")
                        if not j:
                            a.set_ylabel("y")
                    pic = a.imshow(u if i else u.T, origin="lower", cmap="inferno", vmin=0, vmax=vmax,
                                   extent=(-2, 2, -2, 2) if i else (0, 4, 0, 1),
                                   interpolation="antialiased", aspect="equal" if i else "auto")
                bar = fig.colorbar(pic, cax=fig.add_axes([.902, bottom, .012, height]))
                bar.ax.set_title("E", pad=5, fontsize=10)
                if not i:
                    bar.set_ticks(np.linspace(0, vmax, 3), labels=[f"{x:.2f}" for x in np.linspace(0, vmax, 3)])
        return fig

    def flux(self):
        c, glf = "R09", ALL[-1]
        ns = self.ns[c]
        fig = page("How much does the shell flux matter?",
                   "The extra M1 runs replace the interior radiation HLL flux with the unit-speed flux used by M2 and M3.", 6,
                   "Each lower panel divides the absolute field difference by the total standard M1 field. The two curves compare standard and modified M1.\n"
                   "Matching the interior wave speed leaves the angular closure, realizability checks and escaping boundary flux specific to each model.",
                   ALL)
        a, b, d, e, f, g = panels(fig)
        self.metric(a, c, "radius", "Mean radius / r₀", modes=ALL)
        self.metric(b, c, "speed", "Mean radial velocity (km/s)", modes=ALL)
        self.metric(d, c, "width", "RMS width / r₀", modes=ALL, zero=True)
        for ax, field, other, title in ((e, "E", "M2", "Energy gap to M2 (%)"),
                                         (f, "E", "M3", "Energy gap to M3 (%)"),
                                         (g, "rho", "M3", "Density gap to M3 (%)")):
            for left, right, m in (("M1", other, "M1"), (other, glf, glf)):
                y = [100 * float(self.pair[c, n, field, left, right]["gap_over_m1"]) for n in ns]
                ax.plot(ns, y, **style(m, True))
            axis(ax, title, "Shells", ns, True)
        return fig

    def sensitivity(self):
        number = 8 if self.control else 7
        fig = page("Which differences persist as the grid changes?",
                   "Columns compare pairs of models. Rows share a vertical scale. Each point uses the mesh shown and its half-resolution neighbor.",
                   number, "All three curves use the coarser mesh and the same normalization within each panel. The last points appear on page 1.\n"
                   "The signed field can change even if its norm stays fixed. A large gap with a small change is stronger evidence for a model effect.")
        keys = (("projected_gap", "Projected fine-grid gap", INK, "-", "o"),
                ("gap_change", "Change in the signed difference field", TEAL, "--", "s"),
                ("sum_change", "Sum of individual refinement shifts", "#bd5924", ":", "^"))
        handles = [Line2D([], [], c=color, ls=ls, marker=marker, ms=4, lw=2, label=label)
                   for _, label, color, ls, marker in keys]
        fig.legend(handles=handles, loc="lower left", ncol=3, bbox_to_anchor=(.05, .788),
                   borderpad=0, handlelength=3, columnspacing=2.1, fontsize=10)
        axes = fig.subplots(3, 3, sharey="row")
        fig.subplots_adjust(left=.078, right=.954, top=.724, bottom=.168, wspace=.19, hspace=.47)
        for i, (c, label) in enumerate(NAMES.items()):
            ns = self.ns[c][1:]
            for j, (left, right) in enumerate(PAIRS):
                a = axes[i, j]
                if not i:
                    a.set_title(left + " / " + right, fontsize=12, pad=10)
                if not j:
                    a.set_ylabel(("Beams", "Line source", "Dusty shell")[i] + " (%)")
                a.grid(axis="y", lw=.65, color=GRID)
                for key, _, color, ls, marker in keys:
                    y = [100 * float(self.pair[c, n, "E", left, right][key]) for n in ns]
                    a.plot(ns, y, color=color, lw=1.85, ls=ls, marker=marker, ms=4)
                a.set_xscale("log", base=2)
                a.set_xticks(ns, [str(n) for n in ns])
                a.set_xlim(ns[0] / 1.12, ns[-1] * 1.12)
                a.set_xlabel("Shells" if i == 2 else "Cells across x", labelpad=1)
            ax = axes[i, 0]
            ax.set_ylim(-.05 * ax.get_ylim()[1], None)
        return fig

    def profiles(self):
        fig = page("How the profiles change under refinement",
                   "Each column follows one closure through its last three grids. Scales match across each row.", 7 if self.control else 6,
                   "Top row shows the mean across 0.45 ≤ y ≤ 0.55. Middle row shows the energy enclosed out to r. Bottom row shows the dusty shell.\n"
                   "A narrow peak that moves with the grid can change a field norm substantially even if the bulk motion hardly changes.")
        axes = fig.subplots(3, 3, sharey="row")
        fig.subplots_adjust(left=.081, right=.95, top=.729, bottom=.169, wspace=.14, hspace=.47)
        for i, (c, label, xlabel, key) in enumerate((
                ("R03", "Beam energy", "x", "x"),
                ("R05", "Enclosed energy", "Radius", "radius"),
                ("R09", "Mass per radius", "Radius / r₀", "r"))):
            ns = self.ns[c][-3:]
            for j, m in enumerate(MODELS):
                a = axes[i, j]
                if i == 0:
                    a.set_title(m, color=STYLE[m][0], fontsize=13, pad=9)
                a.grid(axis="y", lw=.65, color=GRID)
                for n, alpha, ls in zip(ns, [.45, .77, 1], [":", "--", "-"]):
                    x = self.profile(c, m, key, n)
                    y = self.profile(c, m, ("E", "enclosed", "mass")[i], n)
                    a.plot(x, y, color=STYLE[m][0], lw=1.9, alpha=alpha, ls=ls)
                if not j:
                    a.set_ylabel(label)
                    handles = [Line2D([], [], ls=s, color=REF, lw=2.2, alpha=q, label=f"{NAMES[c]}   N = {n}"
                                      if k == 0 else str(n))
                               for k, (n, s, q) in enumerate(zip(ns, [":", "--", "-"], [.55, .8, 1]))]
                    fig.legend(handles=handles, loc="lower left", ncol=3, handlelength=1.7,
                               borderpad=0, columnspacing=.95, handletextpad=.5,
                               bbox_to_anchor=([.05, .345, .676][i], .789))
                a.set_xlabel(xlabel, labelpad=1)
                a.set_xlim(*((0, 1), (0, 1.3), (1.48, 2.32))[i])
            axes[i, 0].set_ylim(bottom=0)
        return fig


def render(source, out):
    out.mkdir(exist_ok=True, parents=True)
    report = Study(source)
    pages = ["summary", "beams", "line", "dust", "maps_page"]
    if report.control:
        pages.append("flux")
    pages.extend(("profiles", "sensitivity"))
    with PdfPages(out / "closure_convergence.pdf", metadata={
            "Title": "AstroTiger | Radiation closure convergence", "Author": "AstroTiger"}) as pdf:
        for name in pages:
            fig = getattr(report, name)()
            pdf.savefig(fig)
            fig.savefig(out / (name + ".png"))
            plt.close(fig)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("source", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    render(args.source, args.out)
