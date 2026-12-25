"""Generate the Ensman refinement report, comparison tables and per-page images."""

import matplotlib as mpl

mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, NullFormatter
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
from analysis import (
    CASES,
    MODELS,
    LEVELS,
    END,
    ROOT,
    dataset,
    restrict,
    metrics,
    constitutive,
    surface_metrics,
    dif,
    save,
)

mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Lato", "DejaVu Sans"],
        "font.size": 11,
        "pdf.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.edgecolor": "#abbcca",
        "xtick.color": "#41586b",
        "ytick.color": "#41586b",
        "axes.labelcolor": "#334d66",
        "axes.titlecolor": "#152e45",
        "ytick.major.size": 0,
        "ytick.minor.size": 0,
        "axes.axisbelow": True,
        "text.color": "#142d40",
        "lines.solid_capstyle": "round",
        "path.simplify": False,
    }
)
INK, MUTED, TEAL = "#132e46", "#405b72", "#006b71"
COLORS = ["#0068a2", "#bd4906", "#6733aa"]
PALETTE = ["#0a757c", "#a33569", "#394ba3"]
SYMBOLS = ["o", "s", "^"]
DASH = ["-", "--", ":"]
LABELS = ["M1", "M2", "M3"]
AB = ["M1–M2", "M1–M3", "M2–M3"]
FINE = LEVELS["fixed"][-1]
OUT = ROOT / "figures"


def number(x):
    return f"{x:.3g}" if x == 0 or abs(x) >= 0.001 else f"{x:.2e}"


def axislabel(x, _):
    if x >= 10000 or x < 0.0001:
        return f"{x:.0e}".replace("e-0", "e−").replace("e+0", "e")
    return f"{x:g}"


def header(k, title, note, cols=2, rows=2, size=(13.4, 8.8), tag="MATCHED TRANSPORT"):
    fig, axs = plt.subplots(rows, cols, figsize=size, squeeze=False)
    fig.subplots_adjust(
        left=0.083,
        right=0.967,
        top=0.772,
        bottom=0.145,
        hspace=0.53,
        wspace=0.25 if cols == 2 else 0.32,
    )
    fig.text(
        0.045,
        0.944,
        f"ASTROTIGER     /     ENSMAN SPHERES      •      {tag}",
        color=TEAL,
        weight="bold",
        size=10.5,
    )
    fig.text(0.955, 0.944, f"81d0eba     /     {k:02d}", ha="right", color=MUTED, size=10.5)
    fig.text(0.045, 0.882, title, size=21.4, weight="heavy", color=INK)
    fig.text(0.045, 0.84, note, size=11.7, color=MUTED)
    for ax in axs.flat:
        ax.grid(axis="y", color="#d8e4eb", lw=0.8)
        ax.tick_params(labelsize=10, pad=4)
    return fig, axs


def caption(fig, a, b):
    fig.add_artist(
        Line2D([0.045, 0.955], [0.089, 0.089], color="#d8e4eb", lw=0.85, transform=fig.transFigure)
    )
    fig.text(0.045, 0.057, a, color=INK, size=10.5)
    fig.text(0.045, 0.029, b, color=MUTED, size=10.5)


def label(ax, text):
    ax.set_title(text, loc="left", pad=10, fontsize=12.6, weight="bold")


def key(fig, names, colors, styles, markers):
    handles = [
        Line2D(
            [],
            [],
            color=colors[i],
            lw=2.15,
            ls=styles[i],
            marker=markers[i],
            ms=5.8,
            mfc="white",
            mew=1.3,
        )
        for i in range(len(names))
    ]
    fig.legend(
        handles,
        names,
        ncol=len(names),
        frameon=False,
        loc="center right",
        bbox_to_anchor=(0.97, 0.893),
        fontsize=11,
        handlelength=2.8,
        columnspacing=1.4,
    )


def mesh(ax, levels, log=True):
    ax.set_xscale("log", base=2)
    ax.set_xticks(levels, [str(n) for n in levels])
    ax.set_xlim(levels[0] * 0.92, levels[-1] * 1.09)
    ax.set_xlabel("Number of shells")
    if len(levels) >= 6 and ax.get_position().width < 0.28:
        ax.tick_params(axis="x", labelsize=8.6)
    if log:
        ax.set_yscale("log")
        ax.yaxis.set_major_formatter(FuncFormatter(axislabel))
        ax.yaxis.set_minor_formatter(NullFormatter())
        lo, hi = ax.get_ylim()
        if hi / lo < 18:
            ax.yaxis.set_major_locator(mpl.ticker.LogLocator(base=10, subs=[1, 2, 3, 5, 7]))
        elif hi / lo < 180:
            ax.yaxis.set_major_locator(mpl.ticker.LogLocator(base=10, subs=[1, 2, 5]))


def profile(ax, x, y, m):
    ax.plot(
        x,
        y,
        color=COLORS[m - 1],
        lw=[2.8, 2.35, 1.65][m - 1],
        ls=DASH[m - 1],
        marker="o" if m == 3 else None,
        mfc="white",
        ms=4.5,
        mew=1.2,
        markevery=max(1, len(x) // 19),
    )


def lines(ax, x, y, i, colors=PALETTE):
    ax.plot(
        x, y, color=colors[i], ls=DASH[i], marker=SYMBOLS[i], lw=2.15, ms=6.2, mfc="white", mew=1.6
    )


def pairdata(rows, case, region, field, i, mode="fixed"):
    return [
        r
        for r in rows
        if r["case"] == case
        and r["region"] == region
        and r["field"] == field
        and r["pair"] == AB[i].replace("–", "-")
        and r["series"] == mode
    ]


def profile_page(k, raw, rows, field, region, title, note, ylabel, unit, mode="fixed"):
    levels = LEVELS[mode]
    is_flux = field == "f"
    tag = "MATCHED TRANSPORT" if mode == "fixed" else "STANDARD DRIVER"
    fig, axs = header(k, title, note, tag=tag)
    key(fig, LABELS, COLORS, DASH, [None, None, "o"])
    for col, case in enumerate(CASES):
        ax = axs[0, col]
        label(ax, f"{case.title()}   /   {END[case]:,} s")
        lo = 2.0 if is_flux else 1.8
        if is_flux:
            ax.axvspan(2.125, 2.5, color="#e9f4f4", lw=0)
        else:
            ax.axvspan(1.875, 2.125, color="#e9f4f4", lw=0)
            ax.axvline(2, color=MUTED, lw=1, ls="--")
        for m in MODELS:
            d = restrict(raw[case, mode, m, levels[-1]], levels[-1])
            x = d["r"]
            mask = x >= lo
            profile(ax, x[mask], d[field][mask], m)
        ax.set_xlim(lo, 2.5)
        ax.set_xlabel("Radius   /   10¹⁴ cm")
        ax.set_ylabel(ylabel)
        ax = axs[1, col]
        label(ax, "Pairwise RMS difference" + unit)
        for i in range(3):
            y = [r["gap"] for r in pairdata(rows, case, region, field, i, mode)]
            lines(ax, levels, y, i)
        mesh(ax, levels)
        ax.set_ylabel("RMS" + unit)
    # Distinguish the model profiles from the three pairs.
    handles = [
        Line2D(
            [],
            [],
            color=PALETTE[i],
            lw=2.15,
            ls=DASH[i],
            marker=SYMBOLS[i],
            ms=5.5,
            mfc="white",
            mew=1.3,
        )
        for i in range(3)
    ]
    for ax in axs[1]:
        ax.legend(
            handles,
            AB,
            ncol=3,
            frameon=False,
            fontsize=9,
            loc="lower right",
            bbox_to_anchor=(1.02, 1.01),
            handlelength=2.1,
            columnspacing=1.0,
            handletextpad=0.5,
        )
    band = "2.125 to 2.5" if is_flux else "1.875 to 2.125"
    caption(
        fig,
        f"Shading marks the RMS window from {band} × 10¹⁴ cm. The material ends at 2 × 10¹⁴ cm. Top panels show {levels[-1]} shells.",
        f"RMS uses volume weights after averaging conserved fields onto {levels[0]} shells. The lower plots use logarithmic axes. See the refinement checks before attributing a gap to closure.",
    )
    return fig


def compare_page(k, rows, field, window, measure):
    levels = LEVELS["fixed"]
    fig, axs = header(
        k,
        measure,
        "Compare the gap with changes in the individual solutions and in their signed difference. The ratios measure mesh sensitivity.",
        cols=3,
    )
    key(
        fig,
        ["Gap", "Mesh sum", "Gap change"],
        [INK, "#c4520d", TEAL],
        ["-", "--", ":"],
        ["o", "s", "^"],
    )
    for row, case in enumerate(CASES):
        for i, ax in enumerate(axs[row]):
            z = pairdata(rows, case, window, field, i)
            x = [a["shells"] for a in z]
            y = [a["gap"] for a in z]
            change = [a["first_mesh_change"] + a["second_mesh_change"] for a in z[1:]]
            ax.plot(x, y, "o-", lw=2.3, color=INK, ms=6)
            ax.plot(x[1:], change, "s--", lw=2.15, color="#c4520d", ms=6.2, mew=1.4, mfc="white")
            ax.plot(
                x[1:],
                [a["change_of_difference"] for a in z[1:]],
                "^:",
                lw=2,
                color=TEAL,
                ms=6,
                mfc="white",
                mew=1.4,
            )
            mesh(ax, levels)
            label(ax, case.title() + "   /   " + AB[i])
            if i == 0:
                ax.set_ylabel("RMS" + ("  ·  K" if field == "Trad" else ""))
            ax.text(
                0.98,
                1.07,
                f"{y[-1] / change[-1]:.2f}×",
                transform=ax.transAxes,
                ha="right",
                color=TEAL,
                fontsize=12,
                weight="bold",
            )
    caption(
        fig,
        "Orange adds the two models’ RMS changes since the previous mesh. Each ratio divides the finest gap by this sum.",
        "Teal measures the RMS change of the signed difference profile. Shared discretization effects can cancel between models. All three use 80 common shells.",
    )
    return fig


def mesh_page(k, rows, mode):
    levels = LEVELS[mode][1:]
    standard = mode == "standard"
    title = "Standard problems across grids" if standard else "Each model’s change under refinement"
    subtitle = (
        "The source occupies one shell. M1 uses HLL, and M2 and M3 use Lax–Friedrichs."
        if standard
        else "The fixed source has radius 3.125 × 10¹² cm. All three models use the same nominal Lax–Friedrichs speed."
    )
    fig, axs = header(
        k, title, subtitle, cols=3, tag="STANDARD DRIVER" if standard else "MATCHED TRANSPORT"
    )
    key(fig, LABELS, COLORS, DASH, SYMBOLS)
    for j, (region, field, measure, unit) in enumerate(
        [
            ("inside", "Tgas", "Interior gas", "K"),
            ("surface", "Trad", "Surface radiation", "K"),
            ("outside", "f", "Exterior flux factor", "dimensionless"),
        ]
    ):
        for index, case in enumerate(CASES):
            ax = axs[index, j]
            label(ax, case.title() + "   /   " + measure)
            for i in range(3):
                pair = 0 if i < 2 else 1
                col = "first_mesh_change" if i == 0 else "second_mesh_change"
                data = pairdata(rows, case, region, field, pair, mode)
                lines(ax, levels, [a[col] for a in data[1:]], i, COLORS)
            mesh(ax, levels)
            ax.set_ylabel("RMS change  ·  " + unit)
    caption(
        fig,
        "Each point compares N shells with N/2 at the same time. Volumes are matched on "
        + str(levels[0] // 2)
        + " common shells. Both axes use logarithmic scales.",
        "Interior, surface and exterior are separated at radii 1.875 and 2.125 × 10¹⁴ cm. The source size changes with N."
        if standard
        else "Interior, surface and exterior are separated at radii 1.875 and 2.125 × 10¹⁴ cm. A falling line indicates smaller differences on successive meshes.",
    )
    return fig


def local_page(k, closure):
    fig, axs = header(
        k,
        "Closure laws at identical lower moments",
        "The lower closure predicts one moment. The higher model evolves it. Each comparison uses a single native cell’s state before any averaging.",
        cols=3,
        tag="LOCAL CLOSURE CHECK",
    )
    names = ["M1 pressure on M2", "M1 pressure on M3", "M2 third moment on M3"]
    key(fig, ["Surface", "Exterior"], PALETTE[:2], DASH[:2], SYMBOLS[:2])
    for i, case in enumerate(CASES):
        for j, name in enumerate(names):
            ax = axs[i, j]
            label(ax, case.title() + "   /   " + name)
            for s, region in enumerate(["surface", "outside"]):
                y = [
                    r["percent_of_rms"]
                    for r in closure
                    if r["case"] == case and r["test"] == name and r["region"] == region
                ]
                lines(ax, LEVELS["fixed"], y, s)
            mesh(ax, LEVELS["fixed"], False)
            ax.set_ylim(bottom=0)
            if j == 0:
                ax.set_ylabel("Relative RMS mismatch  ·  %")
    caption(
        fig,
        "M1 predicts P/E from F/(cE). M2 predicts Q/E from F/(cE) and P/E. Each mismatch is divided by the RMS of the corresponding evolved moment.",
        "This tests the closure on states reached by the higher model. It does not assign a fraction of the temperature error to closure or rank either model against exact transport.",
    )
    return fig


def source_page(k, raw):
    fig, axes = header(
        k,
        "The source size changes the central temperature",
        "Peak gas temperature at the same final time, using HLL for M1 and Lax–Friedrichs for M2 and M3 in both rows.",
        tag="SOURCE CONTROL",
    )
    key(fig, LABELS, COLORS, DASH, SYMBOLS)
    ns = [n for n in LEVELS["fixed"] if n in LEVELS["standard"]]
    for col, case in enumerate(CASES):
        for row in [0, 1]:
            ax = axes[row, col]
            label(
                ax,
                case.title()
                + ("   /   One-shell source" if not row else "   /   Fixed source radius"),
            )
            for i, m in enumerate(MODELS):
                mode = "standard" if not row else ("hll" if m == 1 else "fixed")
                y = [np.max(raw[case, mode, m, n]["Tgas"]) / 1000 for n in ns]
                lines(ax, ns, y, i, COLORS)
            mesh(ax, ns, False)
            ax.set_ylabel("Peak gas temperature  ·  kK")
        lo = min(a.get_ylim()[0] for a in axes[:, col])
        hi = max(a.get_ylim()[1] for a in axes[:, col])
        for a in axes[:, col]:
            a.set_ylim(lo, hi)
    caption(
        fig,
        "The one-shell core shrinks from 3.125 × 10¹² cm to 7.8125 × 10¹¹ cm. The fixed core covers one, two and four shells at the same resolutions.",
        "Cooling turns the source off at t = 0, but the core still enters the initial radiation, gas and flux profiles. Heating keeps a total luminosity of 10³⁸ erg/s.",
    )
    return fig


def table_page(k, rows, controls):
    fig, axs = header(
        k,
        "What changes when the numerics change?",
        "Each number is a shell-volume weighted RMS difference. Compare values within the same column and physical quantity.",
        tag="CONTROLS",
    )
    for ax in axs.flat:
        ax.remove()
    left = 0.057
    cellx = [0.553, 0.675, 0.805, 0.938]
    for field, region, descrip, top in [
        ("Trad", "surface", "Radiation temperature near the surface  ·  K", 0.77),
        ("f", "outside", "Exterior reduced flux  ·  F / (cE)", 0.408),
    ]:
        fig.text(left, top, descrip, size=14.3, weight="bold", color=TEAL)
        for i, case in enumerate(CASES):
            fig.text(
                (cellx[2 * i] + cellx[2 * i + 1]) * 0.5 - 0.017,
                top + 0.01,
                case.title(),
                size=12.3,
                ha="center",
                weight="bold",
            )
        for i, x in enumerate(cellx):
            fig.text(
                x,
                top - 0.027,
                "160 shells" if i % 2 == 0 else f"{FINE} shells",
                ha="right",
                size=10.6,
                color=MUTED,
            )
        labels = [
            "M1 versus M2, matched flux",
            "M1 versus M3, matched flux",
            "M2 versus M3, matched flux",
            "M1 with HLL versus Lax–Friedrichs",
            "Half time step, maximum over three models",
            "One-shell versus fixed source, maximum",
        ]
        for j, txt in enumerate(labels):
            y = top - 0.068 - 0.042 * j
            if j in (0, 3):
                fig.add_artist(
                    Line2D(
                        [left, 0.945],
                        [y + 0.025, y + 0.025],
                        color="#ccdbe2",
                        lw=0.8,
                        transform=fig.transFigure,
                    )
                )
            fig.text(left, y, txt, fontsize=11.3, weight="bold" if j < 3 else "normal")
            for i, x in enumerate(cellx):
                case = CASES[i // 2]
                n = 160 if i % 2 == 0 else FINE
                if j < 3:
                    val = [
                        r["gap"] for r in pairdata(rows, case, region, field, j) if r["shells"] == n
                    ]
                else:
                    val = [
                        r["rms"]
                        for r in controls
                        if r["case"] == case
                        and r["region"] == region
                        and r["field"] == field
                        and r["change"] == ["flux", "timestep", "emitter"][j - 3]
                        and r["shells"] == n
                    ]
                fig.text(x, y, number(max(val)) if val else "—", ha="right", fontsize=11.3)
    caption(
        fig,
        "Time-step controls halve the Courant number from 0.25 to 0.125. Source comparisons hold each model’s default numerical flux fixed.",
        "A dash marks a control not run at that resolution. All values use 80 common shells. See controls.csv for individual models and additional grids.",
    )
    return fig


def flux_page(k, raw):
    fig, axs = header(
        k,
        "How much of the gap survives matching the flux?",
        "M2 and M3 keep their unit-speed Lax–Friedrichs flux. Only M1 changes from HLL to the same nominal flux. The physical source remains fixed.",
        tag="NUMERICAL FLUX CONTROL",
    )
    levels = LEVELS["fixed"]
    key(fig, ["HLL", "Matched"], [INK, TEAL], ["--", "-"], ["s", "o"])
    result = []
    for row, (region, field, name, units) in enumerate(
        [
            ("outside", "f", "Exterior reduced flux", "dimensionless"),
            ("surface", "Trad", "Surface radiation", "K"),
        ]
    ):
        for col, case in enumerate(CASES):
            ax = axs[row, col]
            label(ax, case.title() + "   /   " + name)
            un, match = [], []
            for n in levels:
                hll = restrict(raw[case, "hll", 1, n], 80)
                llf = restrict(raw[case, "fixed", 1, n], 80)
                for m in [2, 3]:
                    v = restrict(raw[case, "fixed", m, n], 80)
                    a, b = dif(hll, v, field, region), dif(llf, v, field, region)
                    result.append(
                        dict(
                            case=case,
                            field=field,
                            region=region,
                            shells=n,
                            pair=f"M1-M{m}",
                            hll_rms=a,
                            matched_rms=b,
                            ratio=b / a,
                        )
                    )
                    if m == 3:
                        un.append(a)
                        match.append(b)
            ax.plot(levels, un, "s--", color=INK, lw=2, mfc="white", ms=6, mew=1.6)
            ax.plot(levels, match, "o-", color=TEAL, lw=2.25, ms=6)
            mesh(ax, levels, False)
            ax.set_ylim(bottom=0)
            ax.set_ylabel("M1–M3 RMS  ·  " + units)
            ax.text(
                0.98,
                1.07,
                f"{100 * match[-1] / un[-1]:.1f}% retained",
                transform=ax.transAxes,
                ha="right",
                color=TEAL,
                weight="bold",
                size=12,
            )
    save("flux.csv", result)
    caption(
        fig,
        "Percent retained is the matched M1–M3 RMS gap divided by the HLL M1–M3 gap at the finest resolution. Values can exceed 100%.",
        "This is a sensitivity test. The two solutions can still differ in their surface errors and when their realizability safeguards engage.",
    )
    return fig


def edge_page(k, surface, field):
    radiation = field == "Trad"
    kind = "Radiation" if radiation else "Gas"
    fig, axs = header(
        k,
        f"{kind} temperatures beside the surface",
        "The top row follows the last dense shell as it shrinks. The bottom row holds the physical thickness fixed on the three finest meshes.",
        tag="SURFACE TEMPERATURE",
    )
    key(fig, LABELS, COLORS, DASH, SYMBOLS)
    for col, case in enumerate(CASES):
        for row, partition in enumerate(["native", 1280]):
            ax = axs[row, col]
            label(
                ax,
                case.title()
                + ("   /   Last dense shell" if row == 0 else "   /   Fixed inner layer"),
            )
            for i, m in enumerate(MODELS):
                series = [
                    r
                    for r in surface
                    if r["case"] == case
                    and r["model"] == m
                    and r["partition"] == partition
                    and r["field"] == field
                ]
                levels = [r["shells"] for r in series]
                lines(ax, levels, [r["inner_K"] for r in series], i, COLORS)
            mesh(ax, levels, False)
            ax.ticklabel_format(useOffset=False, style="plain", axis="y")
            ax.axvline(2975, color=MUTED, ls=(0, (3, 3)), lw=1.1, zorder=0)
            ax.set_ylabel(f"{kind} temperature  ·  K")
    caption(
        fig,
        "The fixed layer extends 1.953125 × 10¹¹ cm inward from the density jump. Each point uses one, two or four shells, weighted by volume before conversion to K.",
        "The vertical line marks unit optical depth per dense shell. Only the 5,120-shell grid falls below it. These averages do not give the exact face temperature.",
    )
    return fig


def convergence_page(k, changes):
    fig, axs = header(
        k,
        "Do the surface temperatures converge?",
        "Each point compares a grid with its predecessor. Fine-grid energy is averaged onto the coarser shells before computing temperature.",
        tag="RESOLUTION TEST",
    )
    key(fig, LABELS, COLORS, DASH, SYMBOLS)
    for col, case in enumerate(CASES):
        for row, measure in enumerate(["rms_K", "peak_K"]):
            ax = axs[row, col]
            label(
                ax,
                case.title() + ("   /   RMS change" if row == 0 else "   /   Largest local change"),
            )
            for i, m in enumerate(MODELS):
                z = [
                    r
                    for r in changes
                    if r["case"] == case and r["model"] == m and r["field"] == "Trad"
                ]
                levels = [r["shells"] for r in z]
                lines(ax, levels, [r[measure] for r in z], i, COLORS)
            mesh(ax, levels)
            ax.axvline(2975, color=MUTED, ls=(0, (3, 3)), lw=1.1, zorder=0)
            ax.set_ylabel("Radiation temperature change  ·  K")
    caption(
        fig,
        "The window spans radii 1.875–2.125 × 10¹⁴ cm. RMS weights shells by volume. The largest local change can reveal a thin layer that a regional average misses.",
        "The vertical line marks unit cell optical depth in dense gas. The 5,120-shell calculation is the first with no thick-cell flux correction.",
    )
    return fig


def layer_page(k, raw):
    fig, axs = header(
        k,
        "Zooming in on the density jump",
        "Native radiation temperatures at shell centers. Distance from the surface is scaled by the mean free path in dense material.",
        cols=3,
        tag="SURFACE PROFILE",
    )
    ns = LEVELS["fixed"][-3:]
    key(fig, [f"{n:,}" for n in ns], PALETTE, DASH, SYMBOLS)
    for row, case in enumerate(CASES):
        for col, m in enumerate(MODELS):
            ax = axs[row, col]
            label(ax, case.title() + f"   /   M{m}")
            ax.axvspan(-12, 0, color="#e9f4f4", lw=0)
            ax.axvline(0, color=MUTED, ls="--", lw=1)
            for i, n in enumerate(ns):
                v = raw[case, "fixed", m, n]
                x = (v["r"] - 2e14) * 1.19e-11
                for side in [x < 0, x > 0]:
                    mask = side & (x >= -13.5) & (x < 7.5)
                    lines(ax, x[mask], v["Trad"][mask], i)
            ax.set_xlim(-12, 6)
            ax.set_xticks([-12, -9, -6, -3, 0, 3, 6])
            ax.set_xlabel("Distance in mean free paths")
            if col == 0:
                ax.set_ylabel("Radiation temperature  ·  K")
        lo = min(a.get_ylim()[0] for a in axs[row])
        hi = max(a.get_ylim()[1] for a in axs[row])
        for ax in axs[row]:
            ax.set_ylim(lo, hi)
    caption(
        fig,
        "Shading marks dense material. Each colored line stops at the nearest shell center on its side. No interpolation crosses the surface.",
        "The last three cell widths are 2.324, 1.162 and 0.581 dense mean free paths. The horizontal scale outside the material uses the same length unit.",
    )
    return fig


def render():
    raw = dataset()
    rows, controls = metrics(raw)
    closure = constitutive(raw)
    surface, changes = surface_metrics(raw)
    print(f"Validated {len(raw)} profiles, {len(rows)} comparisons and {len(controls)} controls")
    OUT.mkdir(exist_ok=True)

    def pages():
        yield (
            "exterior",
            profile_page(
                1,
                raw,
                rows,
                "f",
                "outside",
                "Directionality in the transparent exterior",
                "F / (cE) measures the net direction of radiation. All models use a fixed emitter and the same nominal Lax–Friedrichs speed.",
                "Reduced flux  ·  F / (cE)",
                "",
            ),
        )
        yield (
            "surface",
            profile_page(
                2,
                raw,
                rows,
                "Trad",
                "surface",
                "Radiation temperature across the surface",
                "The window spans the sharp change in opacity. Changes of the numerical flux and the central source are tested separately.",
                "Radiation temperature  ·  K",
                "  ·  K",
            ),
        )
        yield (
            "exterior_checks",
            compare_page(3, rows, "f", "outside", "Exterior flux factor versus mesh sensitivity"),
        )
        yield (
            "surface_checks",
            compare_page(4, rows, "Trad", "surface", "Surface temperature versus mesh sensitivity"),
        )
        yield "refinement", mesh_page(5, rows, "fixed")
        yield "closure", local_page(6, closure)
        yield "flux", flux_page(7, raw)
        yield "controls", table_page(8, rows, controls)
        yield "source", source_page(9, raw)
        yield "standard_refinement", mesh_page(10, rows, "standard")
        yield (
            "standard_exterior",
            profile_page(
                11,
                raw,
                rows,
                "f",
                "outside",
                "Exterior flux in the standard driver",
                "Default one-shell source. M1 uses HLL, and M2 and M3 use Lax–Friedrichs. These comparisons include both choices.",
                "Reduced flux  ·  F / (cE)",
                "",
                "standard",
            ),
        )
        yield (
            "standard_surface",
            profile_page(
                12,
                raw,
                rows,
                "Trad",
                "surface",
                "Surface temperatures in the standard driver",
                "Default one-shell source. M1 uses HLL, and M2 and M3 use Lax–Friedrichs. These comparisons include both choices.",
                "Radiation temperature  ·  K",
                "  ·  K",
                "standard",
            ),
        )

        yield "surface_temperature", edge_page(13, surface, "Trad")
        yield "surface_refinement", convergence_page(14, changes)
        yield "surface_profiles", layer_page(15, raw)
        yield "surface_gas", edge_page(16, surface, "Tgas")

    with PdfPages(
        ROOT / "ensman_convergence.pdf",
        metadata={"Title": "Ensman thermal spheres • Grid refinement and closure comparisons"},
    ) as pdf:
        for i, (name, fig) in enumerate(pages(), 1):
            pdf.savefig(fig)
            fig.savefig(OUT / f"{i:02d}_{name}.png", dpi=155)
            plt.close(fig)


if __name__ == "__main__":
    render()
