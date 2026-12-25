"""Create the comparison atlas and individual figures from the run folders."""

import os

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, FuncFormatter, LogLocator, LogFormatterMathtext
from profiles import CASES, LABELS, ROOT, setup, stats

mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Lato", "DejaVu Sans"],
        "font.size": 11,
        "axes.labelsize": 11,
        "axes.linewidth": 0.7,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "xtick.major.size": 3,
        "ytick.major.size": 0,
        "xtick.minor.size": 0,
        "ytick.minor.size": 0,
        "axes.unicode_minus": True,
        "axes.axisbelow": True,
        "axes.edgecolor": "#A4B1BE",
        "xtick.color": "#455C70",
        "ytick.color": "#455C70",
        "axes.labelcolor": "#344C60",
        "text.color": "#142D40",
        "grid.color": "#DCE4EB",
        "grid.linewidth": 0.75,
        "savefig.facecolor": "white",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "path.simplify": False,
        "lines.solid_capstyle": "round",
    }
)
REVISION = os.environ.get("ASTROTIGER_REVISION", "")
INK = "#142D40"
MUTED = "#4C6579"
TEAL = "#006C76"
GRID = "#DCE4EB"
COLORS = ["#0068A2", "#C6500B", "#6A35A3", "#647481"]
STYLES = [
    dict(color=COLORS[0], lw=2.8),
    dict(color=COLORS[1], lw=2.2, ls=(0, (5, 2.35))),
    dict(
        color=COLORS[2],
        lw=1.25,
        marker="o",
        markersize=4.4,
        markerfacecolor="white",
        markeredgewidth=1.4,
        ls=(0, (1.15, 2.6)),
    ),
    dict(color=COLORS[3], lw=1.5, ls=(0, (2.5, 2.5))),
]


def val(v):
    return "0" if v == 0 else (f"{v:.3g}" if abs(v) >= 0.0001 else f"{v:.2e}").replace("-", "−")


def ticks(x, _):
    return ("0" if abs(x) < 1e-14 else f"{x:.4g}").replace("-", "−")


def title(fig, x, y, s, size, weight="normal", c=INK, align="left"):
    return fig.text(x, y, s, ha=align, va="center", color=c, fontsize=size, fontweight=weight)


def rule(fig, y, start=0.055, end=0.955):
    fig.add_artist(Line2D([start, end], [y, y], transform=fig.transFigure, color=GRID, lw=1))


def legend(fig, y, reference=None):
    handles = [Line2D([], [], **s) for s in STYLES[:3]]
    labels = list(LABELS)
    if reference:
        handles.append(Line2D([], [], **STYLES[3]))
        labels.append(reference)
    fig.legend(
        handles,
        labels,
        loc="center right",
        bbox_to_anchor=(0.958, y),
        ncol=len(labels),
        handlelength=2.7,
        handletextpad=0.55,
        columnspacing=1.5,
        frameon=False,
        prop={"size": 11, "weight": "bold"},
        borderaxespad=0,
    )


def draw(ax, x, ys, series, small=False):
    for k, y in zip(series, ys):
        style = STYLES[k].copy()
        if k == 2:
            style["markevery"] = (0, max(1, len(x) // (10 if small else 16)))
        if small:
            style["lw"] *= 0.75
            if k == 2:
                style.update(markersize=3.0, markeredgewidth=0.95)
        ax.plot(x, y, **style)


def limits(ax, c, p=None):
    if p and "xlim" in p:
        return p["xlim"]
    x = c["x"]
    dx = x[1] - x[0]
    if c["name"] == "streaming_wave":
        return (0, 1)
    return (round(float(x[0] - dx / 2), 12), round(float(x[-1] + dx / 2), 12))


def base(ax, c, p, small=False, delta=False):
    if "edge" in p:
        ax.axvspan(p["edge"], 2.5, facecolor="#ECF2F6", zorder=-2)
    ax.grid(axis="y")
    ax.margins(y=0.10)
    ax.set_xlim(*limits(ax, c, p))
    ax.tick_params(labelsize=9 if small else 10, pad=5)
    ax.xaxis.set_major_locator(
        MaxNLocator(nbins=4 if small or len(c["plots"]) >= 3 else 6, steps=[1, 2, 2.5, 5, 10])
    )
    ax.xaxis.set_major_formatter(FuncFormatter(ticks))
    if p.get("log") and not delta:
        ax.set_yscale("log")
        ax.yaxis.set_major_locator(LogLocator(numticks=6))
        ax.yaxis.set_major_formatter(LogFormatterMathtext())
    else:
        ax.yaxis.set_major_locator(
            MaxNLocator(nbins=4 if small or delta else 5, steps=[1, 2, 2.5, 5, 10])
        )
        ax.yaxis.set_major_formatter(FuncFormatter(ticks))
    if delta:
        ax.axhline(0, color="#879BAA", lw=1.0, zorder=1.4)


def mainplot(ax, c, p, small=False):
    x = c["x"]
    if p["reference"] is not None:
        draw(ax, x, [p["reference"]], [3], small)
    draw(ax, x, p["y"], [0, 1, 2], small)
    base(ax, c, p, small)
    if "xlim" in p:
        lower, upper = p["xlim"]
        v = p["y"][:, (x >= lower) & (x <= upper)]
        if np.ptp(v):
            pad = 0.1 * np.ptp(v)
            ax.set_ylim(v.min() - pad, v.max() + pad)
    if c["name"] == "streaming_wave":
        ax.set_xticks([0, 0.25, 0.5, 0.75, 1])


def delta(ax, c, p):
    x = c["x"]
    if p.get("exact"):
        diff = p["y"] - p["reference"]
        idx = [0, 1, 2]
    else:
        diff = p["y"][1:] - p["y"][0]
        idx = [1, 2]
    lower, upper = limits(ax, c, p)
    mask = (x >= lower) & (x <= upper)
    m = np.abs(diff[:, mask]).max()
    scale = 1.0
    if 0 < m < 0.01 or m >= 10000:
        scale = 10.0 ** np.floor(np.log10(m))
    draw(ax, x, diff / scale, idx)
    base(ax, c, p, delta=True)
    if c["name"] == "streaming_wave":
        ax.set_xticks([0, 0.25, 0.5, 0.75, 1])
    ax.set_xlabel(c["xlabel"], labelpad=6)
    if scale != 1:
        ax.text(
            0.0,
            1.04,
            "× 10"
            + str(int(np.log10(scale))).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")),
            ha="left",
            va="bottom",
            transform=ax.transAxes,
            color=MUTED,
            fontsize=9,
        )
    pair = np.abs(p["y"][2, mask] - p["y"][1, mask]).max()
    return pair


def details(c, i):
    fig = plt.figure(figsize=(15, 8.8))
    title(
        fig,
        0.055,
        0.947,
        "ASTROTIGER    /    RADIATION TRANSPORT                                       "
        + (f"{i:02d}   /   12" if i <= 12 else "SUPPLEMENT"),
        11,
        "bold",
        TEAL,
    )
    title(fig, 0.055, 0.876, c["title"], 26, "heavy")
    title(
        fig,
        0.955,
        0.947,
        f"{c['dims']}     •     Order {c['order']}     •     {c['time']}",
        12,
        "bold",
        MUTED,
        "right",
    )
    ref = next((p["ref_title"] for p in c["plots"] if p["ref_title"]), None)
    legend(fig, 0.874, ref)
    rule(fig, 0.816)
    exact = c["name"].startswith("streaming")
    subtitle = (
        "Signed error from exact translated cell averages"
        if exact
        else "Signed difference from M1      /      M2 − M1  and  M3 − M1"
    )
    title(fig, 0.055, 0.431, subtitle, 12, "bold", TEAL)
    title(fig, 0.955, 0.431, "Values below use the units shown above", 10, "normal", MUTED, "right")
    count = len(c["plots"])
    gap = 0.065 if count > 2 else 0.074
    left = 0.074 if count > 1 else 0.095
    right = 0.955 if count > 1 else 0.92
    w = (right - left - gap * (count - 1)) / count
    for j, p in enumerate(c["plots"]):
        x0 = left + (gap + w) * j
        ax = fig.add_axes([x0, 0.506, w, 0.236])
        ax.set_title(
            p["label"],
            loc="left",
            pad=13,
            fontsize=12.2 if count == 4 else 13,
            color=INK,
            weight="bold",
        )
        mainplot(ax, c, p)
        lower = fig.add_axes([x0, 0.217, w, 0.157])
        pair = delta(lower, c, p)
        title(
            fig, x0 + w / 2, 0.127, "Max |M3 − M2|    " + val(pair), 10.4, "bold", MUTED, "center"
        )
    rule(fig, 0.096)
    title(fig, 0.055, 0.064, c["note"], 11, "normal", INK)
    title(
        fig,
        0.055,
        0.028,
        "Physical light speed    /    Cell averages joined in grid order    /    Unmarked units are code units",
        9.8,
        "normal",
        MUTED,
    )
    title(fig, 0.955, 0.028, "AstroTiger   " + REVISION, 9.8, "bold", MUTED, "right")
    return fig


def overview(cases):
    fig = plt.figure(figsize=(14.8, 16.4))
    title(
        fig,
        0.055,
        0.969,
        "ASTROTIGER     /     COMPARATIVE RUNS                                       " + REVISION,
        11,
        "bold",
        TEAL,
    )
    title(fig, 0.055, 0.933, "Radiation transport across 12 problems", 26, "heavy")
    title(
        fig,
        0.055,
        0.903,
        "Matched grids and end times at physical light speed. The detailed pages show signed differences.",
        12,
        "normal",
        MUTED,
    )
    legend(fig, 0.967, "Reference")
    rule(fig, 0.883)
    for i, c in enumerate(cases):
        j = i % 3
        k = i // 3
        # Use a surface-sensitive radiation observable in the cooling comparison.
        which = {"ensman_cooling": 2, "radiating_blast": 1}.get(c["name"], 0)
        p = c["plots"][which]
        x = 0.076 + 0.317 * j
        y = 0.733 - 0.205 * k
        title(fig, x - 0.015, y + 0.122, f"{i + 1:02d}   {c['title']}", 14, "heavy")
        title(
            fig, x - 0.015, y + 0.100, p["label"] + "     /     " + c["time"], 10.4, "normal", MUTED
        )
        ax = fig.add_axes([x, y - 0.004, 0.246, 0.083])
        mainplot(ax, c, p, True)
        ax.set_xlabel(c["xlabel"], fontsize=9.8, labelpad=3)
    rule(fig, 0.06)
    title(
        fig,
        0.055,
        0.039,
        "Gray curves show exact translation, a telegraph comparison or an initial profile where available. Shading marks the exterior of the Ensman spheres.",
        10.5,
        "normal",
        MUTED,
    )
    title(
        fig,
        0.055,
        0.019,
        "M1 uses HLL and M2 and M3 use Lax–Friedrichs in the transport comparisons. Differences include numerical diffusion as well as the moment closure.",
        10.5,
        "normal",
        MUTED,
    )
    return fig


def render():
    cases = [setup(spec) for spec in CASES]
    supplement = setup(CASES[-1], defaults=True)
    stats([*cases, supplement])
    print("Validated", len(cases), "three-model comparisons and the default-order supplement")
    dest = ROOT / "figures"
    dest.mkdir(exist_ok=True)
    with PdfPages(
        ROOT / "radiation_comparison.pdf",
        metadata={
            "Title": "AstroTiger radiation transport • M1, M2 and M3",
            "Author": "AstroTiger",
        },
    ) as doc:
        fig = overview(cases)
        doc.savefig(fig)
        fig.savefig(ROOT / "overview.png", dpi=165)
        plt.close(fig)
        for i, c in enumerate([*cases, supplement], 1):
            fig = details(c, i)
            doc.savefig(fig)
            fig.savefig(dest / f"{i:02}_{c['name']}.png", dpi=160)
            plt.close(fig)


if __name__ == "__main__":
    render()
