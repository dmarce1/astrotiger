#!/usr/bin/env python3
"""Render synchronized P2 DG emitting-sphere planes from volume_dg_movies.pack.

python3 benchmark/volume_dg_sphere_movies.py packed sphere.mp4 --poster sphere.png
python3 benchmark/volume_dg_sphere_movies.py packed gaps.mp4 --gaps --widths 32 48 64

Each packed/emitting_sphere_3d_mR/N/emitting_sphere_3d_mR.npz contains the
actual cell means in the plane k = N/2. Its center is at z = 2/N. No temporal
interpolation or spatial resampling is used to compare moment closures.
"""
import argparse
from contextlib import ExitStack
from itertools import combinations
from pathlib import Path

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import PowerNorm
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle
import numpy as np

from volume_movies import ACCENT, CASES, INK, MUTED, writer


CASE = "emitting_sphere_3d"
RANKS = ("M1", "M2", "M3")
PAIRS = tuple(combinations(range(3), 2))


def open_series(args, stack):
    """Keep the compressed archives open and compare all saved time arrays."""
    times = None
    rows = {}
    for n in args.widths:
        rows[n] = []
        for rank in RANKS:
            name = f"{CASE}_{rank.lower()}"
            path = args.root / name / str(n) / f"{name}.npz"
            data = stack.enter_context(np.load(path, allow_pickle=False))
            if not np.array_equal(data["grid"], [n, n, n]):
                raise ValueError(f"{path}: expected a {n}³ grid")
            t = data["times"]
            if (t.ndim != 1 or len(t) < 2 or not np.isfinite(t).all() or t[0] != 0
                    or not np.all(t[1:] > t[:-1])
                    or not np.isclose(t[-1], args.end_time, rtol=1.e-11, atol=1.e-13)):
                raise ValueError(f"{path}: expected increasing times from 0 to {args.end_time}")
            if times is None:
                times = t
            elif t.shape != times.shape or not np.allclose(t, times, rtol=1.e-11, atol=1.e-13):
                raise ValueError(f"{path}: snapshot times must agree across grids and closures")
            if set(data.files) != {"times", "grid", *map(str, range(len(t)))}:
                raise ValueError(f"{path}: missing or unexpected frames")
            rows[n].append((path, data))
    return times, rows


def panels(rows, frame, gaps, check=False):
    """Read only one row at a time. The arrays are already ordered [y, x]."""
    for n, runs in rows.items():
        planes = []
        for path, data in runs:
            image = data[str(frame)]
            if check and (image.shape != (n, n) or image.dtype.kind != "f"
                          or not np.isfinite(image).all() or image.min() < 0):
                raise ValueError(f"{path}: invalid energy plane at frame {frame}")
            planes.append(image)
        if gaps:
            for a, b in PAIRS:
                delta = planes[a] - planes[b]
                yield np.abs(delta, out=delta)
        else:
            yield from planes


def layout(widths, hi, gaps):
    # Lay out in inches so a one-row preview keeps the final panel size.
    width, height = 12, 2.75 + 3*len(widths)
    fig = Figure(figsize=(width, height), dpi=144, facecolor="#0b1523")
    canvas = FigureCanvasAgg(fig)

    def label(x, y, text, size, color=INK, **style):
        return fig.text(x/width, y/height, text, va="center", size=size, color=color, **style)

    label(.45, height-.34, "ASTROTIGER    /    3D RADIATION TRANSPORT", 9, ACCENT, weight="bold")
    title = "Emitting sphere   ·   Closure gaps" if gaps else "Emitting sphere   ·   Energy density"
    label(.43, height-.84, title, 19, weight="bold")
    label(7.70, height-.84, "P2 DG   ·   SSPRK3", 12, MUTED, ha="center")
    clock = label(11.55, height-.84, "", 16, ha="right", family="monospace")
    for color in ("#253b50", ACCENT):
        progress = Rectangle((.45/width, 1-1.24/height), 11.1/width, .034/height,
                             transform=fig.transFigure, linewidth=0, color=color)
        fig.add_artist(progress)

    norm = PowerNorm(.5, vmin=0., vmax=hi)
    titles = [f"|{RANKS[a]} − {RANKS[b]}|" for a, b in PAIRS] if gaps else RANKS
    artists = []
    side = 2.66
    for row, n in enumerate(widths):
        bottom = height - 1.80 - side - 3*row
        mid = bottom + side/2
        label(.45, mid+.13, f"{n}³ cells", 13, weight="bold")
        label(.45, mid-.18, f"z = {2/n:.5f}", 10, MUTED)
        for col, caption in enumerate(titles):
            left = 2.12 + 3.38*col
            if row == 0:
                label(left+side/2, height-1.54, caption, 12, ha="center", weight="bold")
            ax = fig.add_axes([left/width, bottom/height, side/width, side/height])
            ax.tick_params(colors=MUTED, length=2, pad=3, labelsize=8)
            ax.set_xticks(range(-2, 3))
            ax.set_yticks(range(-2, 3))
            ax.set_ylabel("y", rotation=0, labelpad=3, color=MUTED, fontsize=10)
            if row == len(widths)-1:
                ax.set_xlabel("x", labelpad=0, color=MUTED, fontsize=10)
            else:
                ax.tick_params(labelbottom=False)
            for spine in ax.spines.values():
                spine.set_color("#50667d")
            artists.append(ax.imshow(np.zeros((2, 2)), extent=(-2, 2, -2, 2), origin="lower",
                                     aspect="equal", interpolation="nearest",
                                     cmap="inferno", norm=norm))

    quantity = "Absolute energy density difference" if gaps else "Radiation energy density  E"
    label(.45, .56, quantity, 11, weight="bold")
    label(.45, .29, "Cell means   ·   code units   ·   square-root scale", 9, MUTED)
    cax = fig.add_axes([4.65/width, .48/height, 6.78/width, .13/height])
    bar = fig.colorbar(artists[0], cax=cax, orientation="horizontal")
    ticks = norm.inverse(np.linspace(0, 1, 6))
    bar.set_ticks(ticks)
    bar.set_ticklabels([f"{tick:.3g}" for tick in ticks])
    bar.minorticks_off()
    bar.ax.tick_params(colors=MUTED, labelsize=9, length=2)
    bar.outline.set_visible(False)

    def update(t, end, planes):
        clock.set_text(f"t = {t:.5f}")
        progress.set_width(11.1/width * t/end)
        for artist, plane in zip(artists, planes, strict=True):
            artist.set_data(plane)

    return canvas, update


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--widths", type=int, nargs="+", default=[32, 48, 64])
    parser.add_argument("--gaps", action="store_true", help="Plot absolute pairwise differences")
    parser.add_argument("--end-time", type=float, default=CASES[CASE][2])
    parser.add_argument("--fps", type=float, default=9.)
    parser.add_argument("--frames-only", action="store_true")
    parser.add_argument("--poster", type=Path, help="Also save the final frame as a PNG")
    args = parser.parse_args()
    if len(set(args.widths)) != len(args.widths) or any(n <= 0 or n % 2 for n in args.widths):
        parser.error("--widths must be distinct positive even cell counts")
    if not np.isfinite(args.fps) or args.fps <= 0:
        parser.error("--fps must be positive")
    if not np.isfinite(args.end_time) or args.end_time <= 0:
        parser.error("--end-time must be positive")
    if args.poster and args.poster.resolve() == args.output.resolve():
        parser.error("--poster must differ from the movie path")
    with ExitStack() as stack:
        times, rows = open_series(args, stack)
        # A second pass over the packed planes keeps the scale fixed without
        # retaining the entire time series or spooling another copy to disk.
        hi = max(image.max() for i in range(len(times))
                 for image in panels(rows, i, args.gaps, check=True))
        if hi <= 0:
            raise ValueError("The requested quantity is zero in all frames")
        canvas, update = layout(args.widths, hi, args.gaps)
        with writer(args, canvas) as write:
            for i, t in enumerate(times):
                update(t, times[-1], panels(rows, i, args.gaps))
                write(i)
        if args.poster:
            args.poster.parent.mkdir(parents=True, exist_ok=True)
            canvas.print_png(str(args.poster))
        field = "absolute closure gaps" if args.gaps else "energy density"
        print(f"{CASE} {field}: {len(times)} frames, widths {args.widths}, "
              f"t = 0 to {times[-1]:g}, shared scale [0, {hi:.8g}]")


if __name__ == "__main__":
    main()
