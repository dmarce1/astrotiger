#!/usr/bin/env python3
"""Compare matched FV and P2 DG radiation snapshots without time interpolation.

python3 benchmark/volume_dg_movies.py fv dg crossing_beams_3d beams.mp4 --width 64
python3 benchmark/volume_dg_movies.py fv dg emitting_sphere_3d sphere.mp4 --poster sphere.png

Use ROOT/CASE_mR/CASE_mR.STEP.slices.csv for each method and moment rank.
With --width N, ROOT/CASE_mR/N/ is also recognized. Step counts may differ.
All six series must cover the same simulation times and grid.
"""
import argparse
from pathlib import Path
import tempfile

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import PowerNorm
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle
import numpy as np

from volume_movies import ACCENT, CASES, INK, MUTED, read_frame, writer


def series(root, name, width, end):
    folder = root / name
    if width and (folder / str(width)).is_dir():
        folder /= str(width)
    steps = {}
    for path in folder.glob(f"{name}.*.slices.csv"):
        step = path.name[len(name)+1:-len(".slices.csv")]
        if step.isdecimal():
            if int(step) in steps:
                raise ValueError(f"{path}: duplicate step")
            steps[int(step)] = path
    # A packed series contains only the actual plotted planes. Endpoints
    # have already been checked against the full volume on the source host.
    archive = folder / (name + ".npz")
    if not steps and archive.is_file():
        with np.load(archive, allow_pickle=False) as data:
            return [(archive, i) for i in range(len(data["times"]))], None
    if 0 not in steps or len(steps) < 2:
        raise ValueError(f"{folder}: expected initial and final slices")
    paths = [steps[i] for i in sorted(steps)]
    # A floating-point remainder can produce one extra, extremely short
    # final step. Keep the true endpoint rather than showing it twice.
    if len(paths) > 2:
        with paths[-2].open() as stream:
            tcol = stream.readline().strip().split(",").index("time")
            penultimate = float(stream.readline().split(",")[tcol])
        if 0 <= end - penultimate < 1.e-11 * end:
            paths.pop(-2)
    return paths, folder / f"{name}.csv"


def check_endpoint(volume, grid, image):
    if volume.is_file():
        nx, ny, nz = grid
        with volume.open() as stream:
            col = stream.readline().strip().split(",").index("E")
            # x is the fastest varying index. Only load the plotted plane.
            plane = np.loadtxt(stream, delimiter=",", usecols=(col,),
                               skiprows=(nz//2)*nx*ny, max_rows=nx*ny)
        if not np.allclose(plane.reshape(ny, nx), image, rtol=1.e-9, atol=1.e-13):
            raise ValueError(f"{volume}: last slice differs from the final volume")


def pack(root, out, case, width):
    """Keep exact float64 planes while avoiding transfers of full moment data."""
    for rank in (1, 2, 3):
        name = f"{case}_m{rank}"
        paths, volume = series(root, name, width, CASES[case][2])
        if volume is None or not volume.is_file():
            raise ValueError(f"Missing source volume for {name}")
        payload = {}
        times = []
        for i, path in enumerate(paths):
            t, grid, image = read_frame(path, case)
            if grid[0] != width or (i and grid != payload["grid"]):
                raise ValueError(f"Grid mismatch in {path}")
            payload["grid"] = grid
            payload[str(i)] = image
            times.append(t)
        check_endpoint(volume, grid, image)
        target = out / name / str(width)
        target.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(target / (name + ".npz"), times=times, **payload)


def collect(args, end, cache):
    runs = [series(root, f"{args.case}_m{rank}", args.width, end)
            for root in (args.fv, args.dg) for rank in (1, 2, 3)]
    count = len(runs[0][0])
    if any(len(files) != count for files, _ in runs):
        raise ValueError(f"Unequal snapshot counts {[len(files) for files, _ in runs]}")
    for fv, dg in zip(runs[:3], runs[3:]):
        def source(run):
            item = run[0][-1]
            return item if run[1] is not None else item[0]
        if source(fv).samefile(source(dg)):
            raise ValueError("FV and DG inputs refer to the same snapshot")
    times = []
    shape = None
    hi = 0.
    # As in volume_movies, spool only the plotted planes to select a
    # single scale for the entire movie without retaining all frames in RAM.
    for i in range(count):
        for j, (paths, volume) in enumerate(runs):
            path = paths[i]
            if volume is None:
                with np.load(path[0], allow_pickle=False) as data:
                    t, grid, image = data["times"][i], tuple(data["grid"]), data[str(i)]
                if (image.shape != (grid[1], grid[0]) or not np.isfinite(image).all()
                        or image.min() < 0):
                    raise ValueError(f"Invalid packed plane {path}")
            else:
                t, grid, image = read_frame(path, args.case)
            if shape is None:
                shape = grid
                if args.width and shape[0] != args.width:
                    raise ValueError(f"{path}: expected width {args.width}, got {grid}")
            if grid != shape:
                raise ValueError(f"{path}: expected grid {shape}, got {grid}")
            if j == 0:
                if times and t <= times[-1]:
                    raise ValueError(f"{path}: times must increase")
                times.append(t)
            elif not np.isclose(t, times[-1], rtol=1.e-11, atol=1.e-13):
                raise ValueError(f"{path}: time {t} differs from FV M1 time {times[-1]}")
            if i == count-1 and volume is not None:
                check_endpoint(volume, grid, image)
            hi = max(hi, image.max())
            np.save(cache, image, allow_pickle=False)
    if times[0] != 0 or not np.isclose(times[-1], end, rtol=1.e-11, atol=1.e-13):
        raise ValueError(f"Expected times 0 to {end}, got {times[0]} to {times[-1]}")
    if hi <= 0:
        raise ValueError("No radiation energy in any frame")
    cache.seek(0)
    return times, shape, hi


def layout(case, shape, hi):
    beams = case == "crossing_beams_3d"
    height = 7 if beams else 8
    fig = Figure(figsize=(12, height), dpi=150, facecolor="#0b1523")
    canvas = FigureCanvasAgg(fig)
    norm = PowerNorm(.5, vmin=0., vmax=hi)
    extent = (0, 4, 0, 1) if beams else (-2, 2, -2, 2)

    def label(x, y, text, size, color=INK, **style):
        return fig.text(x, y, text, fontsize=size, color=color, va="center", **style)

    label(.04, .95, "ASTROTIGER    /    3D RADIATION TRANSPORT", 9, ACCENT, weight="bold")
    label(.039, .895, CASES[case][0], 21, weight="bold")
    z = (shape[2]//2+.5) / shape[2]
    grid = " × ".join(map(str, shape))
    label(.56, .904, f"{grid}     /     z = {z if beams else 4*z-2:.4g}", 11, MUTED, ha="center")
    clock = label(.96, .903, "", 16, ha="right", family="monospace")
    for color in ("#253b50", ACCENT):
        progress = Rectangle((.04, .849), .92, .004, color=color, linewidth=0,
                             transform=fig.transFigure)
        fig.add_artist(progress)

    artists = []
    fv_step = "Forward Euler" if beams else "Explicit transport"
    for method, (scheme, stepper, color) in enumerate((
            ("First-order FV", fv_step, INK), ("P2 DG", "SSPRK3", ACCENT))):
        if beams:
            left = .117 + .451*method
            label(left+.196, .801, f"{scheme}   ·   {stepper}", 12, color,
                  ha="center", weight="bold")
        else:
            bottom = .488 - .326*method
            label(.04, bottom+.16, scheme, 13, color, weight="bold")
            label(.04, bottom+.118, stepper, 10, MUTED)
            label(.04, bottom+.087, "Explicit source" if method else "Implicit source", 10, MUTED)

        for rank in range(3):
            if beams:
                bottom = .591 - .202*rank
                width = .392
                if not method:
                    label(.04, bottom+.084, f"M{rank+1}", 13, weight="bold")
            else:
                left = .22 + .269*rank
                width = .195
                if not method:
                    label(left+width/2, .813, f"M{rank+1}", 12, weight="bold", ha="center")
            h = width * 12 / height / (4 if beams else 1)
            ax = fig.add_axes([left, bottom, width, h])
            ax.tick_params(colors=MUTED, labelsize=8, length=2, pad=3)
            for spine in ax.spines.values():
                spine.set_color("#50667d")
            if beams:
                ax.set_xticks(range(5))
                ax.set_yticks([0., .5, 1.])
            else:
                ax.set_xticks(range(-2, 3))
                ax.set_yticks(range(-2, 3))
            ax.set_ylabel("x" if beams else "y", rotation=0, labelpad=3, color=MUTED, fontsize=10)
            if (beams and rank == 2) or (not beams and method == 1):
                ax.set_xlabel("y" if beams else "x", labelpad=0, color=MUTED, fontsize=10)
            else:
                ax.tick_params(labelbottom=False)
            artists.append(ax.imshow(np.zeros((2, 2)), extent=extent, origin="lower",
                                     interpolation="nearest", cmap="inferno", norm=norm))

    label(.04, .066, "Radiation energy density  E", 11, weight="bold")
    label(.04, .032, "Cell means   ·   code units   ·   square-root scale", 9, MUTED)
    cax = fig.add_axes([.39, .057, .56, .017])
    bar = fig.colorbar(artists[0], cax=cax, orientation="horizontal")
    ticks = norm.inverse(np.linspace(0, 1, 6))
    bar.set_ticks(ticks)
    bar.set_ticklabels([f"{tick:.3g}" for tick in ticks])
    bar.minorticks_off()
    bar.ax.tick_params(colors=MUTED, labelsize=9, length=2)
    bar.outline.set_visible(False)

    def update(t, end, cache):
        clock.set_text(f"t = {t:.5f}")
        progress.set_width(.92*t/end)
        for artist in artists:
            plane = np.load(cache, allow_pickle=False)
            artist.set_data(plane.T if beams else plane)

    return canvas, update


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("fv", type=Path)
    parser.add_argument("dg", type=Path)
    parser.add_argument("case", choices=("crossing_beams_3d", "emitting_sphere_3d"))
    parser.add_argument("output", type=Path)
    parser.add_argument("--width", type=int)
    parser.add_argument("--fps", type=float, default=9.)
    parser.add_argument("--end-time", type=float)
    parser.add_argument("--frames-only", action="store_true")
    parser.add_argument("--poster", type=Path, help="Also save the final frame as a PNG")
    args = parser.parse_args()
    if not np.isfinite(args.fps) or args.fps <= 0:
        parser.error("--fps must be positive")
    if args.width is not None and args.width <= 0:
        parser.error("--width must be positive")
    end = args.end_time if args.end_time is not None else CASES[args.case][2]
    if not np.isfinite(end) or end <= 0:
        parser.error("--end-time must be positive")
    if args.poster and args.output.resolve() == args.poster.resolve():
        parser.error("--poster must differ from the movie path")
    with tempfile.TemporaryFile() as cache:
        times, shape, hi = collect(args, end, cache)
        canvas, update = layout(args.case, shape, hi)
        with writer(args, canvas) as write:
            for i, t in enumerate(times):
                update(t, times[-1], cache)
                write(i)
        if args.poster:
            args.poster.parent.mkdir(parents=True, exist_ok=True)
            canvas.print_png(str(args.poster))
        print(f"{args.case}: {len(times)} frames, grid {shape}, t = 0 to {times[-1]:g}, "
              f"shared energy scale [0, {hi:g}]")


if __name__ == "__main__":
    main()
