#!/usr/bin/env python3
"""Render central slices from AstroTiger's 3D CSV snapshots.

python3 benchmark/volume_movies.py RUNROOT noh_3d noh.mp4 --fps 10
python3 benchmark/volume_movies.py RUNROOT crossing_beams_3d beams.mp4 --frames-only

Each run lives in RUNROOT/<problem>/ and includes step zero and the final
snapshot. Radiation comparisons use the three <problem>_m1, _m2, _m3 folders.
Pass --end-time when overriding the problem's default final time. Each output
frame represents one saved snapshot, with the simulation time shown on screen.
"""
import argparse
from contextlib import contextmanager
from pathlib import Path
import shutil
import subprocess
import tempfile

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import LogNorm, Normalize, PowerNorm
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle
import numpy as np


CASES = {
    "rayleigh_taylor_3d": ("Rayleigh–Taylor instability", "rho", 5.0),
    "noh_3d": ("Spherical Noh implosion", "rho", 0.6),
    "mhd_rotor_3d": ("Magnetic rotor", "p", 0.15),
    "mhd_blast_3d": ("Magnetized blast", "p", 0.2),
    "mhd_blast_axis_3d": ("Magnetized blast  ·  axial field", "p", 0.2),
    "crossing_beams_3d": ("Crossing beams", "E", 6.0),
    "double_shadow_3d": ("Double shadow", "E", 1.2),
}
INK, MUTED, ACCENT = "#f4f8ff", "#a8bed2", "#59dfcc"


def snapshots(directory, radiation):
    name = directory.name
    suffix = ".slices.csv" if radiation else ".csv"
    files = {}
    for path in directory.glob(f"{name}.*{suffix}"):
        step = path.name[len(name) + 1:-len(suffix)]
        if step.isdecimal():
            files[int(step)] = path
    if 0 not in files:
        raise ValueError(f"{directory}: missing step zero")
    paths = [files[step] for step in sorted(files)]
    if not radiation:
        paths.append(directory / f"{name}.csv")
    return sorted(files), paths


def read_frame(path, field, beams):
    radiation = field == "E"
    coords = "ijk" if radiation else "xyz"
    with path.open() as stream:
        header = stream.readline().strip().split(",")
        columns = [header.index(c) for c in ("time", *coords, field)]
        data = np.loadtxt(stream, delimiter=",", usecols=columns, unpack=True, ndmin=2)
    t, x, y, z, value = data
    if not t.size or not np.isfinite(data).all() or not np.all(t == t[0]):
        raise ValueError(f"{path}: invalid data or inconsistent time")
    if radiation:
        n = int(x.max()) + 1
        ny, nz = (4*n, n) if beams else ((3*n + 2)//5,)*2
        for a, size in zip((x, y, z), (n, ny, nz)):
            if a.min() < 0 or a.max() != size - 1 or np.any(a != np.floor(a)):
                raise ValueError(f"{path}: invalid slice indices")
        center = z == nz//2
        image = np.full((ny, n), np.nan)
        image[y[center].astype(int), x[center].astype(int)] = value[center]
        if center.sum() != n*ny or not np.isfinite(image).all() or value.min() < 0:
            raise ValueError(f"{path}: invalid radiation slice")
        return t[0], (n, ny, nz), image

    n = round(t.size ** (1/3))
    if n**3 != t.size or value.min() <= 0:
        raise ValueError(f"{path}: incomplete cube or nonpositive {field}")
    # Hydro and MHD writers traverse the cube in different orders.
    indices = []
    for a in (x, y, z):
        idx = np.floor(a*n).astype(int)
        if idx.min() < 0 or idx.max() >= n or not np.allclose(a, (idx + .5)/n):
            raise ValueError(f"{path}: unexpected cell coordinates")
        indices.append(idx)
    cube = np.full((n, n, n), np.nan)
    cube[tuple(reversed(indices))] = value
    if not np.isfinite(cube).all():
        raise ValueError(f"{path}: duplicate or missing cells")
    mid = n//2
    return t[0], (n,)*3, np.stack([cube[mid], cube[:, mid], cube[:, :, mid]])


def check_final(directory, shape, image):
    path = directory / f"{directory.name}.csv"
    if path.is_file():
        nx, ny, nz = shape
        with path.open() as stream:
            col = stream.readline().strip().split(",").index("E")
            plane = np.loadtxt(stream, delimiter=",", usecols=(col,),
                               skiprows=(nz//2)*nx*ny, max_rows=nx*ny)
        if not np.allclose(plane.reshape(ny, nx), image, rtol=1e-9, atol=1e-13):
            raise ValueError(f"{path}: last snapshot differs from final volume")


def collect(args, cache):
    _, field, default_end = CASES[args.case]
    radiation = field == "E"
    folders = [args.runroot / (args.case + suffix)
               for suffix in (("_m1", "_m2", "_m3") if radiation else ("",))]
    series = [snapshots(folder, radiation) for folder in folders]
    steps, paths = series[0]
    if any(other != steps for other, _ in series):
        raise ValueError("M1, M2 and M3 have different snapshot steps")
    times = []
    shape = None
    lo, hi = np.inf, -np.inf
    # Spool only the plotted planes. This keeps RAM bounded and avoids a
    # second pass over the large volume CSVs when choosing fixed limits.
    for idx in range(len(paths)):
        planes = []
        for folder, (_, files) in zip(folders, series):
            path = files[idx]
            t, grid, image = read_frame(path, field, args.case == "crossing_beams_3d")
            if shape is None:
                shape = grid
            if grid != shape:
                raise ValueError(f"{path}: grid changed from {shape} to {grid}")
            if not planes:
                if times and t <= times[-1]:
                    raise ValueError(f"{path}: times must increase")
                times.append(t)
            elif not np.isclose(t, times[-1], rtol=1e-11, atol=1e-13):
                raise ValueError(f"{path}: time {t} differs from M1 time {times[-1]}")
            if radiation and idx == len(paths)-1:
                check_final(folder, grid, image)
            planes.append(image)
            lo, hi = min(lo, image.min()), max(hi, image.max())
        np.save(cache, np.stack(planes) if radiation else planes[0], allow_pickle=False)
    end = args.end_time if args.end_time is not None else default_end
    if len(times) < 2 or times[0] != 0 or not np.isclose(times[-1], end, rtol=1e-10, atol=1e-13):
        raise ValueError(f"expected times 0 to {end}, found {times[0]} to {times[-1]}")
    cache.seek(0)
    return times, shape, lo, hi


def layout(case, shape, lo, hi):
    title, field, _ = CASES[case]
    radiation = field == "E"
    beams = case == "crossing_beams_3d"
    nx, ny, nz = shape
    fig = Figure(figsize=(12, 6), dpi=120, facecolor="#0b1523")
    canvas = FigureCanvasAgg(fig)
    if hi <= lo:
        hi = lo + max(1., lo*.01)
    if radiation:
        norm, cmap = PowerNorm(.5, vmin=0., vmax=hi), "inferno"
        quantity, group = "Radiation energy density  ·  square-root scale", "RADIATION"
    elif field == "p":
        norm, cmap = LogNorm(lo, hi), "magma"
        quantity, group = "Gas pressure  ·  log scale", "IDEAL MHD"
    elif case == "noh_3d":
        norm, cmap = LogNorm(lo, hi), "viridis"
        quantity, group = "Density  ·  log scale", "HYDRODYNAMICS"
    else:
        norm, cmap = Normalize(lo, hi), "viridis"
        quantity, group = "Density", "HYDRODYNAMICS"

    def label(x, y, text, size, color=INK, **style):
        return fig.text(x, y, text, fontsize=size, color=color, va="center", **style)

    label(.043, .946, "ASTROTIGER    /    3D    /    " + group, 9, ACCENT, weight="bold")
    label(.042, .87, title, 21, weight="bold")
    clock = label(.955, .89, "", 16, ha="right", family="monospace")
    grid = " × ".join(map(str, shape))
    idx = (nz//2 + .5)/nz
    cut = idx if beams else .6*idx - .3
    if radiation:
        grid += f"     /     z = {cut:.4g}"
    label(.5, .89, grid, 10, MUTED, ha="center")
    for color in ("#253b50", ACCENT):
        progress = Rectangle((.043, .816), .914, .004, color=color, linewidth=0,
                             transform=fig.transFigure)
        fig.add_artist(progress)
    images = []
    for p in range(3):
        if beams:
            # Long beam domain. Put y horizontally and stack the three panels.
            ax = fig.add_axes([.252, .557 - .246*p, .432, .216])
            extent, labels = (0, 4, 0, 1), "yx"
            label(.138, .665 - .246*p, f"M{p+1}", 16, weight="bold")
            if p != 2:
                ax.tick_params(labelbottom=False)
        else:
            height = .324 if radiation else .54
            left = .055 + .322*p
            ax = fig.add_axes([left, .48 - height/2, .27, height])
            if radiation:
                extent, labels = (-.5, .5, -.3, .3), "xy"
                caption = f"M{p+1}"
            else:
                extent, labels = (0, 1, 0, 1), ("xy", "xz", "yz")[p]
                caption = f"{labels.upper()}   /   {'zyx'[p]} = {idx:.4g}"
            label(left + .135, .513 + height/2, caption, 11, weight="bold", ha="center")
        ax.tick_params(colors=MUTED, labelsize=8, length=2, pad=3)
        for spine in ax.spines.values():
            spine.set_color("#50667d")
        if not beams or p == 2:
            ax.set_xlabel(labels[0], color=MUTED, fontsize=9, labelpad=1)
        ax.set_ylabel(labels[1], color=MUTED, fontsize=9, labelpad=2, rotation=0)
        images.append(ax.imshow(np.zeros((2, 2)), origin="lower", interpolation="nearest",
                                extent=extent, cmap=cmap, norm=norm))

    cax = fig.add_axes([.755, .13, .016, .58] if beams else [.252, .061, .496, .023])
    bar = fig.colorbar(images[0], cax=cax, orientation="vertical" if beams else "horizontal")
    ticks = norm.inverse(np.linspace(0, 1, 5))
    bar.set_ticks(ticks)
    bar.set_ticklabels([f"{tick:.3g}" for tick in ticks])
    bar.minorticks_off()
    bar.ax.tick_params(colors=MUTED, labelsize=8, length=2)
    bar.outline.set_visible(False)
    bar.set_label(quantity + "  (code units)", color=INK, fontsize=9, labelpad=7)
    if not beams:
        cax.xaxis.set_label_position("top")

    def update(t, end, planes):
        clock.set_text(f"t = {t:.5f}")
        progress.set_width(.914*t/end)
        for artist, plane in zip(images, planes):
            artist.set_data(plane.T if beams else plane)

    return canvas, update


@contextmanager
def writer(args, canvas):
    output = args.output
    output.parent.mkdir(parents=True, exist_ok=True)
    if args.frames_only:
        folder = output.with_name(output.stem + "_frames")
        folder.mkdir(exist_ok=True)
        if any(folder.glob("frame*.png")):
            raise FileExistsError(f"{folder}: previous frames exist")
        yield lambda i: canvas.print_png(str(folder / f"frame{i:05d}.png"))
        return
    if not shutil.which("ffmpeg"):
        raise RuntimeError("ffmpeg unavailable. Use --frames-only to export PNG files.")
    width, height = canvas.get_width_height()
    with tempfile.TemporaryDirectory(dir=output.parent) as temp:
        target = Path(temp) / "movie.mp4"
        cmd = ["ffmpeg", "-loglevel", "error", "-filter_threads", "1",
               "-f", "rawvideo", "-pix_fmt", "rgba", "-s:v", f"{width}x{height}",
               "-framerate", str(args.fps), "-i", "pipe:0", "-an", "-c:v", "libx264",
               "-crf", "17", "-preset", "veryfast", "-threads", "1",
               "-pix_fmt", "yuv420p", "-movflags", "+faststart", str(target)]
        with subprocess.Popen(cmd, stdin=subprocess.PIPE) as proc:
            def write(_):
                canvas.draw()
                proc.stdin.write(canvas.buffer_rgba())
            yield write
        if proc.returncode:
            raise RuntimeError(f"ffmpeg failed with status {proc.returncode}")
        target.replace(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("runroot", type=Path)
    parser.add_argument("case", choices=CASES)
    parser.add_argument("output", type=Path)
    parser.add_argument("--fps", type=float, default=10)
    parser.add_argument("--end-time", type=float)
    parser.add_argument("--frames-only", action="store_true")
    args = parser.parse_args()
    if not np.isfinite(args.fps) or args.fps <= 0:
        parser.error("--fps must be positive")
    with tempfile.TemporaryFile() as cache:
        times, shape, lo, hi = collect(args, cache)
        canvas, update = layout(args.case, shape, lo, hi)
        with writer(args, canvas) as write:
            for i, t in enumerate(times):
                update(t, times[-1], np.load(cache, allow_pickle=False))
                write(i)
        print(f"{args.case}: {len(times)} frames, grid {shape}, t = 0 to {times[-1]:g}, "
              f"slice range [{lo:.6g}, {hi:.6g}]")


if __name__ == "__main__":
    main()
