"""Two matched views of the lapse in OctoII's single Schwarzschild puncture."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

from adaptive import INK, revision
from mesh_movies import encode
from slices import BLUE, GOLD, GRID, MINT, MUTED, WHITE, bar, field, label


NAME = "schwarzschild_puncture"
SIDE = 504
LENGTH = 12.


def geometry(cells):
    n = cells * 7
    if cells < 4 or cells % 4 or n > SIDE:
        raise ValueError("Unsupported puncture mesh")
    h = LENGTH/n
    z = h/2
    x = h*(np.arange(n) - n/2 + .5)
    r = np.sqrt(x[:, None]**2 + x[None, :]**2 + z*z)
    core = np.abs(x) < LENGTH/4
    return z, r, core[:, None] & core[None, :]


def analytic(r):
    return (1 + .5/r)**-2


def read(folder, row, core):
    path = folder / f"puncture.{row['step']}.xy.bin"
    raw = np.fromfile(path, dtype="<f8")
    if not np.isfinite(raw).all() or not len(raw) or raw[0] != float(row["t"]):
        raise ValueError(f"Invalid timestamp or nonfinite sample at {path}")
    lapse, curvature, order = raw[1:].reshape(3, *core.shape)
    if not np.array_equal(order, np.where(core, 7, 4)):
        raise ValueError("Element and WENO sample map differs from recorded mesh")
    if (lapse.min() <= 0 or
            not np.isclose(lapse[core].min(), float(row["min_lapse"]), atol=2.e-14, rtol=0) or
            np.max(np.abs(curvature[core])) > float(row["max_abs_K"]) + 2.e-14):
        raise ValueError("Inconsistent lapse or curvature")
    if float(row["t"]) == 0 and np.any(curvature):
        raise ValueError("Initial data must be time symmetric")
    return lapse


def overlay(core):
    # Each seven-pixel block is either one DG element or 7 by 7 native subcells.
    n = len(core)
    if core.shape != (n, n) or n % 7 or n > SIDE:
        raise ValueError("Invalid subcell geometry")
    index = ((2*np.arange(SIDE)+1)*n)//(2*SIDE)
    inner = core[::-1][np.ix_(index, index)]
    changed = index != np.roll(index, 1)
    border = changed & (index % 7 == 0)
    sub = (changed[:, None] | changed[None, :]) & inner
    element = border[:, None] | border[None, :]
    rgba = np.zeros((SIDE, SIDE, 4), np.uint8)
    rgba[sub] = (255, 197, 77, 118)
    rgba[element] = (96, 201, 255, 163)
    transition = np.zeros_like(inner)
    cross = inner[:, 1:] != inner[:, :-1]
    transition[:, :-1] = cross
    transition[:, 1:] |= cross
    cross = inner[1:] != inner[:-1]
    transition[1:] |= cross
    transition[:-1] |= cross
    rgba[transition] = (255, 255, 255, 212)
    rgba[-1, :] = rgba[:, -1] = (96, 201, 255, 163)
    return Image.fromarray(rgba)


def frame(row, lapse, initial, limit, signed, z, layer, trend, step):
    image = Image.new("RGB", (1280, 720), INK)
    draw = ImageDraw.Draw(image)
    label(draw, 36, 34, "Schwarzschild puncture", 31, WHITE, bold=True)
    label(draw, 36, 68, "OctoII    /    General relativity    ·    Single nonspinning black hole", 17, MUTED)
    label(draw, 1244, 34, f"t / M = {float(row['t']):.4f}", 27, MINT, "rm", True)
    label(draw, 1244, 68, f"FO-CCZ4    ·    Step {step}", 17, MUTED, "rm")
    draw.line((36, 85, 1244, 85), GRID, 2)
    label(draw, 36, 105, "Lapse   α", 20, WHITE, bold=True)
    label(draw, 540, 105, "12 M across", 17, MUTED, "rm")
    label(draw, 740, 105, "Change since t = 0", 20, WHITE, bold=True)
    label(draw, 1244, 105, "Δα   ·   asinh scale", 17, MUTED, "rm")
    soft = limit/100
    scale = np.arcsinh(limit/soft)
    change = np.arcsinh((lapse-initial)/soft)/scale
    for x, values, palette, low, ticks in (
        (36, lapse, "magma", 0., np.linspace(0, 1, 5)),
        (740, change, "RdBu_r" if signed else "viridis", -1. if signed else 0.,
         soft*np.sinh(np.linspace(-scale if signed else 0., scale, 5))),
    ):
        plane = field(values, 1., (SIDE, SIDE), palette, low)
        if layer is not None:
            plane.paste(layer, (0, 0), layer)
        mark = ImageDraw.Draw(plane)
        center = (SIDE-1)/2
        radius = SIDE/LENGTH*np.sqrt(.25-z*z)
        bounds = (center-radius, center-radius, center+radius, center+radius)
        for angle in range(0, 360, 36):
            mark.arc(bounds, angle, angle+22, INK, width=4)
            mark.arc(bounds, angle, angle+22, GOLD, width=2)
        image.paste(plane, (x, 123))
        bar(image, x+34, 638, SIDE-68, palette, ticks)
    label(draw, 640, 162, "MINIMUM α", 16, MINT, "mm", True)
    label(draw, 640, 197, f"{float(row['min_lapse']):.6f}", 24, WHITE, "mm", True)
    x, y = trend
    draw.line((564, 235, 564, 307, 716, 307), GRID, 2)
    draw.line((564, y[0], 716, y[0]), MUTED, 1)
    if step:
        draw.line(list(zip(x[:step+1], y[:step+1])), MINT, 2)
    draw.ellipse((x[step]-3, y[step]-3, x[step]+3, y[step]+3), MINT)
    label(draw, 640, 328, "Time  →", 16, MUTED, "mm")
    draw.line((564, 353, 716, 353), GRID, 2)
    label(draw, 640, 378, "MAXIMUM |K| M", 16, MINT, "mm", True)
    label(draw, 640, 412, f"{float(row['max_abs_K']):.5f}", 24, WHITE, "mm", True)
    draw.line((564, 448, 716, 448), GRID, 2)
    label(draw, 640, 478, "INITIAL THROAT", 16, GOLD, "mm", True)
    label(draw, 640, 509, "r = 0.5 M", 20, WHITE, "mm")
    label(draw, 640, 551, "Dashed circle", 16, MUTED, "mm")
    label(draw, 640, 575, "stays fixed", 16, MUTED, "mm")
    draw.line((36, 686, 1244, 686), GRID, 2)
    label(draw, 36, 703, f"XY plane    ·    z = {z:.4f} M", 16, MUTED)
    if layer is None:
        label(draw, 1244, 703, "The hole stays centered as the time slicing changes.", 16, MUTED, "rm")
    else:
        label(draw, 868, 703, "Element edges", 16, BLUE, "rm", True)
        label(draw, 1244, 703, "7 × 7 WENO subcells in the inner region", 16, GOLD, "rm", True)
    return image


def render(folder, cells, movies, mesh):
    solver = revision(folder)
    z, radius, core = geometry(cells)
    with (folder/"puncture.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    t = np.array([float(row["t"]) for row in rows])
    if (len(t) < 2 or t[0] != 0 or t[-1] != .5 or not np.all(np.diff(t) > 0) or
            any(int(row["step"]) != j or not np.isfinite(list(map(float, row.values()))).all()
                for j, row in enumerate(rows))):
        raise ValueError("Incomplete or invalid puncture history")
    initial = read(folder, rows[0], core)
    exact = analytic(radius)
    if not np.allclose(initial[core], exact[core], rtol=0, atol=2.e-14):
        raise ValueError("Native WENO samples disagree with initial lapse")
    limit = 0
    signed = False
    for row in rows:
        lapse = read(folder, row, core)
        if lapse.max() > 1:
            raise ValueError("Adjust lapse scale")
        delta = lapse-initial
        signed = signed or bool(np.any(delta < 0))
        limit = max(limit, np.abs(delta).max())
    track = np.array([float(row["min_lapse"]) for row in rows])
    if not limit > 0 or np.ptp(track) == 0:
        raise ValueError("Missing lapse evolution")
    trend = (564 + t/t[-1]*152, 301 - 60*(track-track.min())/np.ptp(track))

    def frames(layer):
        for i, row in enumerate(rows):
            yield frame(row, read(folder, row, core), initial, limit, signed, z, layer, trend, i)

    for directory, grid in ((movies, None), (mesh, overlay(core))):
        encode(directory/(NAME+".mp4"), frames(grid), "10", len(rows))
    mid = len(core)//2
    ray = (mid, slice(mid, None))
    key = ("Red indicates an increase and blue a decrease." if signed else
           "The brightest ring shows where the lapse increased most.")
    return dict(id=NAME, title="Schwarzschild puncture", field="General relativity", premiere=True,
                detail=f"3D FO-CCZ4 · {cells}³ elements · t = 0 to 0.5 M · {solver}",
                description="A single black hole sits at the center. The lapse tells us how much "
                "proper time passes for observers moving perpendicular to the time slices. "
                "The trace of the extrinsic curvature, K, measures how the spatial volume "
                "changes along those observers’ paths.",
                cue=f"The right panel magnifies changes from the first frame. {key} "
                "The dashed circle marks the initial throat only. "
                "This short run does not track a moving horizon.",
                meshLabel="DG + subcells",
                meshNote="The fixed grid combines cubic discontinuous Galerkin elements outside "
                "with seven finite-difference subcells per axis inside. White edges mark the "
                "interface. The outer fields use cubic interpolation at matching sample positions.",
                chart=dict(title="Starting a Schwarzschild black hole",
                           description="At t = 0 the prescribed lapse is (1 + M/2r)⁻². Follow the "
                           "first row above the center toward positive x. The initial samples "
                           "and formula nearly coincide. The final curve shows the change in "
                           "time slicing. The formula applies only to the initial data.",
                           source="https://arxiv.org/pdf/1211.6632#page=10",
                           xlabel="Isotropic radius at t = 0, r / M", ylabel="Lapse α",
                           x=radius[ray].tolist(),
                           series=[dict(label="Exact initial", y=exact[ray].tolist()),
                                   dict(label="OctoII initial", y=initial[ray].tolist()),
                                   dict(label="OctoII at 0.5 M", y=lapse[ray].tolist())]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("cells", type=int)
    parser.add_argument("movies", type=Path)
    parser.add_argument("mesh", type=Path)
    args = parser.parse_args()
    entry = render(args.folder, args.cells, args.movies, args.mesh)
    (args.mesh/(NAME+".json")).write_text(json.dumps(entry, ensure_ascii=False, allow_nan=False))
