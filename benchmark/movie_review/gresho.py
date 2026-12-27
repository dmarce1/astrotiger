"""Gresho vortex with actual AMR leaves, passive paths and an exact speed profile."""

import argparse
from collections import deque
import csv
import json
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

from adaptive import INK, LEVEL_COLORS, _overlay, _read, revision
from mesh_movies import encode
from slices import GOLD, GRID, MINT, MUTED, WHITE, bar, field, label


NAME = "gresho_amr"
SIDE = 480


def exact(r):
    return np.maximum(0., np.minimum(5*r, 2-5*r))


def leaves(velocity, level, finest):
    # Use one point per leaf at its own center, including on the coarse grid.
    n = len(level)
    stride = 1 << (finest - level.astype(int))
    y, x = np.indices(level.shape)
    j, i = np.where((x % stride == 0) & (y % stride == 0))
    width = stride[j, i]
    dx = (i + .5*width)/n - .5
    dy = (j + .5*width)/n - .5
    r = np.hypot(dx, dy)
    vx, vy = velocity[:, j, i]
    v = (dx*vy - dy*vx) / r
    area = (width/n)**2
    cut = (i >= n//2) & (j == n//2)
    return r, v, area, cut


def sample(velocity, pos):
    n = velocity.shape[1]
    x, y = (pos*n - .5) % n
    i, j = x.astype(int), y.astype(int)
    x, y = x-i, y-j
    i1, j1 = (i+1) % n, (j+1) % n
    low = velocity[:, j, i]*(1-x) + velocity[:, j, i1]*x
    high = velocity[:, j1, i]*(1-x) + velocity[:, j1, i1]*x
    return low*(1-y) + high*y


def advect(pos, before, after, dt):
    # RK4 in the recorded velocity field with linear interpolation in time.
    def mid(p):
        return .5*(sample(before, p) + sample(after, p))
    a = sample(before, pos)
    b = mid(pos + .5*dt*a)
    c = mid(pos + .5*dt*b)
    d = sample(after, pos + dt*c)
    return (pos + (dt/6)*(a + 2*(b+c) + d)) % 1


def tracers(plane, history):
    points = np.array(history).copy()
    points[:, 1] = 1 - points[:, 1]
    tracks = np.moveaxis(np.rint(points*SIDE - .5).astype(int), 2, 0)
    draw = ImageDraw.Draw(plane, "RGBA")
    for track in tracks:
        for k in range(1, len(track)):
            x, y = map(int, track[k-1])
            u, v = map(int, track[k])
            if max(abs(u-x), abs(v-y)) < SIDE//2:
                alpha = 190*k//len(track)
                draw.line((x, y, u, v), (6, 15, 38, alpha), 4)
                draw.line((x, y, u, v), (255, 255, 255, alpha+35), 2)
        x, y = map(int, track[-1])
        draw.ellipse((x-3, y-3, x+3, y+3), WHITE, INK)


def profile(draw, r, v, area):
    def X(a):
        return 651 + a*1120

    def Y(a):
        return 475 - 292*a

    for x in np.linspace(0, .5, 6):
        draw.line((X(x), 155, X(x), 504), GRID)
        label(draw, X(x), 525, f"{x:.1f}", 17, MUTED, "mm")
    for y in np.linspace(0, 1, 6):
        draw.line((651, Y(y), 1211, Y(y)), GRID if y else MUTED)
        label(draw, 636, Y(y), f"{y:.1f}", 17, MUTED, "rm")
    label(draw, 931, 554, "Radius from the vortex center", 17, WHITE, "mm")
    keep = r <= .5
    if not np.all((v[keep] >= -.095) & (v[keep] <= 1.09)):
        raise ValueError("Adjust plot bounds for measured velocity")
    px, py = np.rint(X(r[keep])).astype(int), np.rint(Y(v[keep])).astype(int)
    marks = np.zeros((351, 564), np.uint8)
    for dy, dx in ((0, 0), (-1, 0), (1, 0), (0, -1), (0, 1)):
        marks[py-154+dy, px-650+dx] = 230
    draw.bitmap((650, 154), Image.fromarray(marks), fill=MINT)
    draw.line([(X(x), Y(y)) for x, y in ((0, 0), (.2, 1), (.4, 0), (.5, 0))], GOLD, 2)
    error = np.sum(area * np.abs(v - exact(r)))
    label(draw, 606, 610, "Mean absolute error   ·   full domain", 18, MUTED)
    label(draw, 1238, 610, f"{error:.5f}", 25, MINT, "rm", True)


def frame(row, velocity, level, counts, history, show):
    n = len(level)
    finest = len(counts)-1
    r, v, area, cut = leaves(velocity, level, finest)
    if len(r) != int(row["cells"]) or not np.isclose(area.sum(), 1):
        raise ValueError("Leaf count or total area disagrees with mesh")
    image = Image.new("RGB", (1280, 720), INK)
    draw = ImageDraw.Draw(image)
    label(draw, 36, 34, "Gresho vortex", 32, WHITE, bold=True)
    label(draw, 36, 68, "OctoII    /    2D hydrodynamics    ·    Periodic box", 17, MUTED)
    label(draw, 1244, 34, f"t = {float(row['time']):.3f}", 27, MINT, "rm", True)
    label(draw, 1244, 68, f"{len(r):,} active cells    ·    Step {int(row['step']):,}", 17, MUTED, "rm")
    draw.line((36, 86, 1244, 86), GRID, 2)
    label(draw, 36, 106, "Gas speed", 20, WHITE, bold=True)
    label(draw, 516, 106, "White trails follow the flow", 16, MUTED, "rm")
    plane = field(np.hypot(*velocity), 1., (SIDE, SIDE), "inferno")
    if show:
        index = ((2*np.arange(SIDE)+1)*n)//(2*SIDE)
        lines = _overlay(level, finest, index)
        plane.paste(lines, (0, 0), lines)
    tracers(plane, history)
    image.paste(plane, (36, 125))
    bar(image, 48, 624, 456, "inferno", np.linspace(0, 1, 5))
    label(draw, 606, 106, "Azimuthal velocity", 20, WHITE, bold=True)
    label(draw, 1206, 106, "●  Cell means", 17, MINT, "rm")
    label(draw, 1034, 106, "━  Exact", 17, GOLD, "rm")
    profile(draw, r, v, area)
    draw.line((36, 676, 1244, 676), GRID, 2)
    label(draw, 36, 699, "Cell width", 16, MUTED)
    for i, pixels in enumerate(counts):
        count = int(pixels)//4**(finest-i)
        label(draw, 150+175*i, 699, f"1/{n >> (finest-i)}   ·   {count:,}", 16, LEVEL_COLORS[i], bold=True)
    label(draw, 1244, 699, "White edges separate levels" if show else "Pressure balances rotation",
          16, MUTED, "rm")
    return image, (r[cut], v[cut])


def render(folder, movies, mesh):
    solver = revision(folder)
    with (folder / (NAME + ".csv")).open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) < 2 or float(rows[0]["time"]) != 0 or float(rows[-1]["time"]) != 3:
        raise ValueError("Expected complete t = 0 to 3 vortex recording")
    n = int(rows[0]["n"])
    highest = sum(k.startswith("level") for k in rows[0])-1
    if not (1 <= highest <= 3 and 0 < n <= SIDE and n % (2 << highest) == 0):
        raise ValueError("Invalid centered AMR grid")
    present = np.zeros(highest+1, bool)
    last = None

    def frames(show):
        nonlocal last
        radius = np.linspace(.034, .384, 14)
        angle = np.arange(6)[:, None] * np.pi / 3
        pos = .5 + (radius*np.array([np.cos(angle), np.sin(angle)])).reshape(2, -1)
        history = deque(maxlen=6)
        previous = None
        for i, row in enumerate(rows):
            t = float(row["time"])
            if (int(row["frame"]) != i or int(row["n"]) != n or not np.isfinite(t) or
                    not all(abs(float(row[k])) <= 1.e-9 for k in ("dm", "de"))):
                raise ValueError(f"Inconsistent vortex diagnostics at sample {i}")
            velocity, level, counts = _read(folder, NAME, row, n, highest, positive=False)
            present[:] |= counts > 0
            if previous is not None:
                dt = t - float(rows[i-1]["time"])
                if dt <= 0 or int(row["step"]) <= int(rows[i-1]["step"]):
                    raise ValueError("Time and solver step must advance")
                pos = advect(pos, previous, velocity, dt)
            previous = velocity
            history.append(pos)
            image, last = frame(row, velocity, level, counts, history, show)
            yield image
        if np.count_nonzero(present) < 2:
            raise ValueError("No AMR contrast recorded")

    for directory, show in ((movies, False), (mesh, True)):
        encode(directory/(NAME+".mp4"), frames(show), "12", len(rows))
    r, v = last
    note = "White edges separate solver levels. Each level halves the cell width."
    if rows[0]["changes"] == rows[-1]["changes"]:
        note += " The refined bands stayed in place throughout this run."
    return dict(id=NAME, title="Gresho vortex", field="Hydrodynamics", adaptive=True, premiere=True,
                detail=f"2D AMR · {n >> highest}² base · {n}² finest equivalent · {solver}",
                description="Gas turns like a solid disk in the core. Farther out it slows down "
                "and comes to rest. An outward rise in pressure supplies the inward force "
                "needed to keep each ring on a circle.",
                cue="Watch the peak at radius 0.2. The gold profile should hold its shape. "
                "Rounding of the peak measures numerical diffusion. White dots trace paths "
                "computed from saved velocities.", meshNote=note,
                chart=dict(title="How much of the peak survives?",
                           description="The movie shows every cell center within radius 0.5. "
                           "Here the final profile samples the first row above the centerline, "
                           "outward to the right. The exact speed rises as 5r, falls as 2 − 5r "
                           "and vanishes beyond r = 0.4.",
                           source="https://arxiv.org/pdf/0901.4107#page=42",
                           xlabel="Radius", ylabel="Azimuthal velocity", x=r.tolist(),
                           series=[dict(label="Exact", y=exact(r).tolist()),
                                   dict(label="OctoII at t = 3", y=v.tolist())]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("folder", "movies", "mesh"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    entry = render(args.folder, args.movies, args.mesh)
    (args.mesh/(NAME+".json")).write_text(json.dumps(entry, ensure_ascii=False, allow_nan=False))
