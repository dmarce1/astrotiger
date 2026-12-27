"""Colors follow the same individual particles throughout the AstroTiger wave."""
from pathlib import Path
import struct

import numpy as np
from PIL import Image, ImageDraw

from slices import GOLD, GRID, MINT, MUTED, WHITE, canvas, label


def _color(x):
    """Use cool and warm hues on opposite sides of the initial density peak."""
    inner, outer = (([117, 247, 250], [83, 118, 245]) if x < 0 else
                    ([255, 223, 107], [248, 83, 123]))
    return tuple(round(a + 2*abs(x)*(b-a)) for a, b in zip(inner, outer))


def _series(folder):
    source = Path(folder) / "fold.bin"
    with source.open("rb") as f:
        magic, width, n = struct.unpack("<8sII", f.read(16))
    if magic != b"ATFOLD01" or not (8 <= n <= 256 and n % 2 == 0 and 8 <= width <= 256):
        raise ValueError("Invalid fold header")
    layout = np.dtype([("time", "<f8"), ("gap", "<f8"), ("x", "<f4", (n, n)),
                       ("y", "<f4", (n, n)), ("p", "<f4", (n,))])
    records = np.memmap(source, mode="r", offset=16, dtype=layout)
    times = records["time"]
    if not (times[0] == 0 and times[-1] == 5.8 and np.all(np.diff(times) > 0)):
        raise ValueError("Incomplete fold sequence")
    if not all(np.isfinite(row["x"]).all() and np.isfinite(row["y"]).all() and
               np.isfinite(row["p"]).all() and np.isfinite(row["gap"]) for row in records):
        raise ValueError("Invalid coordinates in fold sequence")
    if not (np.all(np.diff(records[0]["x"][:, n//2]) > 0) and np.all(records[0]["p"] == 0)):
        raise ValueError("Initial state is not an ordered cold wave")
    first = np.flatnonzero(records["gap"] <= 0)
    if not len(first) or first[0] == 0:
        raise ValueError("Missing first reversal")
    return width, n, records, int(first[0])


def fold(folder):
    """Yield one 1280 by 720 RGB image per recorded state, including t = 0."""
    width, n, rows, first = _series(folder)
    x0 = rows[0]["x"][:, n//2]
    colors = [_color(x) for x in x0]
    pmax = np.ceil(20 * np.max(np.abs(rows["p"]))) / 20
    if not pmax > 0:
        raise ValueError("No measured particle motion")
    t0, t1 = rows[first-1]["time"], rows[first]["time"]
    left, right, top, box = 85, 715, 154, 452
    bottom = top + box
    ticks = (-.5, -.25, 0, .25, .5)
    point_size = max(1, min(4, round(.49 * box/n)))
    detail = f"AstroTiger   /   {n}³ particles   ·   {width}³ gravity mesh   ·   fixed box"
    background, base = canvas("The first fold", detail, 0)
    # Keep the frame and axes fixed. No rescaling as matter flows through x = 0.
    for x, name, axis in [(left, "Particle positions", "y"),
                          (right, "Position and momentum", "pₓ")]:
        label(base, x, 121, name, 22, bold=True)
        label(base, x+box, 121, "One layer" if x == left else "Middle row", 17, MUTED, "rm")
        base.rectangle((x, top, x+box, bottom), fill="#080e19")
        for tick in ticks:
            pos = x + (tick + .5)*box
            height = bottom - (tick + .5)*box
            base.line((pos, top, pos, bottom), GRID if tick else "#455777", 1)
            base.line((x, height, x+box, height), "#455777" if tick == 0 and x == right else GRID, 1)
            label(base, pos, bottom+20, f"{tick:g}", 16, MUTED, "mm")
            value = tick+.5 if x == left else 2*tick*pmax
            label(base, x-12, height, f"{value:.3g}", 16, MUTED, "rm")
        label(base, x-64, top+box/2-28, axis, 18, WHITE, "mm", True)
        label(base, x+box/2, bottom+48, "Position x", 18, WHITE, "mm")
    label(base, 46, 693, "Initial x", 18, MUTED)
    label(base, 160, 693, "−0.5", 16, MUTED, "rm")
    for j in range(280):
        base.line((173+j, 686, 173+j, 700), fill=_color((j+.5)/280-.5))
    label(base, 465, 693, "+0.5", 16, MUTED)
    # Remove the placeholder clock once before copying the fixed layout.
    base.rectangle((978, 20, 1279, 78), fill="#0b111e")
    for index, row in enumerate(rows):
        t = row["time"]
        image = background.copy()
        draw = ImageDraw.Draw(image)
        label(draw, 1230, 48, f"t = {t:.3f}", 28, MINT, "rm", True)
        slow = index > 0 and np.isclose(t - rows[index-1]["time"], .01, atol=1e-9)
        if index >= first:
            subtitle = f"First crossing    {t0:.3f} < t ≤ {t1:.3f}"
        else:
            subtitle = "Gravity draws the layers together"
        label(draw, 360, 48, subtitle, 20, GOLD if index >= first else WHITE)
        if slow:
            label(draw, 934, 48, "6× slower", 18, GOLD, "rm", True)

        # The same layer is used on both sides. Keep actual y coordinates.
        xs = np.rint((row["x"]+.5)*box).astype(int)
        ys = np.rint((1.-row["y"])*box).astype(int)
        for i, color in enumerate(colors):
            for x, y in zip((left+xs[i]).tolist(), (top+ys[i]).tolist()):
                draw.ellipse((x-point_size/2, y-point_size/2, x+point_size/2, y+point_size/2),
                             fill=color)
        # Join adjacent particle labels, never sort by the current x coordinates.
        # A loop then appears naturally wherever the trajectory has folded.
        points = list(zip((right+xs[:, n//2]).tolist(),
                          np.rint(top+box/2*(1.-row["p"]/pmax)).astype(int).tolist()))
        for i, (a, b) in enumerate(zip(points, points[1:])):
            if abs(a[0] - b[0]) < box/2:
                draw.line((a, b), colors[i], 2)
        for (x, y), color in zip(points, colors):
            draw.ellipse((x-3, y-3, x+3, y+3), fill=color)
        yield image
