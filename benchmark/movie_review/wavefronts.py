"""Paired, time-aligned sections for the double Mach and magnetic sheet tests."""

import numpy as np
from PIL import Image

from slices import BLUE, GOLD, GRID, MINT, MUTED, WHITE, canvas, field, label


def records(folder, name, n, count, end):
    shape = (n, 4*n) if name == "mach" else (2, n, n)
    dtype = np.dtype([("header", "<f8", (3,)), ("data", "<f4", shape)])
    with (folder / f"{name}{n}.bin").open("rb") as file:
        for index in range(count + 1):
            frame = np.fromfile(file, dtype=dtype, count=1)
            if len(frame) != 1:
                raise ValueError("Truncated movie")
            (t, a, b), values = frame[0]
            if not (np.isfinite([a, b]).all() and np.isfinite(values).all()
                    and t == end * index / count):
                raise ValueError(f"Bad {name} frame {index}")
            yield t, a, b, values
        if file.read(1):
            raise ValueError("Unexpected trailing samples")


def reflection(rows):
    t = rows[0][0]
    image, draw = canvas("Mach 10 at the wall", "AstroTiger   /   Double Mach reflection    ·    HLLC", t)
    # Locate the leading compression in the wall-adjacent row of the fine grid.
    rho = rows[1][3]
    n = len(rho)
    front = (np.nonzero(rho[0] > 3)[0][-1]+1) / n
    width = .96 + .48 * np.cos(np.pi * t / .2)**4
    x0 = max(0., front-.76*width)
    for i, (_, dm, de, data) in enumerate(rows):
        if abs(dm) >= 1.e-8 or abs(de) >= 1.e-7 or np.min(data) <= 0:
            raise ValueError("Invalid Mach data")
        x = 48 + i*610
        w, h = 576, 144
        n = len(data)
        label(draw, x, 123, f"{4*n} × {n}", 22, MINT, bold=True)
        label(draw, x+w, 123, "Gas density   1.4 – 22", 18, MUTED, "rm")
        image.paste(field(data, 22, (w, h), "magma", 1.4), (x, 147))
        # Use the same physical aperture in both runs and a fixed log gradient scale.
        size = max(2, round(width*n/2))
        start = int(x0*n)
        box = (x+h*start/n, 147+h-h*size/n, x+h*(start+2*size)/n, 147+h)
        draw.rectangle(box, outline=GOLD, width=2)
        label(draw, x, 331, "Density gradient", 20, WHITE, bold=True)
        label(draw, x+w, 331, f"x = {start/n:.2f} – {(start+2*size)/n:.2f}", 18, GOLD, "rm")
        # One adjacent cell preserves centered differences on crop edges.
        first = max(0, start-1)
        gy, gx = np.gradient(data[:size+1, first:start+2*size+1], 1/n)
        crop = np.s_[:size, start-first:start-first+2*size]
        contrast = np.log1p(np.hypot(gx[crop], gy[crop]))
        image.paste(field(contrast, np.log1p(2400), (w, w//2), "bone"), (x, 356))
        draw.line((x, 645, x+w, 645), MINT, 2)
    label(draw, 48, 692, "The gold box follows the shock along the wall.", 18, MUTED)
    return image


def reversal(rows, history):
    t, _, theta, _ = rows[0]
    image, draw = canvas("A reversal of fields", "AstroTiger   /   Ideal MHD    ·    Constrained transport", t)
    blend = np.clip((t-1.25)/.65, 0, 1)
    for i, (stamp, energy, tilt, data) in enumerate(rows):
        if theta != tilt or stamp != t or energy < 0 or np.min(data[1]) < 0:
            raise ValueError("Invalid magnetic section")
        n = data.shape[1]
        x = 48 + 615*i
        col = (BLUE, GOLD)[i]
        label(draw, x, 124, f"{n}³", 23, col, bold=True)
        label(draw, x+456, 124, f"Section tilt   {np.degrees(theta):.1f}°", 18, MUTED, "rm")
        if blend < 1:
            polarity = field(data[0], 1.25, (456, 456), "RdBu_r", -1.25)
        if blend > 0:
            pressure = field(data[1], 1.8, (456, 456), "inferno")
        view = (polarity if blend == 0 else pressure if blend == 1
                else Image.blend(polarity, pressure, float(blend)))
        image.paste(view, (x, 151))
        # Vertical key, normalized to the initial uniform field strength.
        scale = np.linspace(0., 1., 128)[:, None]
        key = Image.blend(field(scale, 1., (15, 456), "RdBu_r"),
                          field(scale, 1., (15, 456)), float(blend))
        image.paste(key, (x+473, 151))
        ticks = ("+1.25", "0", "−1.25") if blend < .5 else ("1.8", "0.9", "0")
        if blend in (0., 1.):
            for y, text in zip((160, 378, 597), ticks):
                label(draw, x+497, y, text, 17, MUTED)
        history[i].append((x+246+t*31, 666-43*(energy-.4)/.65))
        draw.line((x+246, 625, x+556, 625), GRID, 1)
        if len(history[i]) > 1:
            draw.line(history[i], col, 3)
        label(draw, x, 645, f"Magnetic energy   {energy:.1%}", 17, col)
    text = "Field direction    Bᵧ / B₀" if blend == 0 else ("Magnetic pressure    P / P₀" if blend == 1
            else "Field direction   →   magnetic pressure")
    label(draw, 48, 694, text, 18, WHITE)
    return image


def wavefronts(folder, name, preview=False):
    shock = name == "mach"
    n = (16 if shock else 8) if preview else (120 if shock else 32)
    count = 12 if preview else 144
    history = ([], [])
    for rows in zip(*(records(folder, name, width, count, .2 if shock else 10.)
                      for width in (n, 2*n)), strict=True):
        yield reflection(rows) if shock else reversal(rows, history)
