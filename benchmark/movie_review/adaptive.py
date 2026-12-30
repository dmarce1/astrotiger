"""Render field and leaf-grid views from synchronized OctoII AMR recorder output."""

import argparse
import csv
import json
from pathlib import Path
import struct

from matplotlib import colormaps
import numpy as np
from PIL import Image, ImageDraw

from slices import GOLD, GRID, MINT, MUTED, WHITE, bar, label


# Each entry names an independent, previously rendered uniform-grid comparison.
FILMS = {
    "kh_amr": (
        "Kelvin–Helmholtz shear", "kelvin_helmholtz_3d_250",
        "A dense layer slides past lighter gas in the opposite direction. Small ripples at "
        "the two interfaces grow as the streams exchange momentum. This 3D run starts with "
        "the same shear profile and transverse perturbation as the uniform-grid film.",
        "Compare the density folds on the left with the patches of upward and downward flow "
        "on the right. Both panels cut the cube at z = 0.5125.",
    ),
    "mhd_rotor_amr": (
        "Magnetic rotor", "mhd_rotor_3d_80",
        "A dense disk spins in a horizontal magnetic field. As the disk twists the field, "
        "magnetic tension slows it and sends waves into the surrounding gas. This 2D run "
        "uses a disk in place of the 3D film’s spinning sphere.",
        "The right panel starts with zero vertical field. Follow the opposite signs that "
        "appear on either side of the rotating disk.",
    ),
    "mhd_blast_amr": (
        "Magnetized blast", "mhd_blast_3d_80",
        "A circular patch of gas starts at 100 times the surrounding pressure. A diagonal "
        "magnetic field resists compression across the field lines. The explosion expands "
        "in a plane in this 2D companion to the spherical blast.",
        "Follow the expanding pressure front. Compare the field compressed along its rim "
        "with the field left inside the expanding gas.",
    ),
    "current_sheet_amr": (
        "Magnetic field reversals", "current_sheet_3d",
        "The vertical field points down in the central band and up on either side. A small "
        "sideways velocity bends the two current sheets. This 2D run omits the original "
        "3D variation with depth.",
        "Follow both reversals as the flow bends them away from the original vertical strips. "
        "Any magnetic reconnection in this ideal MHD calculation is numerical.",
    ),
    "orszag_tang_amr": (
        "Orszag–Tang vortex", "orszag_tang_3d",
        "Swirls of gas bend the magnetic field, which pushes back on the flow. Compressions "
        "steepen into shocks. This planar vortex uses the 2D initial data, with no variation "
        "through the third dimension.",
        "Watch where bright pressure ridges meet. Compare those positions with reversals "
        "in the vertical magnetic field on the right.",
    ),
}

SIDE = 480
INK = "#0b111e"
LEVEL_COLORS = ("#63c7ff", "#ffca68", "#ff84ac", "#81ebbb",
                "#c695ff", "#efef8b", "#56e7ef", "#ff8a69")


def revision(folder):
    commit = (folder.parent / "revision").read_text().strip()
    if len(commit) != 40 or any(c not in "0123456789abcdef" for c in commit):
        raise ValueError("Expected full solver revision in recording directory")
    return commit[:8]


def _read(folder, name, row, n, levels, *, positive=True):
    path = folder / f"{name}.{row['frame']}.xy.bin"
    with path.open("rb") as stream:
        stamp, = struct.unpack("<d", stream.read(8))
        fields = np.fromfile(stream, dtype="<f4").reshape(3, n, n)
    raw = fields[2]
    if (stamp != float(row["time"]) or not np.isfinite(fields).all() or
            (positive and fields[0].min() <= 0) or raw.min() < 0 or raw.max() > levels or
            not np.equal(raw, np.floor(raw)).all()):
        raise ValueError(f"Invalid time, field or level in {path}")
    level = raw.astype(np.uint8)
    counts = np.bincount(level.ravel(), minlength=levels+1)
    if any(p != int(row[f"level{i}"]) for i, p in enumerate(counts)):
        raise ValueError(f"Level areas disagree with diagnostics in {path}")
    # A coarse leaf occupies a complete dyadic square on the finest raster.
    for i in range(levels):
        stride = 1 << (levels-i)
        blocks = (level == i).reshape(n//stride, stride, n//stride, stride)
        if np.any(blocks != blocks[:, :1, :, :1]):
            raise ValueError(f"Misaligned level {i} footprint in {path}")
    return fields[:2], level, counts


def _overlay(level, finest, index):
    # Use the same pixel-to-sample mapping for colors, faces and level transitions.
    visible = level[::-1][np.ix_(index, index)]
    shift = finest - visible
    x = index[None, :] >> shift
    y = index[:, None] >> shift
    lines = np.zeros(visible.shape, bool)
    lines[:, 1:] = x[:, 1:] != x[:, :-1]
    lines[1:] |= y[1:] != y[:-1]
    edge = np.zeros_like(lines)
    cross = visible[:, 1:] != visible[:, :-1]
    edge[:, 1:] |= cross
    edge[:, :-1] |= cross
    cross = visible[1:] != visible[:-1]
    edge[1:] |= cross
    edge[:-1] |= cross
    halo = edge.copy()
    halo[1:] |= edge[:-1]
    halo[:-1] |= edge[1:]
    halo[:, 1:] |= edge[:, :-1]
    halo[:, :-1] |= edge[:, 1:]
    colors = np.array([list(bytes.fromhex(c[1:])) + [25] for c in LEVEL_COLORS], dtype=np.uint8)
    rgba = colors[visible]
    rgba[lines, 3] = 105 if len(level) <= 64 else 78
    rgba[halo] = (5, 12, 23, 180)
    rgba[edge] = (251, 252, 255, 239)
    return Image.fromarray(rgba)


def _key(draw, row, counts, kh, overlay):
    center, left, right = 640, 540, 740
    label(draw, center, 148, "3D ACTIVE CELLS" if kh else "2D ACTIVE CELLS", 16, MINT, "mm", True)
    label(draw, center, 184, f"{int(row['cells']):,}", 31, WHITE, "mm", True)
    label(draw, center, 219, f"{int(row['patches']):,} leaf blocks", 17, MUTED, "mm")
    draw.line((left, 245, right, 245), GRID, 2)
    label(draw, center, 270, "XY SLICE" if kh else "FULL PLANE", 16, WHITE, "mm", True)
    total = int(counts.sum())
    x = left
    for i, count in enumerate(np.cumsum(counts)):
        end = left + round((right-left)*int(count)/total)
        if end > x:
            draw.rectangle((x, 292, end-1, 301), fill=LEVEL_COLORS[i])
        x = end
    label(draw, left, 326, "Level", 15, MUTED)
    label(draw, 663, 326, "Cells", 15, MUTED, "rm")
    label(draw, right, 326, "Area", 15, MUTED, "rm")
    for i, pixels in enumerate(counts):
        y = 355 + i * min(35, 140//max(len(counts)-1, 1))
        cells = int(pixels) // (4 ** (len(counts)-1-i))
        draw.rectangle((left, y-6, left+11, y+5), fill=LEVEL_COLORS[i])
        label(draw, left+19, y, f"L{i}", 16, LEVEL_COLORS[i], bold=True)
        label(draw, 663, y, f"{cells:,}", 16, WHITE, "rm")
        label(draw, right, y, f"{100*pixels/total:.1f}%", 15, MUTED, "rm")
    draw.line((left, 517, right, 517), GRID, 2)
    label(draw, center, 545, "CELL BOUNDARIES" if overlay else "FIELD VALUES", 16, MINT, "mm", True)
    label(draw, center, 576, "White marks a level" if overlay else "Color scales stay", 16, MUTED, "mm")
    label(draw, center, 598, "change in space." if overlay else "fixed over time.", 16, MUTED, "mm")


def _frame(row, fields, level, counts, title, kh, geometry, limits, index, show_grid):
    image = Image.new("RGB", (1280, 720), INK)
    draw = ImageDraw.Draw(image)
    label(draw, 36, 34, title, 31, WHITE, bold=True)
    label(draw, 36, 67, "OctoII    /    " + geometry, 17, MUTED)
    label(draw, 1244, 34, f"t = {float(row['time']):.4f}", 27, MINT, "rm", True)
    label(draw, 1244, 67, f"Step {int(row['step']):,}", 17, MUTED, "rm")
    draw.line((36, 85, 1244, 85), GRID, 2)
    layer = _overlay(level, len(counts)-1, index) if show_grid else None
    titles = (("Gas density", "Transverse velocity") if kh else
              ("Gas pressure", "Vertical magnetic field"))
    for j, x in enumerate((36, 764)):
        label(draw, x, 105, titles[j], 20, WHITE, bold=True)
        if not kh:
            label(draw, x+SIDE, 105, "log scale" if not j else "By / B₀", 17, MUTED, "rm")
        a, b = limits[j]
        palette = ("viridis" if kh else "magma") if j == 0 else "RdBu_r"
        sample = fields[j]
        ticks = np.linspace(a, b, 5)
        if not kh and j == 0:
            sample = np.log(sample)
            a, b = np.log(a), np.log(b)
            ticks = np.exp(np.linspace(a, b, 5))
        colors = colormaps[palette]((sample[::-1] - a)/(b - a), bytes=True)
        plane = Image.fromarray(colors[np.ix_(index, index)][:, :, :3])
        if layer is not None:
            plane.paste(layer, (0, 0), layer)
        image.paste(plane, (x, 125))
        bar(image, x+10, 626, SIDE-20, palette, ticks)
    _key(draw, row, counts, kh, show_grid)
    draw.line((36, 680, 1244, 680), GRID, 2)
    label(draw, 36, 700, "XY slice at z = 0.5125" if kh else "2D ideal MHD    /    B₀ = 1/√(4π)", 16, MUTED)
    label(draw, 1244, 700, "Adaptive mesh refinement    /    L0 is the base level", 16, MUTED, "rm")
    return image


def render(folder: Path, name: str, directory: Path, mesh: Path, magnetic=None):
    from mesh_movies import encode

    title, companion, description, cue = FILMS[name]
    kh = name == "kh_amr"
    with (folder / (name + ".csv")).open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) < 2 or float(rows[0]["time"]) != 0:
        raise ValueError(f"Missing initial frame or too few samples for {name}")
    end = {"kh_amr": 1.5, "mhd_blast_amr": .2, "mhd_rotor_amr": .15,
           "current_sheet_amr": 10., "orszag_tang_amr": .5}[name]
    if float(rows[-1]["time"]) != end:
        raise ValueError(f"Incomplete recording of {name}")
    n = int(rows[0]["n"])
    levels = sum(k.startswith("level") for k in rows[0]) - 1
    if not (0 < levels < len(LEVEL_COLORS) and 0 < n <= SIDE and n % 2**levels == 0):
        raise ValueError(f"Unsupported refinement hierarchy for {name}")
    base = n >> levels
    exponent = "³" if kh else "²"
    geometry = (("3D hydrodynamics" if kh else "2D magnetohydrodynamics") +
                f"    ·    {base}{exponent} base grid    ·    {n}{exponent} finest equivalent")
    flux = rows[0].get("flux", "HLLD")
    if not kh:
        if flux not in ("HLL", "HLLD") or any(r.get("flux", "HLLD") != flux for r in rows):
            raise ValueError(f"Inconsistent MHD solver for {name}")
        geometry += "    ·    " + flux + " / CT"
    low = np.full(2, np.inf)
    high = -low
    last = -1.
    for frame, row in enumerate(rows):
        t = float(row["time"])
        if (int(row["frame"]) != frame or int(row["n"]) != n or not last < t or
                not np.isfinite(t) or not np.isfinite([float(row["dm"]), float(row["de"])]).all()):
            raise ValueError(f"Inconsistent sample {frame} for {name}")
        last = t
        data, _, counts = _read(folder, name, row, n, levels)
        if not kh and sum(int(p) // 4**(levels-i) for i, p in enumerate(counts)) != int(row["cells"]):
            raise ValueError(f"Incorrect active cell count for {name}")
        low = np.minimum(low, data.min(axis=(1, 2)))
        high = np.maximum(high, data.max(axis=(1, 2)))
    bound = max(abs(low[1]), high[1])
    if high[0] <= low[0] or bound <= 0:
        raise ValueError(f"Degenerate field range for {name}")
    if len([k for k in rows[0] if k.startswith("level") and any(int(r[k]) for r in rows)]) < 2:
        raise ValueError(f"No refinement contrast recorded for {name}")
    limits = [(low[0], high[0]), (-bound, bound)]
    index = ((2 * np.arange(SIDE) + 1) * n) // (2 * SIDE)

    def frames(show_grid):
        for row in rows:
            values, level, counts = _read(folder, name, row, n, levels)
            image = _frame(row, values, level, counts, title, kh, geometry, limits, index, show_grid)
            if magnetic is not None:
                layer = magnetic(row, values[1])
                for x in (36, 764):
                    image.paste(layer, (x, 125), layer)
                label(ImageDraw.Draw(image), 640, 700, "→  Magnetic field", 16, MINT, "mm", True)
            yield image

    for out, show in ((directory, False), (mesh, True)):
        out.mkdir(parents=True, exist_ok=True)
        encode(out / f"{name}.mp4", frames(show), "12", len(rows))
    note = ("The grid follows cells intersecting the XY slice. The active cell total covers the cube."
            if kh else "The grid shows all active cells of this separate 2D run.")
    if name == "current_sheet_amr":
        description += f" {flux} with constrained transport reached t = 10."
        note += " Refinement stays at the original sheet positions even as the gas moves."
    else:
        note += " Jumps in density or total energy guide refinement."
        if int(rows[-1]["changes"]) == int(rows[0]["changes"]):
            note += " The initial refined regions stayed in place for this run."
    if not kh:
        note += f" The calculation uses {flux} with constrained transport."
    note += " White lines separate refinement levels. Each level halves the cell width."
    return dict(id=name, title=title + (" · 3D AMR" if kh else " · 2D AMR"),
                field="Hydrodynamics" if kh else "Magnetohydrodynamics",
                description=description, cue=cue,
                detail=f"{base}{exponent} base grid · {n}{exponent} finest equivalent",
                adaptive=True, companion=companion, meshNote=note)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("name", choices=FILMS)
    parser.add_argument("movies", type=Path)
    parser.add_argument("mesh", type=Path)
    args = parser.parse_args()
    entry = render(args.folder, args.name, args.movies, args.mesh)
    (args.mesh/(args.name+".json")).write_text(json.dumps(entry, ensure_ascii=False))
