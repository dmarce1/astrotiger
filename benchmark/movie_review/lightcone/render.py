"""Make the two synchronized OctoII movie-review editions from actual crossings."""

import argparse
import json
from pathlib import Path
import sys
import tempfile

import numpy as np
from PIL import Image, ImageDraw

from projection import DEPTH, WIDTH, grid, healpix, project, verify

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mesh_movies import encode
from slices import MINT, MUTED, WHITE, label

NAME = "dark_matter_lightcone"
INK = "#070f1c"
SCALE = ["080d28", "12205b", "293987", "5853a3", "a9649a", "e37875", "ff9e53", "ffd476", "fff9cc"]
FPS = 16
WINDOW = 40


def sequence():
    # Each tick includes or drops whole, measured 1 Mpc layers.
    yield from [(DEPTH - WINDOW, DEPTH)] * 8
    for lo in range(DEPTH - WINDOW - 1, -1, -1):
        yield lo, lo + WINDOW
    yield from [(0, WINDOW)] * 8
    for hi in range(WINDOW + 2, DEPTH + 1, 2):
        yield 0, hi
    yield from [(0, DEPTH)] * (2 * FPS)


def palette():
    ramp = np.array([list(bytes.fromhex(c)) for c in SCALE])
    t = np.linspace(0, len(ramp) - 1, 1024)
    return np.rint(np.stack([np.interp(t, np.arange(len(ramp)), c)
                             for c in ramp.T], axis=1)).astype(np.uint8)


def backdrop(colors, mesh):
    image = Image.new("RGB", (1600, 900), INK)
    d = ImageDraw.Draw(image)
    label(d, 54, 52, "Dark matter on the past light cone", 42, WHITE, bold=True)
    label(d, 1546, 54, "2LPT   ·   128³ particles   ·   Observer at z = 0", 25, MUTED, "rm")
    d.line((54, 98, 1546, 98), "#293a50", 2)
    label(d, 1546, 142, "HEALPix grid" if mesh else "Mollweide", 25, MINT, "rm", True)
    label(d, 1546, 182, "Nside 64   ·   2.8° FWHM", 23, MUTED, "rm")
    label(d, 54, 758, "Comoving distance  (Mpc)", 27, WHITE, bold=True)
    d.rounded_rectangle((54, 796, 894, 813), radius=8, fill="#283b52")
    for i in range(5):
        x = 54 + 210*i
        d.line((x, 818, x, 828), MUTED, 2)
        label(d, x, 853, "0" if not i else str(i * 50), 23, MUTED, "mm")
    label(d, 1018, 758, "Relative projected mass per Mpc", 26, WHITE, bold=True)
    ramp = Image.fromarray(colors[None, :, :]).resize((520, 18))
    image.paste(ramp, (1018, 796))
    for i, tick in enumerate(("≤ ¼×", "½×", "1×", "2×", "≥ 4×")):
        x = 1018 + 130*i
        d.line((x, 818, x, 828), MUTED, 2)
        label(d, x, 853, tick, 23, MUTED, "mm")
    return image


def frames(prefix, mean, overlay, bounds):
    colors = palette()
    base = backdrop(colors, overlay is not None)
    size = (WIDTH, WIDTH // 2)
    pos = ((base.width - WIDTH) // 2, 116)
    mask = Image.new("L", (size[0]*3, size[1]*3))
    ImageDraw.Draw(mask).ellipse((0, 0, mask.width-1, mask.height-1), fill=255)
    mask = mask.resize(size, Image.Resampling.LANCZOS)
    last = None
    for lo, hi in bounds:
        if (lo, hi) != last:
            # Use one full-cone mean per unit distance at every depth.
            values = (prefix[hi] - prefix[lo]) / (mean * (hi - lo))
            indices = np.rint((np.log2(np.clip(values, 0.25, 4)) + 2) * 255.75)
            field = Image.fromarray(colors[indices.astype(np.int32)])
            sky = field.resize(size, Image.Resampling.BICUBIC)
            if overlay is not None:
                sky.paste((210, 249, 255), (0, 0, *size), overlay)
            frame = base.copy()
            frame.paste(sky, pos, mask)
            d = ImageDraw.Draw(frame)
            kind = "Full light cone" if hi-lo == DEPTH else (
                "Radial slice" if hi-lo == WINDOW else "Integrated sky")
            label(d, 54, 142, kind, 25, MINT, bold=True)
            label(d, 54, 185, f"{lo}–{hi} Mpc", 32, WHITE, bold=True)
            start, end = (54 + round(840 * r / DEPTH) for r in (lo, hi))
            d.rounded_rectangle((start, 796, end, 813), radius=8, fill=MINT)
            for x in (start, end):
                d.line((x, 788, x, 819), WHITE, 3)
            last = lo, hi
        yield frame


def render(raw, destination, reference, preview):
    layers, mean = verify(raw, reference)
    hp = healpix()
    bounds = list(sequence())
    destination.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as work:
        prefix = project(hp, layers, Path(work) / "prefix.f32")
        overlay = grid(hp)
        for edition in ("movies", "mesh"):
            lines = overlay if edition == "mesh" else None
            output = destination / edition / (NAME + ".mp4")
            if preview:
                for i, pair in enumerate(((160, 200), (80, 120), (0, 40), (0, 200))):
                    next(frames(prefix, mean, lines, [pair])).save(destination / f"{edition}-{i}.png")
                continue
            encode(output, frames(prefix, mean, lines, bounds), str(FPS), len(bounds))
            next(frames(prefix, mean, lines, [bounds[-1]])).save(output.with_suffix(".png"))
    if not preview:
        info = Path(__file__).with_name(NAME + ".json")
        if json.loads(info.read_text())["id"] != NAME:
            raise ValueError("Wrong premiere ID")
        (destination / 'mesh' / info.name).write_bytes(info.read_bytes())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("recording", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--reference", type=Path, help="independent full light-cone file")
    parser.add_argument("--preview", action="store_true")
    args = parser.parse_args()
    render(args.recording, args.destination, args.reference, args.preview)
