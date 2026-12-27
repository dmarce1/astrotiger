"""Second editions with the original spatial grid and optional analytic guides."""

import argparse
from contextlib import closing
from fractions import Fraction
from itertools import chain
import json
import math
from pathlib import Path
import struct
import subprocess
import tempfile

import numpy as np
from PIL import Image, ImageDraw

from build import HERE, inspect
from legacy_panels import panels, time_fraction
from slices import GOLD, MINT, label


def decoded(path, width, height):
    cmd = ["ffmpeg", "-v", "error", "-xerror", "-threads", "1", "-filter_threads", "1",
           "-hwaccel", "none", "-i", str(path), "-map", "0:v:0", "-vsync", "0", "-threads", "1",
           "-pix_fmt", "rgb24", "-f", "rawvideo", "-"]
    with subprocess.Popen(cmd, stdout=subprocess.PIPE) as p:
        while data := p.stdout.read(width*height*3):
            yield Image.frombytes("RGB", (width, height), data)
        if p.wait():
            raise ValueError(f"Corrupt movie {path}")


def encode(path, frames, fps, count):
    """Stream an exact frame pair. Publish only after validation."""
    path.parent.mkdir(parents=True, exist_ok=True)
    it = iter(frames)
    first = next(it)
    w, h = first.size
    with tempfile.TemporaryDirectory(dir=path.parent) as staging:
        movie = Path(staging) / path.name
        poster = movie.with_suffix(".png")
        cmd = ["ffmpeg", "-v", "error", "-threads", "1", "-filter_threads", "1",
               "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{w}x{h}", "-framerate", fps,
               "-i", "-", "-an", "-c:v", "libx264", "-threads", "1", "-preset", "veryfast",
               "-crf", "16", "-pix_fmt", "yuv420p", "-movie_timescale", str(Fraction(fps).numerator*1000),
               "-movflags", "+faststart", str(movie)]
        with subprocess.Popen(cmd, stdin=subprocess.PIPE) as p:
            for i, image in enumerate(chain([first], it)):
                if image.mode != "RGB" or image.size != (w, h):
                    raise ValueError(f"Frame geometry changed in {path}")
                if i == count//2:
                    image.save(poster, compress_level=2)
                p.stdin.write(image.tobytes())
            p.stdin.close()
            if p.wait() or i + 1 != count:
                raise ValueError(f"Encoding or frame count failed for {path}")
        stats = inspect(movie)
        if stats["frames"] != count or Fraction(stats["fps"]) != Fraction(fps):
            raise ValueError(f"Playback timing changed for {path}")
        poster.replace(path.with_suffix(".png"))
        movie.replace(path)
    print(f"{path.name} · {count} frames", flush=True)


def geometry(name):
    archived = panels(name)
    if archived:
        return archived
    if name == "noh_corner":
        return [(75, 150, 496, 496, 144, 144)]
    if name == "noh_3d_64":
        return [(75, 150, 496, 496, 64, 64)]
    if name in ("mhd_blast_3d_80", "mhd_rotor_3d_80"):
        return [(46+406*k, 164, 376, 376, 80, 80) for k in range(3)]
    if name == "rayleigh_taylor_3d_250":
        return [(395, 145, 490, 490, 250, 250)]
    if name == "kelvin_helmholtz_3d_250":
        return [(82+608*k, 145, 490, 490, 250, 250) for k in range(2)]
    if name == "crossing_beams_3d_m1_m4":
        return [(235, 115+126*k, 464, 116, 256, 64) for k in range(4)]
    if name == "double_shadow_3d_m1_m4":
        return [(178+525*(k%2), 111+232*(k//2), 365, 219, 60, 36) for k in range(4)]
    if name in ("point_source_3d_m1_m4", "emitting_sphere_3d_m1_m4"):
        return [(36+309*k, 213, 280, 280, 48, 48) for k in range(4)]
    if name == "dusty_shell_3d_m1":
        return [(68, 149, 524, 524, 64, 64)]
    if name == "radiation_m4_pairs":
        return [(132+607*k, 153+31*j, 469, 29, 64, 0) for k in range(2) for j in range(6)]
    if name == "dark_matter_wave":
        return [(85, 154, 452, 452, 32, 32)]
    if name == "synchronized_binary_driven":
        return [(943, 149, 192, 192, 16, 16)]
    if name == "double_mach":
        return [(48+610*k, 147, 576, 144, 4*n, n) for k, n in enumerate((120, 240))]
    if name == "current_sheet_3d":
        return [(48+615*k, 151, 456, 456, n, 0) for k, n in enumerate((32, 64))]
    if name == "evrard":
        return []
    raise ValueError(f"Unknown film geometry {name}")


def stride(w, n):
    return 1 << max(0, math.ceil(math.log2(5*n/w)))


def line(draw, bounds, major=False):
    draw.line(bounds, fill=(2, 9, 24, 59), width=3 if major else 2)
    draw.line(bounds, fill=(142, 252, 242, 147 if major else 91), width=1)


def lattice(draw, x, y, w, h, nx, ny, every):
    for j in range(0, nx, every):
        a = round(x + j*w/nx)
        line(draw, (a, y, a, y+h), j % (4*every) == 0)
    line(draw, (x+w, y, x+w, y+h), True)
    if ny:
        for j in range(0, ny, every):
            a = round(y+h-j*h/ny)
            line(draw, (x, a, x+w, a), j % (4*every) == 0)
        line(draw, (x, y, x+w, y), True)


def key(name, boxes):
    custom = {
        "evrard": "Radial mesh   ·   1,024 shells   ·   16 shells per ring",
        "synchronized_binary_driven": "64³   ·   Camera follows the stars   ·   16 × 16 inset",
        "double_mach": "480 × 120  /  960 × 240   ·   8 cells per line",
        "current_sheet_3d": "32³  /  64³   ·   Boundaries between sampled cells on the tilted plane",
        "dark_matter_wave": "32³ gravity mesh   ·   Positions only",
        "radiation_m4_pairs": "64 spatial cells   ·   Vertical lines in each photon band",
        "noh_wall_3d": "48 cells along the shock normal   ·   Transverse averages",
    }
    if name in custom:
        return custom[name]
    _, _, w, _, nx, ny = boxes[0]
    step = stride(w, nx)
    spacing = "Every cell" if step == 1 else f"{step} cells per line"
    return f"{nx} × {ny} on screen   ·   {spacing}"


def camera(layer, series, t):
    pts = ((np.arange(367)+.5)/367-.5)*2.18
    angle = -.02*np.pi*max(0., 1.-t/.02)**2
    c, s = pts*np.cos(angle), pts*np.sin(angle)
    for k, rows in enumerate(series):
        row = rows[np.argmin(np.abs(rows["time"]-t))]
        # Follow the source renderer's *sampling* coordinates in the rotating view.
        indices = np.zeros((367, 367), dtype=bool)
        for pos in (c[None, :]+s[:, None]+row["axis"], c[:, None]-s[None, :]):
            cells = (pos/row["h"]+32).astype(int)
            indices[:, 1:] |= cells[:, 1:] != cells[:, :-1]
            indices[1:] |= cells[1:] != cells[:-1]
        layer.paste((136, 247, 244, 111), (48+k*407, 152, 415+k*407, 519),
                    Image.fromarray(indices[::-1]))


def stamps(work, name, count):
    series = {
        "noh_corner": (work/"planes", "noh_corner.*.xy.bin"),
        "noh_3d_64": (work/"planes", "noh_3d.*.xy.bin"),
        "dusty_shell_3d_m1": (work.parent/"premieres", "dusty_shell_3d_m1.*.bin"),
        "point_source_3d_m1_m4": (work/"point_source_3d", "point_source_3d_m4.*.xy.bin"),
    }
    if name not in series:
        return None
    folder, pattern = series[name]
    if name in ("noh_3d_64", "noh_corner"):
        run = "noh_3d" if name == "noh_3d_64" else name
        if (work/run/(run+".done")).is_file():
            folder = work/run
    values = []
    for path in sorted(folder.glob(pattern), key=lambda p: int(p.name.split(".")[1])):
        with path.open("rb") as stream:
            values.append(struct.unpack("<d", stream.read(8))[0])
    if len(values) != count or values[0] != 0 or not np.all(np.diff(values) > 0):
        raise ValueError(f"Unmatched times for {name}, {len(values)} for {count} frames")
    return values


def guide_label(name):
    if name.startswith("noh_") and name != "noh_wall_3d":
        return "Cold shock   r = t / 3" + ("   (estimated t)" if name == "noh_3d" else "")
    if name.startswith("point_source"):
        return "Light front   r = t" + ("   (estimated t)" if name == "point_source_3d" else "")
    if name.startswith("emitting_sphere"):
        return "Sphere surface"
    if name == "dusty_shell_3d_m1":
        return "Thin-shell model"
    if name == "double_mach":
        return "Incident shock"
    return ""


def guide(draw, name, boxes, t):
    if name == "double_mach":
        for x, y, w, h, *_ in boxes:
            start = x+h*(1/6 + 20*t/math.sqrt(3))
            for i in range(0, h, 13):
                end = min(h, i+8)
                path = start+i/math.sqrt(3), y+h-i, start+end/math.sqrt(3), y+h-end
                draw.line(path, "#0b111e", 5)
                draw.line(path, GOLD, 3)
        return
    for x, y, w, h, n, _ in boxes:
        cx, cy = x+w/2, y+h/2
        if name == "noh_corner":
            cx, cy, radius = x, y+h, w*t/3
        else:
            if name == "dusty_shell_3d_m1":
                from radiation_comparisons import shell_radius
                diameter, radius = 8, shell_radius(t)
            elif name.startswith("noh_"):
                diameter, radius = 1, t/3
            else:
                diameter, radius = 4, t if name.startswith("point_source") else 1
            # Sphere intersection with k=n/2, a half cell above the origin.
            radius = w*math.sqrt(max(0, (radius/diameter)**2-(.5/n)**2))
        if radius < 2:
            continue
        box = cx-radius, cy-radius, cx+radius, cy+radius
        step = max(3, round(850/radius))
        for a in range(270 if name == "noh_corner" else 0, 360, step):
            b = min(360, a+.63*step)
            draw.arc(box, a, b, "#0b111e", 5)
            draw.arc(box, a, b, GOLD, 3)


def layers(work, name, w, h, count, frames):
    boxes = geometry(name)
    mark = guide_label(name)
    times = stamps(work, name, count)
    grid = Image.new("RGBA", (w, h+58))
    draw = ImageDraw.Draw(grid)
    if name == "synchronized_binary_driven":
        series = [np.genfromtxt(work.parent/"premieres"/"early"/(case+".csv"), names=True, delimiter=",")
                  for case in ("control", "driven")]
    if name == "evrard":
        rings = Image.new("RGBA", (498, 498))
        for shell in range(16, 725, 16):
            r = 249*shell/512
            ImageDraw.Draw(rings).ellipse((249-r, 249-r, 249+r, 249+r), outline=(143, 251, 241, 111))
        grid.paste(rings, (55, 151))
    if panels(name):
        # Re-title only the mesh edition. The archive's field movie stays byte-identical.
        if w == 1800:
            x, y, size, group = 72, round(.05*h), 19, "3D RADIATION TRANSPORT"
        elif h == 1200:
            x, y, size, group = 72, 49, 17, "3D HYDRODYNAMICS"
        else:
            x, y, size = 62, 38, 15
            if name.startswith(("point_", "crossing_", "double_", "emitting_")):
                group = "3D RADIATION"
            elif name.startswith(("mhd_", "orszag_")):
                group = "3D IDEAL MHD"
            else:
                group = "3D HYDRODYNAMICS"
        draw.rectangle((x-6, y-18, x+540, y+18), fill="#0b1523")
        label(draw, x, y, "OCTOII    /    "+group, size, "#59dfcc", bold=True)
    for box in boxes:
        lattice(draw, *box, 8 if name == "double_mach" else stride(box[2], box[4]))
    draw.rectangle((0, h, w, h+58), fill="#0a1422")
    draw.line((32, h, w-32, h), fill="#354959")
    label(draw, 36, h+29, "FIXED GRID", 19, MINT, bold=True)
    label(draw, 205, h+29, key(name, boxes), 19)
    if mark:
        label(draw, w-36, h+29, "– –   "+mark, 19, GOLD, "rm", True)
    for i, frame in enumerate(frames):
        phase = i/(count-1)
        layer = grid
        if name in ("double_mach", "current_sheet_3d", "synchronized_binary_driven"):
            layer = grid.copy()
            pen = ImageDraw.Draw(layer)
            if name == "synchronized_binary_driven":
                camera(layer, series, .025*phase)
            elif name == "double_mach":
                width = .96+.48*np.cos(np.pi*phase)**4
                for x, _, w0, _, _, n in boxes:
                    ny = max(2, round(width*n/2))
                    lattice(pen, x, 356, w0, w0//2, 2*ny, ny, 8)
            else:
                angle = np.pi/6*np.sin(np.pi*phase)**2
                for x, y, w0, h0, n, _ in boxes:
                    p = np.arange(n)+.5-n/2
                    borders = np.zeros(n-1, dtype=bool)
                    for factor in (np.cos(angle), np.sin(angle)):
                        borders |= np.diff((n/2+p*factor).astype(int)) != 0
                    for j in np.flatnonzero(borders)+1:
                        row = round(y+h0-j*h0/n)
                        line(pen, (x, row, x+w0, row))
        image = Image.new("RGB", grid.size)
        image.paste(frame)
        image.paste(layer, (0, 0), layer)
        if mark:
            t = times[i] if times else .2*phase
            if name in ("noh_3d", "point_source_3d"):
                t = time_fraction(np.asarray(frame)) * (.6 if name == "noh_3d" else 1.)
            guide(ImageDraw.Draw(image), name, boxes, t)
        yield image


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("directories", nargs="+", type=Path)
    parser.add_argument("--only", nargs="+")
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    for movie in json.loads((HERE/"catalog.json").read_text())["movies"]:
        name = movie["id"]
        if name.startswith("mms_") or (args.only and name not in args.only):
            continue  # Exact functions, no discretized solver.
        path = next((d/(name+".mp4") for d in args.directories if (d/(name+".mp4")).is_file()), None)
        if path is None:
            if args.only:
                raise FileNotFoundError(name)
            continue
        dest = args.output / path.name
        meta = dest.with_suffix(".json")
        if args.resume and meta.exists() and min(p.stat().st_mtime for p in
                                                  [dest, meta, dest.with_suffix(".png")]) >= path.stat().st_mtime:
            continue
        stats = inspect(path)
        w, h, count = stats["width"], stats["height"], stats["frames"]
        print(f"{name} · {w} × {h}", flush=True)
        if (w, h) not in ([(1440,720), (1440,1200), (1800,1050), (1800,1200)]
                          if panels(name) else [(1280,720)]):
            raise ValueError(f"Unexpected movie dimensions for {name}")
        with closing(decoded(path, w, h)) as frames:
            images = layers(args.work, name, w, h, count, frames)
            encode(dest, images, stats["fps"], count)
        note = "Fixed grid   ·   " + key(name, geometry(name))
        if mark := guide_label(name):
            note += "   ·   Gold dashes show "+mark
        meta.write_text(json.dumps(dict(meshNote=note), ensure_ascii=False))


if __name__ == "__main__":
    main()
