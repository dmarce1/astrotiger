"""Render AstroTiger movie planes one frame at a time (NumPy, Pillow, Matplotlib, FFmpeg)."""

import argparse
from functools import lru_cache
from pathlib import Path
import struct
import subprocess

from matplotlib import colormaps
import numpy as np
from PIL import Image, ImageDraw, ImageFont


WHITE, MUTED, GRID = "#f3f5ff", "#acbbcf", "#283446"
MINT, GOLD, BLUE = "#72eddb", "#ffcd76", "#60c6ff"
WIDTH, HEIGHT = 1280, 720


@lru_cache(None)
def font(size, bold):
    return ImageFont.truetype("DejaVuSans" + ("-Bold" if bold else "") + ".ttf", size)


def label(draw, x, y, text, size=20, color=WHITE, anchor="lm", bold=False):
    draw.text((x, y), str(text), font=font(size, bold), fill=color, anchor=anchor)


def field(values, maximum, size, palette="inferno", minimum=0):
    colors = colormaps[palette]((values[::-1] - minimum) / (maximum - minimum), bytes=True)
    return Image.fromarray(colors[:, :, :3]).resize(size, Image.Resampling.NEAREST)


def canvas(title, detail, t):
    image = Image.new("RGB", (WIDTH, HEIGHT), "#0b111e")
    draw = ImageDraw.Draw(image)
    label(draw, 48, 47, title, 34, bold=True)
    label(draw, 1230, 48, f"t = {t:.3f}", 28, MINT, "rm", True)
    draw.line((48, 89, 1232, 89), GRID, 2)
    label(draw, 1230, 693, detail, 18, MUTED, "rm")
    return image, draw


def noh(t, rho, corner):
    n = len(rho)
    peak, rmax, title = ((16, 1, "Noh shock at two reflecting walls") if corner else
                         (64, .5, "Spherical Noh implosion"))
    size = 496
    detail = f"AstroTiger   /   {n} × {n}" + ("" if corner else f" × {n}   ·   z = {0.5+0.5/n:.3f}")
    image, draw = canvas(title, detail, t)
    x, y = 75, 150
    label(draw, x, 119, "Gas density", 21, bold=True)
    label(draw, x+size, 119, "Inflow from top and right" if corner else "Central slice", 18, MUTED, "rm")
    image.paste(field(rho, peak, (size, size)), (x, y))
    if corner:
        draw.line((x-2, y, x-2, y+size+2, x+size, y+size+2), MINT, 4)
        label(draw, x + size/2, 679, "Reflecting wall", 19, MINT, "mm")
        side = Image.new("RGBA", (196, 30))
        label(ImageDraw.Draw(side), 98, 15, "Reflecting wall", 19, MINT, "mm")
        side = side.transpose(Image.Transpose.ROTATE_90)
        image.paste(side, (21, 300), side)
        for p in range(48, size, 100):
            for a, b, u, v in [(x+p, y, -p/size, 1), (x+size, y+size-p, -1, p/size)]:
                draw.line((a, b, a+25*u, b+25*v), WHITE, 2)
                draw.polygon([(a+30*u, b+30*v), (a+20*u+5*v, b+20*v-5*u),
                              (a+20*u-5*v, b+20*v+5*u)], WHITE)
    left, right, top, bottom = 690, 1216, 190, 535
    label(draw, left, 119, "Density vs. distance from " + ("corner" if corner else "center"), 21, bold=True)
    def px(r):
        return left + (right-left) * r/rmax
    def py(value):
        return bottom - (bottom-top) * value/(1.125*peak)
    for value in range(0, peak+1, peak//4):
        draw.line((left, py(value), right, py(value)), GRID, 2)
        label(draw, left-17, py(value), value, 18, MUTED, "rm")
    for r in np.linspace(0, rmax, 6):
        draw.line((px(r), top, px(r), bottom), GRID, 1)
        label(draw, px(r), bottom+22, f"{r:.1f}", 18, MUTED, "mm")
    q = (np.arange(n)+0.5)/n - (0 if corner else .5)
    radius = np.sqrt(q[:, None]**2 + q**2 + (0 if corner else (.5/n)**2))
    mask = radius <= rmax
    # Plot all cells in the displayed slice. No radial fit or averaging.
    xx = np.rint(px(radius[mask])).astype(int)
    yy = np.rint(py(rho[mask])).astype(int)
    for offset in [(0, 0), (1, 0), (0, 1), (1, 1)]:
        draw.point(list(zip(xx+offset[0], yy+offset[1])), BLUE)
    shock = t / 3
    r = np.linspace(max(shock, 1.e-10), rmax, 400)
    curve = list(zip(px(r), py((1 + t/r)**(1 if corner else 2))))
    if t:
        curve = [(left, py(peak)), (px(shock), py(peak))] + curve
    draw.line(curve, GOLD, 2)
    for pos, color, text in [(left, BLUE, "Computed cells"), (left+247, GOLD, "Cold limit")]:
        draw.line((pos, 612, pos+31, 612), color, 4)
        label(draw, pos+43, 612, text, 19)
    label(draw, left, 164, f"Cold shock radius   t/3 = {shock:.3f}", 19, GOLD)
    return image


def frames(folder, name, shape):
    paths = sorted(folder.glob(name + ".*.xy.bin"), key=lambda p: int(p.name.split(".")[1]))
    last = -1.
    for path in paths:
        with path.open("rb") as f:
            t, = struct.unpack("<d", f.read(8))
            data = np.fromfile(f, "<f4").reshape(shape)
        if not (np.isfinite(data).all() and last < t and np.isfinite(t)):
            raise ValueError(path)
        last = t
        yield t, data


def encode(out, series, render, end):
    def images():
        t = None
        for i, (t, data) in enumerate(series):
            if i == 0 and t != 0:
                raise ValueError("Missing initial frame")
            yield render(t, data)
        if t is None or abs(t - end) > 1.e-12:
            raise ValueError(f"Incomplete series ends at {t}, expected {end}")
    encode_images(out, images())


def encode_images(out, images):
    out.parent.mkdir(parents=True, exist_ok=True)
    movie = out.with_suffix(".mp4")
    cmd = ["ffmpeg", "-loglevel", "error", "-y", "-threads", "1", "-filter_threads", "1",
           "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{WIDTH}x{HEIGHT}", "-framerate", "12",
           "-i", "-", "-an", "-vcodec", "libx264", "-threads", "1", "-preset", "veryfast",
           "-crf", "16", "-pix_fmt", "yuv420p", "-movflags", "+faststart", str(movie)]
    image = None
    with subprocess.Popen(cmd, stdin=subprocess.PIPE) as proc:
        for i, image in enumerate(images):
            if image.mode != "RGB" or image.size != (WIDTH, HEIGHT):
                raise ValueError("Expected a 1280 by 720 RGB image")
            proc.stdin.write(image.tobytes())
        if image is None or i == 0:
            raise ValueError("An animation requires multiple frames")
        image.save(out.with_suffix(".png"))
    if proc.returncode:
        raise subprocess.CalledProcessError(proc.returncode, cmd)
    print(movie, i+1, "frames")


def bar(image, x, y, width, palette, ticks):
    draw = ImageDraw.Draw(image)
    image.paste(field(np.linspace(0, 1, width)[None, :], 1, (width, 11), palette), (x, y))
    for i, v in enumerate(ticks):
        label(draw, x+width*i/(len(ticks)-1), y+31, f"{v:.3g}", 17, MUTED, "mm")


def pressure(t, planes, title, low, high):
    image, draw = canvas(title, "AstroTiger   /   80 × 80 × 80", t)
    label(draw, 48, 122, "Gas pressure   ·   logarithmic scale", 21, bold=True)
    label(draw, 1230, 122, "Three cuts through the same cube", 19, MUTED, "rm")
    log_low, log_high = np.log(low), np.log(high)
    for i, data in enumerate(planes):
        x = 46 + i * 406
        image.paste(field(np.log(data), log_high, (376, 376), "magma", log_low), (x, 164))
        label(draw, x+188, 570, ["XY   /   z", "XZ   /   y", "YZ   /   x"][i]+" = 0.506", 20, WHITE, "mm")
    bar(image, 254, 610, 772, "magma", np.geomspace(low, high, 5))
    return image


def instability(t, data, kh, limits):
    image, draw = canvas("Kelvin–Helmholtz shear" if kh else "Rayleigh–Taylor instability",
                         "", t)
    label(draw, 825, 48, "250 × 250 × 40", 21, MUTED, "mm")
    for i, plane in enumerate(data):
        x = (82 + i*608) if kh else 395
        title = "Transverse velocity" if i else "Gas density"
        palette = "RdBu_r" if i else "viridis"
        lo, hi = limits[i]
        label(draw, x, 119, title, 21, bold=True)
        label(draw, x+490, 119, "z = 0.5125", 18, MUTED, "rm")
        image.paste(field(plane, hi, (490, 490), palette, lo), (x, 145))
        bar(image, x, 648, 490, palette, np.linspace(lo, hi, 5))
    return image


# Movie name, output ID, plane shape and final physical time.
CASES = {
    "noh_corner": ("noh_corner", (144, 144), 2.4),
    "noh_3d": ("noh_3d_64", (64, 64), .6),
    "mhd_blast_3d": ("mhd_blast_3d_80", (3, 80, 80), .2),
    "mhd_rotor_3d": ("mhd_rotor_3d_80", (3, 80, 80), .15),
    "kelvin_helmholtz_3d": ("kelvin_helmholtz_3d_250", (2, 250, 250), 1.5),
    "rayleigh_taylor_3d": ("rayleigh_taylor_3d_250", (1, 250, 250), 5.),
}
RADIATION = {
    "crossing_beams_3d": ("Crossing beams", (256, 64), 6., 64),
    "double_shadow_3d": ("Double shadow", (36, 60), 1.2, 36),
    "emitting_sphere_3d": ("Emitting sphere", (48, 48), 5., 48),
    "point_source_3d": ("Scattering point source", (48, 48), 1., 48),
}


def quartet(folder, name, shape):
    series = [frames(folder, f"{name}_m{k}", shape) for k in range(1, 5)]
    for row in zip(*series, strict=True):
        t = row[0][0]
        if any(abs(stamp-t) > 1.e-12 for stamp, _ in row):
            raise ValueError("Radiation samples do not have matching times")
        yield t, [a for _, a in row]


def radiation(t, data, name, maximum):
    title, shape, _, nz = RADIATION[name]
    ny, nx = shape
    image, draw = canvas(title, f"AstroTiger   /   {nx} × {ny} × {nz}", t)
    power = 5 if name == "point_source_3d" else 2
    scale = "fifth root" if power == 5 else "square root"
    for k, a in enumerate(data):
        if name == "crossing_beams_3d":
            x, y, w, h = 235, 115+126*k, 464, 116
            a = a.T
            label(draw, x-28, y+h/2, f"M{k+1}", 24, anchor="rm", bold=True)
        elif name == "double_shadow_3d":
            x, y, w, h = 178+525*(k%2), 111+232*(k//2), 365, 219
            label(draw, x-19, y+h/2, f"M{k+1}", 24, anchor="rm", bold=True)
        else:
            x, y, w, h = 36+309*k, 213, 280, 280
            label(draw, x+w/2, y-33, f"M{k+1}", 23, anchor="mm", bold=True)
        image.paste(field((a/maximum)**(1/power), 1, (w, h)), (x, y))
    beams = name == "crossing_beams_3d"
    x, y, w = (808, 346, 334) if beams else (290, 620, 700)
    bar(image, x, y, w, "inferno", np.linspace(0, 1, 5)**power*maximum)
    label(draw, x+w/2, y-26, "Radiation energy density", 20, anchor="mm", bold=True)
    label(draw, x+w/2, y+61, scale+" scale", 17, MUTED, "mm")
    return image


def render(folder, out, name):
    if name in RADIATION:
        _, shape, end, _ = RADIATION[name]
        def series():
            return quartet(folder, name, shape)
        maximum = max(float(np.max(a)) for _, a in series())
        if not maximum > 0:
            raise ValueError("No radiation")
        encode(out/(name + "_m1_m4"), series(), lambda t, a: radiation(t, a, name, maximum), end)
        return
    stem, shape, end = CASES[name]
    def series():
        return frames(folder, name, shape)
    if name.startswith("noh"):
        def panel(t, a):
            return noh(t, a, name == "noh_corner")
    else:
        low = np.full(shape[0], np.inf)
        high = -low
        for _, a in series():
            low = np.minimum(low, a.min(axis=(1, 2)))
            high = np.maximum(high, a.max(axis=(1, 2)))
        if name.startswith("mhd"):
            title = "Magnetic rotor" if "rotor" in name else "Magnetized blast"
            if low.min() <= 0:
                raise ValueError("Non-positive pressure")
            def panel(t, a):
                return pressure(t, a, title, low.min(), high.max())
        else:
            kh = name.startswith("kelvin")
            if kh:
                high[1] = max(abs(low[1]), high[1])
                low[1] = -high[1]
            def panel(t, a):
                return instability(t, a, kh, list(zip(low, high)))
    encode(out/stem, series(), panel, end)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("name", choices=[*CASES, *RADIATION], nargs="+")
    args = parser.parse_args()
    for name in args.name:
        render(args.input, args.output, name)
