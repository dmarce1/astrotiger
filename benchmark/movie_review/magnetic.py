"""Add directed magnetic field lines to the ten MHD review pairs."""
import argparse
import ctypes
import json
from pathlib import Path
import sys

import numpy as np
from PIL import Image, ImageDraw

import adaptive
from mesh_movies import encode, geometry, key, layers
from slices import MINT, label, pressure
from wavefronts import reversal

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from volume_movies import CASES, layout

UNIFORM = {
    "mhd_rotor_3d": 37, "mhd_blast_3d": 57, "orszag_tang_3d": 33,
    "mhd_rotor_3d_80": 91, "mhd_blast_3d_80": 91, "current_sheet_3d": 145,
}
PLANAR = ("mhd_blast_amr", "mhd_rotor_amr", "orszag_tang_amr", "current_sheet_amr")
CUE = ("Arrows follow the magnetic field in the displayed plane at each instant. "
       "Line spacing is for visibility. Weak projections can leave gaps.")


class Tracer:
    def __init__(self, library):
        fn = ctypes.CDLL(str(library.resolve())).trace_magnetic
        buf = np.ctypeslib.ndpointer(dtype=np.float32, ndim=2, flags="C_CONTIGUOUS")
        fn.argtypes = [ctypes.c_int, buf, buf, ctypes.c_double, buf, ctypes.c_int]
        fn.restype = ctypes.c_int
        self.fn = fn
        self.points = np.empty((32768, 3), dtype="f4")

    def trace(self, bx, by, threshold):
        n = len(bx)
        if (bx.shape != (n, n) or by.shape != bx.shape or
                not np.isfinite(bx).all() or not np.isfinite(by).all()):
            raise ValueError("Invalid magnetic plane")
        count = self.fn(n, bx, by, threshold, self.points, len(self.points))
        if count < 0:
            raise ValueError("Field-line buffer exhausted")
        if not count:
            return []
        pos = self.points[:count]
        return np.split(pos[:, 1:], np.flatnonzero(np.diff(pos[:, 0]))+1)

    def overlay(self, bx, by, side, threshold=.002):
        paths = self.trace(bx, by, threshold)
        size = 2*side
        layer = Image.new("RGBA", (size, size))
        pen = ImageDraw.Draw(layer)
        for line in paths:
            coords = line * (size, -size) + (0, size)
            # A dark keyline on light gas, a bright cyan stroke on dark gas.
            pen.line(coords.ravel().tolist(), (3, 14, 31, 187), 6)
            pen.line(coords.ravel().tolist(), (158, 252, 245, 246), 3)
            stride = max(1, round(len(line)*min(1/160, .4/len(bx))/.42))
            for j in range(stride):
                k = int((j+.5)*len(line)/stride)
                u, v = coords[k+2]-coords[k-2]
                norm = np.hypot(u, v)
                if norm < 1:
                    continue
                f = np.array([u, v])/norm
                s = np.array([-f[1], f[0]])
                for scale, color in ((1.32, (4, 13, 32, 235)), (1., (173, 255, 248, 255))):
                    tip = coords[k]+scale*10*f
                    tail = coords[k]-scale*8*f
                    wing = scale*7*s
                    pen.polygon([tuple(tip), tuple(tail+wing), tuple(tail-wing)], color)
        return layer.resize((side, side), Image.Resampling.LANCZOS)


def recording(folder, case, n, count):
    sheet = case == "current_sheet_3d"
    fields = 4 if sheet else 9
    path = folder/f"{case}.{n}.bin"
    values = np.memmap(path, mode="r", dtype=[("header", "<f8", (3,)), ("data", "<f4", (fields, n, n))])
    times = values["header"][:, 0]
    if (len(values) != count or times[0] != 0 or times[-1] != (10. if sheet else CASES[case][2])
            or not np.all(np.diff(times) > 0) or not np.isfinite(values["header"]).all()):
        raise ValueError(f"Unexpected recorded times for {case}, N{n}")
    if sheet:
        np.testing.assert_allclose(times, np.arange(count)*10/(count-1), rtol=0, atol=1.e-14)
        angles = np.pi/6*np.sin(np.pi*times/10)**2
        np.testing.assert_allclose(values["header"][:, 2], angles, rtol=0, atol=1.e-14)
    for frame in values["data"]:
        if not np.isfinite(frame).all() or (not sheet and np.min(frame[:3]) <= 0):
            raise ValueError(f"Invalid recorded values in {case}")
    return values


def uniform(folder, name, output, trace):
    sheet = name == "current_sheet_3d"
    count = UNIFORM[name]
    case = name.removesuffix("_80")
    fine = name != case
    width = 80 if fine else 40
    boxes = geometry(name)
    fps = "12" if fine or sheet else "9"
    if sheet:
        records = [recording(folder, case, n, count) for n in (32, 64)]
    else:
        values = recording(folder, case, width, count)
        planes = values["data"][:, :3]
        lo, hi = planes.min().item(), planes.max().item()
        if not fine:
            canvas, update = layout(case, (width,)*3, lo, hi)

    def frames():
        history = ([], [])
        for i in range(count):
            if sheet:
                rows = [(*r[i]["header"], r[i]["data"]) for r in records]
                image = reversal(rows, history)
                label(ImageDraw.Draw(image), 640, 694, "→  In-plane B", 17, MINT, "mm", True)
            else:
                t = values[i]["header"][0]
                if fine:
                    image = pressure(t, planes[i], CASES[case][0], lo, hi)
                    label(ImageDraw.Draw(image), 48, 629, "→  In-plane B", 19, MINT, bold=True)
                else:
                    update(t, CASES[case][2], planes[i])
                    canvas.draw()
                    image = Image.fromarray(np.asarray(canvas.buffer_rgba())[:, :, :3])
                    label(ImageDraw.Draw(image), 79, 664, "→  In-plane B", 20, MINT, bold=True)
            yield image

    def directed(grid):
        stream = frames()
        if grid:
            w, h = (1280, 720) if fine or sheet else (1440, 720)
            stream = layers(folder, name, w, h, count, stream)
        for i, image in enumerate(stream):
            for k, (x, y, side, _, _, _) in enumerate(boxes):
                b = records[k][i]["data"][2:] if sheet else values[i]["data"][3+2*k:5+2*k]
                layer = trace.overlay(*b, round(side), threshold=.002 if sheet else .0006)
                image.paste(layer, (round(x), round(y)), layer)
            yield image

    for grid, sub in ((False, "movies"), (True, "mesh")):
        encode(output/sub/(name+".mp4"), directed(grid), fps, count)


def planar(folder, name, output, trace):
    def magnetic(row, by):
        frame = row["frame"]
        path = folder/f"{name}.{frame}.xy.bin.bx"
        with path.open("rb") as f:
            t, = np.fromfile(f, dtype="<f8", count=1)
            bx = np.fromfile(f, dtype="<f4").reshape(by.shape)
        if t != float(row["time"]):
            raise ValueError(f"Field and grid are out of sync in {path}")
        return trace.overlay(bx, by, adaptive.SIDE)

    info = adaptive.render(folder, name, output/"movies", output/"mesh", magnetic)
    info["cue"] += " " + CUE
    (output/"mesh"/(name+".json")).write_text(json.dumps(info, ensure_ascii=False, allow_nan=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("recordings", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("library", type=Path)
    parser.add_argument("names", nargs="+", choices=(*UNIFORM, *PLANAR))
    args = parser.parse_args()
    trace = Tracer(args.library)
    for name in args.names:
        print("Tracing", name, flush=True)
        if name in PLANAR:
            planar(args.recordings/name, name, args.output, trace)
        else:
            uniform(args.recordings, name, args.output, trace)
            note = "Fixed grid   ·   " + key(name, geometry(name)) + ". " + CUE
            (args.output/"mesh"/(name+".json")).write_text(
                json.dumps(dict(meshNote=note), ensure_ascii=False))
