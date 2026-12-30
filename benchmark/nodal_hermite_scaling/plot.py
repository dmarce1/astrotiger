"""Draw the radius envelopes and surface-protected HLLC comparison with Pillow."""

import argparse
import math
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

import analyze

ROOT = Path(__file__).resolve().parent


def draw_figure(path, rejected, output):
    groups = list(analyze.baseline(ROOT.parent / "results/nodal_hermite_radial.csv.gz"))
    groups.extend(analyze.groups(path))
    runs = analyze.histories(groups)
    failed = {analyze.validate(rows, partial=True): rows for rows in analyze.groups(rejected)}
    scale = 2
    width, height = 1350, 814
    image = Image.new("RGB", (scale*width, scale*height), "white")
    pen = ImageDraw.Draw(image)
    ink, note, grid = "#142D44", "#466278", "#DBE5EC"
    blue, orange = "#08689C", "#BE4A16"
    fonts = {}

    def label(x, y, text, size=18, color=ink, bold=False, anchor="lm"):
        key = size, bold
        if key not in fonts:
            name = "DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf"
            fonts[key] = ImageFont.truetype(name, size*scale)
        pen.text((scale*x, scale*y), text, color, font=fonts[key], anchor=anchor)

    def line(points, color, weight=1):
        pen.line([(scale*x, scale*y) for x, y in points], color, scale*weight, joint="curve")

    label(54, 47, "Radial oscillations over one stellar rotation", 34, ink, True)
    label(54, 89, "Mixed degree-3 projection   /   density limiter on   /   fractional RMS radius amplitude in parts per million", 20, note)
    labels = ["Full HLLC", "Half correction"]
    colors = [blue, orange]
    for j, (name, color) in enumerate(zip(labels, colors)):
        x = 57 + j*249
        line([(x, 137), (x+30, 137)], color, 4)
        label(x+42, 137, name, 19, color, True)
    label(1295, 137, "Both curves keep full HLLC at the surface", 17, note, anchor="rm")
    for column, n in enumerate((8, 12, 16)):
        left = 101 + column*427
        right = left+340
        label((left+right)/2, 193, f"{n}³ DG elements", 22, ink, True, "mm")

        def x(t):
            return left+(right-left)*t

        def y(ppm):
            return 225+273*(3-math.log10(ppm))/3.3

        for tick in (1, 3, 10, 30, 100, 300, 1000):
            line([(left, y(tick)), (right, y(tick))], grid)
            label(left-10, y(tick), str(tick), 16, note, anchor="rm")
        for k in range(5):
            t = k/4
            line([(x(t), 225), (x(t), 498)], grid)
            label(x(t), 521, f"{t:g}", 16, note, anchor="mm")
        label((left+right)/2, 550, "Fraction of a rotation", 17, note, anchor="mm")

        label(left-39, 604, "Interior flux", 16, note)
        label(right-85, 604, "γ / turn", 16, note, anchor="rm")
        label(right+12, 604, "Loss", 16, note, anchor="rm")
        line([(left-39, 622), (right+12, 622)], grid)
        for j, (w, name, color) in enumerate(zip((1., .5), labels, colors)):
            key = (n, "mixed", w, "on", "all" if w == 1 else "interior")
            rows = runs[key]
            report = analyze.measure(rows, "drms")
            pos = 644+j*35
            label(left-39, pos, name, 17, color, True)
            if report["rate"] is None:
                raise ValueError(key, "missing fitted curve")
            label(right-85, pos, f"{report['rate']:.3f}", 17, ink, anchor="rm")
            label(right+12, pos, f"{report['loss']:.2f}%", 17, ink, anchor="rm")
            spans = analyze.spans_for(rows, "drms")[1]
            points = [(x(t), y(1.e6*a)) for t, a in spans]
            if any(not 225 <= yy <= 498 for xx, yy in points):
                raise ValueError(key, "amplitude outside plot")
            line(points, color, 4-j)
            for xx, yy in points:
                r = 5-j
                pen.ellipse(((xx-r)*scale, (yy-r)*scale, (xx+r)*scale, (yy+r)*scale),
                            fill=color, outline="white", width=scale)
        centered = (n, "mixed", 0., "on", "interior")
        if centered in failed:
            status = f"failed at {float(failed[centered][-1]['turns']):.3f} turns"
        else:
            assert analyze.measure(runs[centered], "drms")["rate"] is None
            status = "lost coherent signal"
        label(left-39, 714, "Centered interior", 17, note, True)
        label(right+12, 714, status, 17, note, anchor="rm")
    line([(54, 750), (1295, 750)], grid)
    label(54, 778, "Points show successive half-ranges on a log scale. Loss comes from a one-turn exponential fit. Centered runs have no fit.", 18, note)
    image.resize((width, height), Image.Resampling.LANCZOS).save(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("history", type=Path)
    parser.add_argument("rejected", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    draw_figure(args.history, args.rejected, args.output)
