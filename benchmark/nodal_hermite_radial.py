"""Check the two paired MrCharlie radial histories and measure the breathing oscillation."""

import argparse
import csv
import gzip
import io
import math
from pathlib import Path


PERIOD = math.tau / .09
TDYN = {"old": 4.1341828522901389, "mixed": 4.1341827227923194}
EPS = .001


def require(condition, *message):
    if not condition:
        raise ValueError(*message)


def read(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as f:
        return list(csv.DictReader(f))


def validate(rows, method, partial):
    tdyn = TDYN[method]
    dt = tdyn / 97
    steps = math.ceil(PERIOD / dt)
    require(0 < len(rows) <= steps + 1 and (partial or len(rows) == steps + 1),
            method, "incomplete history", len(rows))
    for i, r in enumerate(rows):
        require(r["projection"] == method and int(r["step"]) == i, method, i, "step")
        require(all(math.isfinite(float(v)) for k, v in r.items() if k != "projection"),
                method, i, "nonfinite")
        time = min(PERIOD, i * dt)
        require(float(r["time"]) == time and float(r["t_dyn"]) == time / tdyn
                and float(r["turns"]) == time / PERIOD and float(r["amplitude"]) == EPS,
                method, i, "incorrect time or kick")
        require(r["off_limited"] == "0", method, i, "limiter in bypass")
        for p in ("on_", "off_"):
            def value(k):
                return float(r[p+k])

            stages = int(r[p+"stages"])
            retries = int(r[p+"retries"])
            require(stages == (10 * (1 + retries) if i else 0), method, i, p, "stages")
            require(0 <= int(r[p+"limited"]) <= 144 * int(r[p+"interior"]),
                    method, i, p, "hit count")
            # Cauchy-Schwarz applied to the instantaneous radial momentum.
            q = (1 - value("escaped") + value("mass_err")) * (1 + value("drms"))**2
            require(value("radial_ke") >= 0 and
                    value("dilation")**2 <= q * value("radial_ke") + 1.e-12,
                    method, i, p, "radial kinetic energy")
        if i == 0:
            for k in r:
                if k.startswith("on_"):
                    require(r[k] == r["off_"+k[3:]], method, "different initial pair", k)
            for k in ("dilation", "radial_ke"):
                require(abs(float(r["on_"+k]) - 1) < 1.e-11, method, "kick normalization", k)
            for k in ("drms", "center", "dIz", "dLz", "mass_err", "energy_err", "L_err"):
                require(float(r["on_"+k]) == 0, method, "initial offset", k)


def archive(path, records):
    with path.open("wb") as out, gzip.GzipFile(filename="", fileobj=out, mode="wb",
                                                mtime=0) as raw, io.TextIOWrapper(raw) as f:
        writer = csv.DictWriter(f, fieldnames=list(records["old"][0]), lineterminator="\n")
        writer.writeheader()
        for rows in records.values():
            writer.writerows(rows)


def peak(t, y, k):
    """Fit a local parabola, allowing the shorter interval at the last step."""
    left, right = t[k] - t[k-1], t[k+1] - t[k]
    a = (y[k] - y[k-1]) / left
    b = (y[k+1] - y[k]) / right
    curvature = (b-a) / (left+right)
    if curvature * y[k] >= 0:
        return t[k], y[k]
    slope = a + left * curvature
    shift = -.5 * slope / curvature
    if not -left <= shift <= right:
        return t[k], y[k]
    return t[k]+shift, y[k]+.5*slope*shift


def extrema(t, y, refine=True):
    """Largest interior excursion between consecutive changes of sign."""
    i = 0
    peaks = []
    for j in range(1, len(t)+1):
        if j < len(t) and (y[j] > 0) == (y[i] > 0):
            continue
        k = max(range(i, j), key=lambda n: abs(y[n]))
        # A maximum at either data endpoint is unbracketed.
        if 0 < k < len(t)-1 and abs(y[k]) > 0:
            peaks.append(peak(t, y, k) if refine else (t[k], y[k]))
        i = j
    return peaks


def amplitudes(peaks):
    return [(.5 * (t1+t2), .5 * abs(y2-y1))
            for (t1, y1), (t2, y2) in zip(peaks, peaks[1:]) if y1 * y2 < 0]


def log_slope(points):
    """Natural log amplitude per unit time. Adjacent ranges share one peak."""
    mean = math.fsum(t for t, _ in points) / len(points)
    return (math.fsum((t-mean) * math.log(a) for t, a in points)
            / math.fsum((t-mean)**2 for t, _ in points))


def envelope(rows, p, k, refine=True):
    t = [float(r["t_dyn"]) for r in rows]
    y = [float(r[p+k]) for r in rows]
    peaks = extrema(t, y, refine)
    return peaks, amplitudes(peaks)


def compare(rows, k):
    # Use the ratio on the same sequence of half cycles. A missing peak
    # or a phase reversal makes this comparison ambiguous.
    pon, on = envelope(rows, "on_", k)
    poff, off = envelope(rows, "off_", k)
    if len(on) < 2 or len(pon) != len(poff) or any(
            a*b <= 0 for (_, a), (_, b) in zip(pon, poff)):
        return []
    return [(.5*(t0+t1), a/b) for (t0, a), (t1, b) in zip(on, off)]


def summary(method, rows):
    print(method, len(rows)-1, "steps", rows[-1]["turns"], "turns")
    length = PERIOD / TDYN[method]
    for p in ("on_", "off_"):
        def series(k):
            return [float(r[p+k]) for r in rows]

        print("limiter", p[:-1])
        for k in ("stages", "limited", "interior", "cuts", "shortfalls", "fallbacks",
                  "retries", "speed_caps", "redistributions"):
            print(k, sum(int(r[p+k]) for r in rows))
        for k in ("mass_err", "energy_err", "L_err", "escaped", "external", "dLz",
                  "radial_ke", "dilation", "drms", "center"):
            y = series(k)
            print(k, "max_abs", max(map(abs, y)), "end", y[-1])
        for k in ("dilation", "drms", "center"):
            peaks, spans = envelope(rows, p, k)
            print(k, "peaks", " ".join(f"{x:.4f}/{y:.8g}" for x, y in peaks))
            if len(spans) >= 2:
                slope = log_slope(spans)
                print(k, "amplitudes", " ".join(f"{x:.4f}/{y:.8g}" for x, y in spans))
                print(k, "last/first", spans[-1][1] / spans[0][1], "log slope", slope,
                      "per turn factor", math.exp(slope * length))
                raw = envelope(rows, p, k, refine=False)[1]
                if k == "dilation":
                    for x, d in envelope(rows, p, k, refine=False)[0]:
                        row = min(rows, key=lambda r: abs(float(r["t_dyn"])-x))
                        q = (1-float(row[p+"escaped"])) * (1+float(row[p+"drms"]))**2
                        print(k, "sampled", x, "coherent", d*d/q,
                              "all radial", float(row[p+"radial_ke"]))
                print(k, "raw last/first", raw[-1][1] / raw[0][1],
                      "raw per turn factor", math.exp(log_slope(raw)*length))
    for k in ("drms", "dilation", "center"):
        pairs = compare(rows, k)
        if pairs:
            print(k, "limited/bypass ratios", " ".join(f"{a:.10g}" for _, a in pairs))
            print(k, "limiter relative change over spans", pairs[-1][1] / pairs[0][1] - 1,
                  "per turn", math.expm1(log_slope(pairs)*length))
        print(k, "peak absolute pair difference", max(
            abs(float(r["on_"+k]) - float(r["off_"+k])) for r in rows))


def plot(records, output):
    """Render the complete four-run comparison with optional Pillow."""
    from PIL import Image, ImageDraw, ImageFont

    scale = 2
    width, height = 1320, 1090
    image = Image.new("RGB", (scale*width, scale*height), "white")
    draw = ImageDraw.Draw(image)
    ink, note, grid = "#142D44", "#466278", "#DBE5EC"
    blue, orange, green = "#08689C", "#BE4A16", "#007A65"
    fonts = {}

    def label(x, y, text, size=18, color=ink, bold=False, anchor="lm"):
        key = size, bold
        if key not in fonts:
            name = "DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf"
            fonts[key] = ImageFont.truetype(name, size*scale)
        draw.text((scale*x, scale*y), text, color, font=fonts[key], anchor=anchor)

    def line(points, color, weight=1):
        draw.line([(scale*x, scale*y) for x, y in points], color, scale*weight, joint="curve")

    def key(x, y, text, color):
        line([(x, y), (x+26, y)], color, 3)
        label(x+36, y, text, color=color)

    def panel(y0, title, limits, ticks):
        left, right, top, bottom = 100, width-50, y0+38, y0+245
        label(48, y0, title, 22, bold=True)

        def x(t):
            return left+(right-left)*t

        def y(v):
            return bottom-(bottom-top)*(v-limits[0])/(limits[1]-limits[0])

        for tick in ticks:
            line([(left, y(tick)), (right, y(tick))], note if tick == 0 else grid)
            label(left-14, y(tick), f"{tick:g}", 17, note, anchor="rm")
        for turn in range(6):
            xpos = x(turn/5)
            line([(xpos, top), (xpos, bottom)], grid)
            label(xpos, bottom+20, f"{turn/5:.1f}", 17, note, anchor="mm")

        def trace(points, color, radius=0):
            coords = [(x(t), y(v)) for t, v in points]
            line(coords, color, 3)
            if radius:
                for a, b in coords:
                    draw.ellipse(((a-radius)*scale, (b-radius)*scale,
                                  (a+radius)*scale, (b+radius)*scale), fill=color)
        return trace

    label(48, 44, "Radial pulsations over one rotation", 34, bold=True)
    label(48, 85, "MrCharlie    /    16³ cubic DG elements    /    Hermite degree 3    /    "
          "0.1% radial velocity kick", 19, note)
    trace = panel(140, "Radial motion relative to the kick", (-1.04, 1.04), [-1, -.5, 0, .5, 1])
    label(width-50, 140, "All four trajectories overlap at this scale", 18, note, anchor="rm")
    for rows in records.values():
        for p in ("on_", "off_"):
            trace([(float(r["turns"]), float(r[p+"dilation"])) for r in rows], blue)

    trace = panel(448, "Amplitude remaining  (%)", (55, 104), [60, 70, 80, 90, 100])
    key(655, 448, "RMS radius", blue)
    key(855, 448, "Radial motion", orange)
    key(1070, 448, "Central density", green)
    for k, color in (("center", green), ("dilation", orange), ("drms", blue)):
        for method, rows in records.items():
            for p in ("on_", "off_"):
                _, spans = envelope(rows, p, k)
                trace([(t*TDYN[method]/PERIOD, 100*a/spans[0][1]) for t, a in spans], color, 4)

    def fractions(a, b):
        require(len(a) == len(b) and len(a) > 1, "unpaired radius amplitudes")
        return [((x+y)/2, 1.e6*(v/w-1)) for (x, v), (y, w) in zip(a, b)]

    def radii(method, prefix):
        return [(t*TDYN[method]/PERIOD, a)
                for t, a in envelope(records[method], prefix, "drms")[1]]

    old = fractions(radii("old", "on_"), radii("old", "off_"))
    mixed = fractions(radii("mixed", "on_"), radii("mixed", "off_"))
    filters = fractions(radii("mixed", "off_"), radii("old", "off_"))
    extent = max(abs(a) for _, a in old+mixed+filters)
    step = max(10, 10*math.ceil(extent/20))
    trace = panel(755, "Radius amplitude difference  (ppm)", (-2.2*step, 2.2*step),
                  [n*step for n in range(-2, 3)])
    key(558, 755, "Limiter · previous", blue)
    key(790, 755, "Limiter · mixed", orange)
    key(1002, 755, "Projection · bypass", green)
    trace(old, blue, 7)
    trace(mixed, orange, 4)
    trace(filters, green, 4)
    label(685, 1060, "Fraction of one rotation", 20, bold=True, anchor="mm")
    image.resize((width, height), Image.Resampling.LANCZOS).save(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("old", type=Path, help="Previous projection or combined archive")
    parser.add_argument("mixed", nargs="?", type=Path)
    parser.add_argument("--partial", action="store_true")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--plot", type=Path, help="Draw all four histories with Pillow")
    args = parser.parse_args()
    first = read(args.old)
    if args.mixed:
        records = {"old": first, "mixed": read(args.mixed)}
    else:
        require(all(r["projection"] in TDYN for r in first), "unknown projection")
        records = {k: [r for r in first if r["projection"] == k] for k in TDYN}
    for method, rows in records.items():
        validate(rows, method, args.partial)
        summary(method, rows)
    if args.plot:
        require(not args.partial, "plot requires a complete turn")
        plot(records, args.plot)
    if args.output:
        require(not args.partial, "only complete runs can be archived")
        archive(args.output, records)


if __name__ == "__main__":
    main()
