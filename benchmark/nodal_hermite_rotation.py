"""Check the paired rotation runs against the archived three-dynamical-time histories."""

import argparse
import csv
import gzip
import io
import math
from pathlib import Path


PERIOD = math.tau / .09
TDYN = {"old": 4.1341828522901389, "mixed": 4.1341827227923194}


def read(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as f:
        return list(csv.DictReader(f))


def require(ok, *context):
    if not ok:
        raise ValueError(context)


def validate(rows, method, archive, partial):
    tdyn = TDYN[method]
    dt = tdyn / 97
    steps = math.ceil(PERIOD / dt)
    require(0 < len(rows) <= steps + 1 and (partial or len(rows) == steps + 1),
            method, "wrong number of records", len(rows))
    require(len(archive) == 292, method, "incomplete reference")
    for i, r in enumerate(rows):
        require(r["projection"] == method and r["phase"] == ("run" if i else "check")
                and int(r["step"]) == max(1, i), method, i, "unexpected row")
        if i < len(archive):
            for key, value in archive[i].items():
                require(r[key] == value, method, i, key, r[key], value)
        require(r["paired"] == r["trace_valid"] == "1", method, i, "invalid pair")
        require(all(math.isfinite(float(v)) for k, v in r.items()
                    if k not in ("projection", "phase")), method, i, "nonfinite value")
        t = min(i * dt, PERIOD) if i else .01 * tdyn
        require(float(r["time"]) == t and float(r["turns"]) == t / PERIOD and
                math.isclose(float(r["t_dyn"]), t / tdyn, rel_tol=1.e-15),
                method, i, "incorrect time")
        for p in ("on_", "off_"):
            require(r[p+"stages"] == "10" and
                    all(r[p+k] == "0" for k in ("cuts", "shortfalls", "fallbacks", "retries")),
                    method, i, p, "nonstandard step")
            l, inertia, spin = (float(r[p+k]) for k in ("dLz", "dIz", "dOmega"))
            require(math.isclose(spin, (l - inertia) / (1 + inertia),
                                 rel_tol=1.e-12, abs_tol=1.e-26), method, i, p, "spin")
        hits = int(r["on_limited"])
        require(r["off_limited"] == "0" and 0 <= int(r["zero"]) <= hits and
                0 <= int(r["le_one"]) <= int(r["le_eight"]) <= int(r["le_64"])
                <= hits <= 144 * int(r["on_interior"]), method, i, "invalid face count")
        for key in ("kinetic_loss", "thermal_gain"):
            on, off, pair = (float(r[p+key]) for p in ("on_", "off_", "pair_"))
            require(abs(on - off - pair) <= 1.e-22 + 1.e-12 * (abs(on) + abs(off)),
                    method, i, key, "inconsistent paired difference")
    print(method, len(rows)-1, "steps,", min(len(archive), len(rows)), "exact reference rows")


def summary(rows):
    def series(k):
        return [float(r[k]) for r in rows]

    turns = series("turns")
    # An unweighted least-squares slope describes one correlated trajectory.
    # No independent-sample significance or extrapolation is implied.
    center = math.fsum(turns) / len(turns)
    weights = [t - center for t in turns]
    denom = math.fsum(x*x for x in weights)
    print("quantity,minimum,maximum,endpoint,slope_per_turn")
    for p in ("on_", "off_", "pair_"):
        keys = ["kinetic_loss", "thermal_gain", "drho_max", "drho_l1", "dp_l1"]
        if p != "pair_":
            keys += ["dLz", "dIz", "dOmega", "dOmega_inner", "dOmega_outer", "relative_motion",
                     "gravity_change", "mass_err", "energy_err", "L_err", "escaped_Lz",
                     "escaped_energy"]
        else:
            keys += ["abs_kinetic_change", "relative_motion_loss"]
        for k in keys:
            y = series(p+k)
            slope = math.fsum(a*b for a, b in zip(weights, y)) / denom if denom else 0.
            print(p+k, *(f"{v:.8g}" for v in (min(y), max(y), y[-1], slope)), sep=",")
    print("eligible,hits,le_one,le_eight,le_64,max_ulp,gross_mass_fraction")
    print(144 * sum(int(r["on_interior"]) for r in rows),
          *(sum(int(r[k]) for r in rows) for k in ("on_limited", "le_one", "le_eight", "le_64")),
          max(series("max_ulp")), math.fsum(series("rejected_mass")), sep=",")
    print("turns,on_kinetic_loss,off_kinetic_loss,pair_kinetic_loss,pair_thermal_gain,on_dOmega,off_dOmega")
    for q in range(1, 5):
        if turns[-1] >= q / 4:
            i = min(range(len(turns)), key=lambda j: abs(turns[j] - q / 4))
            print(*(f"{float(rows[i][k]):.8g}" for k in (
                "turns", "on_kinetic_loss", "off_kinetic_loss", "pair_kinetic_loss",
                "pair_thermal_gain", "on_dOmega", "off_dOmega")), sep=",")


def trends(rows):
    """Separate changes in rotation from mass redistribution about the spin axis."""
    # For rigid initial rotation, K = K_rel + Omega0 Lz - Omega0^2 Iz / 2.
    # All energy differences here use K0 as the common denominator.
    print("limiter,max_kinematic_residual,max_balance_error,max_rms_motion_ratio")
    for p in ("on_", "off_"):
        def value(r, name):
            return float(r[p + name])

        residual = [math.fsum((value(r, "kinetic_loss"), 2 * value(r, "dLz"),
                               -value(r, "dIz"), value(r, "relative_motion"))) for r in rows]
        balance = [math.fsum((value(r, "thermal_gain"), -value(r, "kinetic_loss"),
                              value(r, "gravity_change"), value(r, "escaped_energy")))
                   for r in rows]
        print(p[:-1], max(map(abs, residual)), max(map(abs, balance)),
              math.sqrt(max(value(r, "relative_motion") for r in rows)), sep=",")
    print("quantity,sign_changes,first_quarter_mean,second_mean,third_mean,fourth_mean")
    for key in ("on_kinetic_loss", "off_kinetic_loss", "pair_kinetic_loss", "pair_thermal_gain",
                "on_dOmega", "off_dOmega", "pair_dOmega"):
        def sample(r):
            if key == "pair_dOmega":
                return float(r["on_dOmega"]) - float(r["off_dOmega"])
            return float(r[key])

        y = [sample(r) for r in rows]
        nonzero = [a for a in y if a]
        changes = sum((x > 0) != (y > 0) for x, y in zip(nonzero, nonzero[1:]))
        means = []
        for j in range(4):
            q = [v for v, r in zip(y, rows) if j < 4 * float(r["turns"]) <= j + 1]
            if q:
                means.append(math.fsum(q) / len(q))
        print(key, changes, *(f"{v:.8g}" for v in means), sep=",")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("previous", type=Path, help="Three-dynamical-time reference CSV")
    parser.add_argument("old", type=Path, help="Old projection or combined rotation history")
    parser.add_argument("mixed", nargs="?", type=Path, help="Omit for the combined history")
    parser.add_argument("--partial", action="store_true")
    parser.add_argument("--output", type=Path, help="Write a combined gzip-compressed CSV")
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    archive = read(args.previous)
    first = read(args.old)
    if args.mixed:
        data = {"old": first, "mixed": read(args.mixed)}
    else:
        require(all(r["projection"] in TDYN for r in first), "Unknown projection")
        data = {k: [r for r in first if r["projection"] == k] for k in TDYN}
    for method, records in data.items():
        validate(records, method, [r for r in archive if r["projection"] == method], args.partial)
        if len(records) > 1:
            summary(records[1:])
            trends(records[1:])
    if args.output or args.plot:
        require(not args.partial, "Only complete runs may be published")
    if args.output:
        with args.output.open("wb") as out, gzip.GzipFile(filename="", fileobj=out, mode="wb",
                           mtime=0) as raw, io.TextIOWrapper(raw, newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(first[0]), lineterminator="\n")
            writer.writeheader()
            for records in data.values():
                writer.writerows(records)
    if args.plot:
        plot({k: rows[1:] for k, rows in data.items()}, args.plot)


def plot(rows, output):
    """Each panel uses one scale for both projections."""
    from PIL import Image, ImageDraw, ImageFont

    scale = 2
    canvas = Image.new("RGB", (1460 * scale, 1224 * scale), "white")
    draw = ImageDraw.Draw(canvas)
    ink, soft, grid = "#142C45", "#465D72", "#D6E0E8"
    colors = {"old": "#096994", "mixed": "#BB4C13"}
    fonts = {}

    def label(x, y, text, size=18, color=ink, bold=False, anchor="lm"):
        key = size, bold
        if key not in fonts:
            name = "DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf"
            fonts[key] = ImageFont.truetype(name, size * scale)
        draw.text((round(x * scale), round(y * scale)), text, fill=color, font=fonts[key],
                  anchor=anchor)

    def line(points, color, width):
        draw.line([(round(x * scale), round(y * scale)) for x, y in points],
                  fill=color, width=round(scale * width), joint="curve")

    label(60, 48, "One full rotation of the recovered star", 32, bold=True)
    label(60, 92, "16³ elements   /   Degree 3 Hermite   /   1,639 steps   /   16.89 dynamical times",
          19, soft)
    for x, method, title in ((960, "old", "Previous"), (1160, "mixed", "Mixed filters")):
        line([(x, 58), (x + 36, 58)], colors[method], 4)
        label(x + 47, 58, title, 19, bold=True)
    panels = (
        ("kinetic_loss", "Kinetic energy loss", "[K(0) − K(t)] / K(0)"),
        ("dOmega", "Change in rotation rate", "[Ω(t) − Ω(0)] / Ω(0)"),
        ("pair_kinetic_loss", "Kinetic loss from limiting", "[K(bypass) − K(limited)] / K(0)"),
        ("pair_thermal_gain", "Thermal gain from limiting", "[U(limited) − U(bypass)] / K(0)"),
    )
    powers = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
    for p, (col, title, units) in enumerate(panels):
        curves = {}
        keys = [col] if p >= 2 else ["on_" + col, "off_" + col]
        for key in keys:
            for method in colors:
                curves[key, method] = [(0., 0.)] + [
                    (float(r["turns"]), float(r[key])) for r in rows[method]]
        values = [v for points in curves.values() for _, v in points]
        magnitude = max(map(abs, values))
        exp = math.floor(math.log10(magnitude)) if magnitude else 0
        factor = 10 ** exp
        lo, hi = min(values) / factor, max(values) / factor
        tick = next(t for t in (.1, .2, .25, .5, 1, 2, 2.5, 5) if (hi - lo) / t <= 5.5)
        low, high = math.floor(lo / tick), math.ceil(hi / tick)
        if low == high:
            high += 1
        for j, key in enumerate(keys):
            left, top = 120 + 712 * (j if p < 2 else p - 2), 209 + 350 * min(p, 2)
            width, height = 550, 210
            suffix = (" with limiter" if j == 0 else " with bypass") if p < 2 else ""
            label(left - 60, top - 62, title + suffix, 23, bold=True)
            label(left - 60, top - 28, units + "   ×10" + str(exp).translate(powers), 18, soft)

            def yp(y):
                return top + height * (high - y / tick) / (high - low)

            for q in range(5):
                x = left + q * width / 4
                line([(x, top), (x, top + height)], grid, 1)
                label(x, top + height + 24, f"{q / 4:g}", 16, soft, anchor="mm")
            for q in range(low, high + 1):
                y = yp(q * tick)
                line([(left, y), (left + width, y)], grid if q else "#829BAC", 1 if q else 1.5)
                label(left - 14, y, f"{q * tick:g}".replace("-", "−"), 15, soft, anchor="rm")
            for method in colors:
                line([(left + t * width, yp(v / factor)) for t, v in curves[key, method]],
                     colors[method], 2.2)
    label(730, 1188, "Fraction of the initial rotation period", 20, anchor="mm")
    canvas.resize((1460, 1224), Image.Resampling.LANCZOS).save(output)


if __name__ == "__main__":
    main()
