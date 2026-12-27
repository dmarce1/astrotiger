"""Validate paired jet3 histories and extract reproducible energy diagnostics."""

import argparse
import csv
import math
from pathlib import Path


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def check_trial(trial, archive, projection):
    require(trial["projection"] == projection and int(trial["step"]) == 1, "Wrong trial")
    method = "old" if projection == "old" else "new"
    ref, = [r for r in archive if r["method"] == method and r["kernel"] == "simd"
            and r["reference"] == "auto" and int(r["M"]) == 16]
    require(trial["phase"] == "check" and float(trial["t_dyn"]) == .01, "Wrong test time")
    columns = dict(on_interior="interior", on_active="active", on_limited="limited",
                   on_drho_max="peak_drho", off_drho_max="free_peak_drho",
                   on_mass_err="peak_mass_balance", off_mass_err="free_peak_mass_balance",
                   on_energy_err="peak_energy_balance", off_energy_err="free_peak_energy_balance",
                   on_relative_motion="relative_motion")
    columns.update({f"pair_{k}": k for k in
                    ("kinetic_loss", "thermal_gain", "abs_kinetic_change", "relative_motion_loss",
                     "drho_max", "drho_l1", "dp_l1")})
    columns.update({k: k for k in ("zero", "le_one", "le_eight", "le_64", "max_ulp")})
    for key, source in columns.items():
        require(float(trial[key]) == float(ref[source]), (method, key, trial[key], ref[source]))
    require(math.isclose(float(trial["rejected_mass"]), float(ref["rejected_mass"]), rel_tol=1e-15),
            "Wrong rejected mass")
    print(method, "matched the archived trial")


def inspect(records, method, partial):
    expected = 97
    for index, r in enumerate(records):
        if index:
            require(r["projection"] == method and r["phase"] == "run", method)
            require(int(r["step"]) == index and float(r["t_dyn"]) == index / expected,
                    (method, "unexpected time", index))
        require(r["paired"] == r["trace_valid"] == "1", (method, "unpaired or rescaled", index))
        require(all(math.isfinite(float(v)) for k, v in r.items()
                    if k not in ("projection", "phase")), (method, "not finite", index))
        for s in ("on_", "off_"):
            require(all(int(r[s+k]) == 0 for k in ("retries", "fallbacks", "shortfalls", "cuts"))
                    and int(r[s+"stages"]) == 10, (method, "nonstandard step", index))
        require(int(r["off_limited"]) == 0 and 0 <= int(r["zero"]) <= int(r["on_limited"])
                and int(r["on_limited"]) <= 144 * int(r["on_interior"]) and
                0 <= int(r["le_one"]) <= int(r["le_eight"]) <= int(r["le_64"]) <= int(r["on_limited"]),
                (method, "limiter counts", index))
    rows = records[1:]
    if not partial:
        require(len(rows) == 3 * expected, (method, "incomplete", len(rows)))
    if not rows:
        return
    print(method, "through", rows[-1]["t_dyn"], len(rows), "steps")
    for t in (1, 2, 3):
        if len(rows) >= t * expected:
            r = rows[t * expected - 1]
            print(t, *(f"{float(r[c]):+.6g}" for c in (
                "on_drho_max", "on_kinetic_loss", "off_kinetic_loss", "pair_kinetic_loss",
                "pair_thermal_gain", "pair_drho_l1", "on_relative_motion")))
    print("hits <=1 <=8 <=64", *(sum(int(r[k]) for r in rows) for k in
                                 ("on_limited", "le_one", "le_eight", "le_64")))
    print("withheld", math.fsum(float(r["rejected_mass"]) for r in rows))
    for key in ("on_drho_max", "off_drho_max", "on_mass_err", "on_energy_err", "on_L_err",
                "pair_kinetic_loss", "pair_thermal_gain", "pair_relative_motion_loss",
                "on_relative_motion", "max_ulp"):
        r = max(rows, key=lambda row: abs(float(row[key])))
        print(key, r[key], "step", r["step"])


def plot(rows, output):
    # Optional plotting dependency. All curves are unsmoothed per-step values.
    from PIL import Image, ImageDraw, ImageFont

    scale = 2
    canvas = Image.new("RGB", (1400 * scale, 880 * scale), "white")
    draw = ImageDraw.Draw(canvas)
    ink, soft, grid = "#172D42", "#486075", "#D7E1E7"
    colors = {"old": "#006898", "mixed": "#BE4C1A"}
    font = {}

    def label(x, y, text, size=18, color=ink, bold=False, anchor="lm"):
        key = size, bold
        if key not in font:
            name = "DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf"
            font[key] = ImageFont.truetype(name, size * scale)
        draw.text((round(x * scale), round(y * scale)), text, fill=color, font=font[key],
                  anchor=anchor)

    def line(points, color, width):
        draw.line([(round(x * scale), round(y * scale)) for x, y in points],
                  fill=color, width=round(scale * width), joint="curve")

    label(54, 45, "Rotating star over three dynamical times", 32, bold=True)
    label(54, 90, "16³ elements   /   Degree 3 Hermite   /   HLLC   /   291 steps per trajectory",
          19, soft)
    for x, method, title in ((928, "old", "Previous"), (1124, "mixed", "Mixed filters")):
        line([(x, 55), (x + 36, 55)], colors[method], 4)
        label(x + 47, 55, title, 19, bold=True)
    panels = (
        ("on_drho_max", "Peak density drift", "max |ρ(t) − ρ(0)|"),
        ("on_kinetic_loss", "Total kinetic loss", "[K(0) − K(limited)] / K(0)"),
        ("pair_kinetic_loss", "Kinetic loss from limiting", "[K(bypass) − K(limited)] / K(0)"),
        ("pair_thermal_gain", "Thermal gain from limiting", "[U(limited) − U(bypass)] / K(0)"),
    )
    powers = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
    for p, (col, title, units) in enumerate(panels):
        left, top = 112 + (p % 2) * 680, 211 + (p // 2) * 362
        width, height = 531, 220
        curves = {method: [(0, 0)] + [(float(r["t_dyn"]), float(r[col])) for r in rows
                                      if r["projection"] == method] for method in colors}
        values = [v for curve in curves.values() for t, v in curve]
        magnitude = max(map(abs, values))
        exp = math.floor(math.log10(magnitude)) if magnitude else 0
        factor = 10 ** exp
        lo, hi = min(values) / factor, max(values) / factor
        tick = next(t for t in (.1, .2, .25, .5, 1, 2, 2.5, 5) if (hi - lo) / t <= 5.5)
        a, b = math.floor(lo / tick), math.ceil(hi / tick)
        if a == b:
            b += 1

        def yp(y):
            return top + height * (b - y / tick) / (b - a)

        label(left - 58, top - 62, title, 24, bold=True)
        label(left - 58, top - 27, units + "   ×10" + str(exp).translate(powers), 18, soft)
        for j in range(7):
            x = left + width * j / 6
            line([(x, top), (x, top + height)], grid, 1)
            label(x, top + height + 24, f"{j / 2:g}", 16, soft, anchor="mm")
        for j in range(a, b + 1):
            y = yp(tick * j)
            line([(left, y), (left + width, y)], grid if j else "#8499A7", 1 if j else 1.5)
            label(left - 14, y, f"{tick * j:g}".replace("-", "−"), 15, soft, anchor="rm")
        for method, curve in curves.items():
            line([(left + width * t / 3, yp(v / factor)) for t, v in curve], colors[method], 2.2)
    label(700, 853, "Elapsed dynamical times", 20, ink, anchor="mm")
    canvas.resize((1400, 880), Image.Resampling.LANCZOS).save(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("old", type=Path, help="Previous projection or the combined CSV")
    parser.add_argument("mixed", type=Path, nargs="?", help="Omit for the combined CSV")
    parser.add_argument("--partial", action="store_true")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    archive = read(args.archive)
    output = []
    combined = None if args.mixed else read(args.old)
    if combined is not None:
        require(all(r["projection"] in ("old", "mixed") for r in combined), "Unknown projection")
    for method in ("old", "mixed"):
        records = (read(getattr(args, method)) if combined is None else
                   [r for r in combined if r["projection"] == method])
        require(records, "Missing trial for " + method)
        check_trial(records[0], archive, method)
        inspect(records, method, args.partial)
        output.extend(records)
    if args.plot:
        require(not args.partial, "Only complete histories may be plotted")
        plot([r for r in output if r["phase"] == "run"], args.plot)
    if args.output:
        require(not args.partial, "Only complete histories may be published")
        with args.output.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, lineterminator="\n", fieldnames=output[0])
            writer.writeheader()
            writer.writerows(output)


if __name__ == "__main__":
    main()
