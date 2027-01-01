"""Pair checked BSk24 evolutions with an identical cut showing solver cells."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from PIL import Image, ImageDraw

from history import RISO, Run
from stellar_units import KM, MS, PRESSURE, UNIT

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from compact_planes import mesh, palette, pixels, ramp
from mesh_movies import encode
from slices import GOLD, MINT, MUTED, WHITE, label

INK = "#080e1b"
GRID = "#293449"
ID = ["bsk24_1_tov", "bsk24_2_head_on", "bsk24_3_orbit"]
TITLES = ["A star in balance", "Head-on collision", "Orbital merger"]
DENSITY = palette(["060d1b", "0f1f3f", "192e59", "184781", "116384",
                   "158696", "41aa9d", "99cda6", "ffdc81", "fff6dc"])
THERMAL = palette(["080f21", "2f205a", "692788", "b63e76", "eb6854", "ffb951", "fff5cd"])
DELTA = palette(["5cf8e1", "0c86b4", "194581", "0a1228", "78395a", "f18150", "ffefb4"])
# Expand the low-density envelope while keeping both bars linear in physical units.
SQRT = np.rint(np.sqrt(np.arange(1024)*1023)).astype(int)
DENSITY, THERMAL = DENSITY[SQRT], THERMAL[SQRT]


# The original 48-cell half-grid film ends at this coordinate time.
ORIGINAL_MS = 960 * .60 * .32 * MS
EXTENDED = "bsk24_4_remnant"


def compression(im, run, j):
    d = ImageDraw.Draw(im)
    label(d, 894, 593, "Peak rest density", 26, WHITE, bold=True)
    label(d, 1546, 593, "10¹⁴ g/cm³", 23, MUTED, "rm")
    y = run.peak*UNIT
    low, high = np.floor(y.min()), np.ceil(y.max())
    if high <= low:
        high = low+1
    for k in range(3):
        v = low+(high-low)*k/2
        row = 787-70*k
        d.line((957, row, 1545, row), GRID, 2)
        label(d, 945, row, f"{v:g}", 20, MUTED, "rm")
    x = 957+588*run.ms/run.ms[-1]
    yt = 787-140*(y-low)/(high-low)
    mark = 957+588*ORIGINAL_MS/run.ms[-1]
    for row in range(640, 796, 12):
        d.line((mark, row, mark, row+6), GOLD, 2)
    points = list(zip(x, yt))
    d.line(points, "#52617b", 2)
    d.line(points[:j+1], MINT, 4, joint="curve")
    d.line((x[j], 638, x[j], 799), WHITE)
    d.ellipse((x[j]-6, yt[j]-6, x[j]+6, yt[j]+6), MINT)
    label(d, 957, 828, "0", 21, MUTED)
    label(d, 1545, 828, f"{run.ms[-1]:.3f} ms", 21, MUTED, "rm")
    label(d, min(1300, mark), 828, f"Original end  {ORIGINAL_MS:.4f} ms", 19, GOLD, "mm")


def graph(im, run, j, central=False):
    d = ImageDraw.Draw(im)
    if run.case:
        y = run.center / run.peak * 100
        title = "Density at the midpoint"
        value = f"{y[j]:.1f}% of peak"
        scale = 100
        origin = 787
    else:
        values = run.center if central else run.peak
        y = (values/values[0]-1)*100
        title = "Central density drift" if central else "Peak density drift"
        value = f"{y[j]:+.2f}%"
        scale = max(.1, np.ceil(np.max(abs(y))*10)/10)
        origin = 717
    label(d, 894, 593, title, 26, WHITE, bold=True)
    label(d, 1546, 593, value, 23, MINT, "rm", True)
    for y0 in (647, 717, 787):
        d.line((957, y0, 1545, y0), GRID if y0 != origin else "#64718c", 2)
    levels = [(647, scale), (origin, 0)]
    if not run.case:
        levels.append((787, -scale))
    for y0, level in levels:
        label(d, 945, y0, f"{level:g}", 20, MUTED, "rm")
    x = 957+588*run.t/run.t[-1]
    yt = origin-y*(origin-647)/scale
    points = list(zip(x, yt))
    d.line(points, "#404e6a", 2)
    d.line(points[:j+1], MINT, 4, joint="curve")
    d.line((x[j], 638, x[j], 799), WHITE)
    d.ellipse((x[j]-6, yt[j]-6, x[j]+6, yt[j]+6), MINT)
    label(d, 957, 828, "0", 21, MUTED)
    label(d, 1251, 828, "Time  /  ms", 21, MUTED, "mm")
    label(d, 1545, 828, f"{run.ms[-1]:.3f}", 21, MUTED, "rm")


def frames(run, report, grid, indices=None, extended=False, central=False):
    size, mini = 808, 290
    span = 10.8 if not run.case else run.sep/2+11.
    if grid:
        big, small = (mesh(s, span, vars(run)) for s in (size, mini))
    start = run.plane(0)[..., 0]
    high = np.ceil(report["peak_density"]*UNIT)
    if run.case:
        top = np.ceil(10*report["max_heat_pressure"]*PRESSURE)/10
        bottom = 0.
        table = THERMAL
    else:
        diff = max(abs(run.plane(j)[..., 0]-start).max() for j in range(len(run.step)))
        top = np.ceil(1000*diff/run.peak[0])/10
        bottom = -top
        table = DELTA
    if top <= 0:
        raise ValueError("No resolved change")
    for j in range(len(run.t)) if indices is None else indices:
        t = run.ms[j]
        a = run.plane(j)
        im = Image.new("RGB", (1600, 900), INK)
        d = ImageDraw.Draw(im)
        main = pixels(a[..., 0]*UNIT, run.x, size, span, DENSITY, 0., high)
        z = a[..., 1]*PRESSURE if run.case else 100*(a[..., 0]-start)/run.peak[0]
        inset = pixels(z, run.x, mini, span, table, bottom, top)
        if grid:
            main.paste(big, mask=big)
            inset.paste(small, mask=small)
        im.paste(main, (44, 46))
        im.paste(inset, (894, 253))
        d.rounded_rectangle((64, 63, 449, 119), 10, fill=INK)
        label(d, 81, 91, "Rest density", 22, WHITE, bold=True)
        label(d, 430, 91, "10¹⁴ g/cm³", 21, MUTED, "rm")
        d.rounded_rectangle((64, 753, 437, 834), 10, fill=INK)
        ramp(im, DENSITY, 82, 768, 337, 16)
        for k in range(3):
            label(d, 82+168*k, 808, f"{high*k/2:g}", 20, MUTED, ("lm","mm","rm")[k])
        length = 10 if run.case else 5
        start_x = 812-round(size*length/(2*span*KM))
        d.rounded_rectangle((start_x-15, 759, 828, 834), 10, fill=INK)
        d.line((start_x, 809, 812, 809), WHITE, 3)
        for x in (start_x, 812):
            d.line((x, 802, x, 816), WHITE, 3)
        label(d, (812+start_x)//2, 783, f"{length} km", 20, WHITE, "mm")
        number = 4 if extended else run.case+1
        label(d, 894, 71, f"NEUTRON STARS    /    0{number}", 21, MINT, bold=True)
        label(d, 1546, 71, f"{t:.4f} ms", 26, WHITE, "rm", True)
        label(d, 891, 143, "After contact" if extended else TITLES[run.case], 51, WHITE, bold=True)
        mass = "1.4 M☉" if not run.case else "1.4 + 1.4 M☉"
        model = f"Fixed grid · {2*run.n}³" if extended else "3D relativistic fluid"
        label(d, 895, 207, f"{mass}    /    BSk24    /    {model}", 24, MUTED)
        label(d, 1213, 282, "Thermal pressure" if run.case else "Density change", 26, WHITE, bold=True)
        label(d, 1213, 322, "10³³ dyn/cm²" if run.case else "% of initial peak", 23, MUTED)
        ramp(im, table, 1214, 361, 330, 17)
        for k in range(3):
            level = bottom + k*(top-bottom)/2
            label(d, 1214+165*k, 405, f"{level:.2g}", 19, MUTED, ("lm","mm","rm")[k])
        label(d, 1213, 471, "Peak density", 20, MUTED)
        label(d, 1213, 514, f"{run.peak[j]*UNIT:.2f} × 10¹⁴ g/cm³", 26, GOLD, bold=True)
        d.line((894, 562, 1546, 562), GRID, 2)
        if extended:
            compression(im, run, j)
        else:
            graph(im, run, j, central)
        yield im


def description(run, report):
    n = run.n
    if run.case == 0:
        description = ("A cold neutron star can balance its own gravity. Pressure rises toward the "
                       "center just enough to hold up the layers above. This star has a gravitational "
                       "mass of 1.4 solar masses and a circumferential radius of 12.58 km.")
        cue = ("The inset subtracts the initial star from every frame. Blue means less dense and "
               "orange means denser. In exact balance the inset would stay dark. "
               f"Peak density drifts by at most {report['max_peak_drift']*100:.2f}% on this grid. "
               "That includes numerical changes at the surface.")
        a = run.plane(-1)[n, n:]
        keep = run.r < RISO*1.45
        chart = dict(title="How close is the star to equilibrium?",
                     description="The Tolman–Oppenheimer–Volkoff equations set the initial "
                     "density profile for cold BSk24. The line samples that numerical equilibrium "
                     "at the same cell centers as the final slice. Radius here is isotropic. "
                     "The initial exterior lapse is checked separately against the analytic "
                     "Schwarzschild solution.",
                     source="https://arxiv.org/abs/1903.04981", xlabel="Isotropic radius / km",
                     ylabel="Density / 10¹⁴ g cm⁻³", x=(run.r[keep]*KM).tolist(),
                     series=[dict(label=label, y=(v[keep]*UNIT).tolist()) for label, v in
                             (("TOV equilibrium", run.reference), ("Evolved star", a[:, 0]))])
    else:
        if report["bridge_ms"] is None or report["dense_center_ms"] is None:
            raise ValueError("Unresolved merger. Inspect the history before publishing.")
        pair = ("Each star contains the same baryon mass as an isolated 1.4 solar mass star. ")
        if run.py:
            description = ("Equal and opposite sideways momenta turn a head-on fall into a "
                           "tight spiral. The stars deform, touch and form a dense central core. "
                           + pair + "This is a close eccentric encounter. The long axis of the "
                           f"mass distribution turns about {report['dense_center_degrees']:.0f}° "
                           "by the time the center becomes dense.")
        else:
            description = ("Two neutron stars start at rest. Gravity pulls them together and "
                           "their colliding surfaces heat up. " + pair)
        cue = ("Watch the bright seam in the thermal pressure map. The graph compares one cell "
               "beside the midpoint with the peak density anywhere in the volume. It first "
               f"stays above 90% for two frames at {report['dense_center_ms']:.3f} ms. "
               "The calculation uses a cold BSk24 equation of state with approximate thermal "
               "pressure (Γₜₕ = 1.75). Numerical diffusion contributes to heating. "
               "The film ends before the long-term fate of the remnant is known.")
        chart = dict(title="How the starting stars fit together",
                     description="Each isolated star comes from hydrostatic equilibrium. "
                     "An extended Bowen–York solution supplies the momentum constraint and a "
                     "numerical solve sets the shared spatial curvature. The binary starts "
                     f"at coordinate separation {run.sep*KM:.1f} km with transverse momentum "
                     f"{run.py:g} M☉ c per star. These are approximate initial data. "
                     "There is no analytic density curve through impact.",
                     source="https://arxiv.org/abs/1606.04881")
    return dict(id=ID[run.case], title="BSk24 · "+TITLES[run.case], field="General relativity",
                premiere=True, description=description, cue=cue, chart=chart,
                detail=f"3D GRHD · {2*n}³ with symmetry · {run.ms[-1]:.3f} ms · unmagnetized",
                meshLabel="Solver grid", meshNote="Actual fixed, stretched Cartesian grid. "
                f"The central spacing is {KM*run.h:.2f} km. Every fourth face is brighter. "
                f"Both panels show the first layer above the equator at z = {run.x[n]*KM:.2f} km. "
                "Lengths are coordinate distances. No adaptive refinement was used.")


def extended_entry(run, report):
    if (run.case != 2 or run.ms[-1] <= ORIGINAL_MS or run.sep != 20 or run.py != .29
            or report["dense_center_ms"] is None or report["dense_center_ms"] >= ORIGINAL_MS):
        raise ValueError("Expected a longer evolution of the same orbital encounter")
    info = description(run, report)
    post = run.peak[run.ms > ORIGINAL_MS]*UNIT
    info.update(id=EXTENDED, title="BSk24 · After contact",
                description="After the cores meet, the gas heats up and spreads away from the center. "
                f"This separate run follows the same close encounter from 0 to {run.ms[-1]:.4f} ms. "
                f"The fixed, stretched grid spans {2*run.edge*KM:.1f} km per side with "
                f"{2*run.n}³ cells after symmetry and {run.h*KM:.2f} km spacing at the center. "
                "The original has 96³ cells. Resolution affects the timing and strength of compression.",
                cue="The gold line marks the end time of the original movie. "
                f"After that time the maximum rest density ranges from {post.min():.2f} "
                f"to {post.max():.2f} × 10¹⁴ g/cm³. Follow the thermal pressure in the inset. "
                "This model adds approximate thermal pressure (Γₜₕ = 1.75) to cold BSk24. "
                "These frames alone do not establish collapse or long-term stability.")
    return info


def render(prefix, stats, output, fps, extended=False):
    run = Run(prefix, stats)
    report = run.audit()
    print(json.dumps(report, allow_nan=False, indent=2), flush=True)
    info = extended_entry(run, report) if extended else description(run, report)
    for grid, name in [(False, "movies"), (True, "mesh")]:
        encode(output/name/(info["id"]+".mp4"),
               frames(run, report, grid, extended=extended), fps, len(run.t))
    (output/"mesh"/(info["id"]+".json")).write_text(
        json.dumps(info, ensure_ascii=False, allow_nan=False, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prefix", type=Path)
    parser.add_argument("stats", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--fps", default="12")
    parser.add_argument("--extended", action="store_true")
    render(**vars(parser.parse_args()))
