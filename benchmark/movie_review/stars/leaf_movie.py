"""Render the real z=0+ leaf faces, with no spatially inferred refinement."""
import argparse
import json
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

from history import KM, UNIT
from leaf_history import History, MS
from render import (DENSITY, GOLD, GRID, INK, MINT, MUTED, PRESSURE, THERMAL, WHITE,
                    encode, label, ramp)

NAME = "bsk24_5_orbit_amr"
# Assign the same color to each resolution for the entire film.
COLORS = ("#7be1ff", "#ffb76a", "#98efae", "#eb9ee4", "#fcfdff", "#b9acff", "#ffdd78")


def view(mesh):
    return min(24., mesh.length/2)


def in_view(x, y, dx, span):
    return max(abs(x), abs(y)) < span+dx/2


def cropped_changes(run):
    last = None
    changes = 0
    distinct = False
    span = view(run.mesh)
    for j in range(len(run.t)):
        current = {(x, y, dx) for x, y, dx, *_ in run.leaves(j) if in_view(x, y, dx, span)}
        distinct |= len({cell[2] for cell in current}) > 1
        if last is not None and last != current:
            changes += 1
        last = current
    if not distinct or not changes:
        raise ValueError("No moving refinement boundary in the displayed window")
    return changes


def level_colors(levels):
    return COLORS[:levels+1][::-1]


def panels(history, j, span, density, pressure, grid):
    colors = level_colors(history.mesh.levels)
    # Each pixel is assigned to the cell containing its center. Edges are
    # projected independently from the recorded physical faces.
    sizes = (808, 290)
    images = [Image.new("RGB", (s, s), INK) for s in sizes]
    fields = [ImageDraw.Draw(im) for im in images]
    if grid:
        overlays = [Image.new("RGBA", (s, s)) for s in sizes]
        lines = [ImageDraw.Draw(im) for im in overlays]
    scale = (1023*UNIT/density, 1023*PRESSURE/pressure)
    visible = set()
    for x, y, dx, level, rho, p, *_ in history.leaves(j):
        if not in_view(x, y, dx, span):
            continue
        visible.add(int(level))
        for d, (s, table, value) in enumerate(zip(sizes, (DENSITY, THERMAL), (rho, p), strict=True)):
            factor = s/(2*span)
            x0, x1 = (round((span+x+k*dx)*factor) for k in (-.5, .5))
            y0, y1 = (round((span-y+k*dx)*factor) for k in (-.5, .5))
            if x0 >= x1 or y0 >= y1:
                continue
            color = tuple(map(int, table[min(1023, int(value*scale[d]))]))
            fields[d].rectangle((x0, y0, x1-1, y1-1), fill=color)
            if grid:
                alpha = 104 if x1-x0 >= 13 else 63
                lines[d].rectangle((x0, y0, x1, y1), outline=colors[int(level)]+f"{alpha:02x}")
    if grid:
        for image, layer in zip(images, overlays, strict=True):
            image.paste(layer, mask=layer)
    return images[0], images[1], sorted(visible)


def graph(d, run, j):
    label(d, 894, 588, "Active cells in 3D", 26, WHITE, bold=True)
    label(d, 1546, 588, f"{int(run.cells[j]):,}", 25, MINT, "rm", True)
    low, high = min(run.cells), max(run.cells)
    if low == high:
        low = 0
    for y, n in ((644, high), (776, low)):
        d.line((1016, y, 1545, y), GRID, 2)
        label(d, 998, y, f"{int(n):,}", 19, MUTED, "rm")
    x = 1016+529*np.asarray(run.t)/run.t[-1]
    y = 776-132*(np.asarray(run.cells)-low)/(high-low)
    # Connect saved samples only. A regrid may have happened between them.
    points = list(zip(x, y))
    d.line(points, "#52617b", 2)
    d.line(points[:j+1], MINT, 4, joint="curve")
    d.line((x[j], 638, x[j], 792), WHITE)
    d.ellipse((x[j]-6, y[j]-6, x[j]+6, y[j]+6), MINT)
    label(d, 1016, 828, "0", 21, MUTED)
    label(d, 1280, 828, "Time  /  ms", 21, MUTED, "mm")
    label(d, 1545, 828, f"{run.t[-1]*MS:.4f}", 21, MUTED, "rm")


def frames(run, report, grid, indices=None):
    s = run.mesh
    span = view(s)
    high = np.ceil(report["peak_density"]*UNIT)
    top = np.ceil(10*report["max_heat_pressure"]*PRESSURE)/10
    if not top:
        raise ValueError("Unresolved thermal pressure")
    colors = level_colors(s.levels)
    for j in range(len(run.t)) if indices is None else indices:
        im = Image.new("RGB", (1600, 900), INK)
        d = ImageDraw.Draw(im)
        main, inset, levels = panels(run, j, span, high, top, grid)
        im.paste(main, (44, 46))
        im.paste(inset, (894, 253))
        d.rounded_rectangle((64, 63, 449, 119), 10, fill=INK)
        label(d, 81, 91, "Rest density", 22, WHITE, bold=True)
        label(d, 430, 91, "10¹⁴ g/cm³", 21, MUTED, "rm")
        d.rounded_rectangle((64, 753, 437, 834), 10, fill=INK)
        ramp(im, DENSITY, 82, 768, 337, 16)
        for k in range(3):
            label(d, 82+168*k, 808, f"{high*k/2:g}", 20, MUTED, ("lm","mm","rm")[k])
        left = 812-round(808*10/(2*span*KM))
        d.rounded_rectangle((left-15, 759, 828, 834), 10, fill=INK)
        d.line((left, 809, 812, 809), WHITE, 3)
        for x in (left, 812):
            d.line((x, 802, x, 816), WHITE, 3)
        label(d, (812+left)//2, 783, "10 km", 20, WHITE, "mm")
        label(d, 894, 71, "BSk24    /    1.4 + 1.4 M☉", 21, MINT, bold=True)
        label(d, 1546, 71, f"{run.t[j]*MS:.4f} ms", 26, WHITE, "rm", True)
        label(d, 891, 131, "AMR diagnostic", 48, WHITE, bold=True)
        label(d, 895, 184, "90% center test failed · Constraint error grew", 23, GOLD, bold=True)
        ratio = 100*run.center[j]/run.peak[j]
        label(d, 895, 222, f"Center  {ratio:.2f}% of peak     /     Reduction RMS  {run.reduction[j]:.2e}",
              21, MUTED)
        label(d, 1213, 282, "Thermal pressure", 26, WHITE, bold=True)
        label(d, 1213, 322, "10³³ dyn/cm²", 23, MUTED)
        ramp(im, THERMAL, 1214, 361, 330, 17)
        for k in range(3):
            label(d, 1214+165*k, 405, f"{top*k/2:.2g}", 19, MUTED, ("lm","mm","rm")[k])
        label(d, 1213, 471, "Peak rest density", 20, MUTED)
        label(d, 1213, 514, f"{run.peak[j]*UNIT:.2f} × 10¹⁴ g/cm³", 26, GOLD, bold=True)
        d.line((894, 556, 1546, 556), GRID, 2)
        if grid:
            d.rounded_rectangle((585, 63, 831, 118+32*len(levels)), 10, fill=INK)
            label(d, 605, 91, "Cell width", 21, WHITE, bold=True)
            for r, level in enumerate(levels):
                y = 128+32*r
                d.rectangle((606, y-8, 622, y+8), outline=colors[level], width=2)
                label(d, 641, y, f"{s.h(level)*KM:.2f} km", 20, colors[level])
        graph(d, run, j)
        yield im


def entry(run, report, pilot):
    m = run.mesh
    if (not m.py or not m.levels or not report["visible_changes"] or len(report["levels"]) < 2
            or not report["changes"] or report["max_floor"] > .005*run.mass[0]):
        raise ValueError("Need a validated evolving orbital mesh")
    # These labels describe the measured failed check for these two runs.
    n = len(pilot.t)
    if (n != 41 or len(run.t) != 201 or pilot.t != run.t[:n] or pilot.mesh.length != 288
            or m.length != 512 or m.h(m.levels) != 1 or pilot.mesh.h(pilot.mesh.levels) != 1.5
            or m.sep != pilot.mesh.sep or m.py != pilot.mesh.py
            or run.reduction[-1] <= run.reduction[0]):
        raise ValueError("The comparison requires the two audited BSk24 orbital histories")
    peak_gap = 100*max(abs(b/a-1) for a, b in zip(pilot.peak, run.peak[:n], strict=True))
    center = 100*max(a/b for a, b in zip(run.center, run.peak, strict=True))
    if center >= 90:
        raise ValueError("Reassess the dense-center diagnostic for this run")
    changes = cropped_changes(run)
    return dict(id=NAME, premiere=True, adaptive=True, title="BSk24 · AMR diagnostic",
                field="General relativity",
                detail=f"3D GRHD · {m.width}³ base · {m.levels+1} levels · {report['final_ms']:.4f} ms",
                description=f"The center reached at most {center:.2f}% of the peak density, far below "
                "the 90% test passed by the fixed-grid run. The reduction constraint error grew "
                f"from {run.reduction[0]:.2e} to {run.reduction[-1]:.2e}. These frames show the "
                "mesh responding to the two stars. They cannot establish a merger or convergence.",
                cue=f"The graph counts active cells throughout a {m.length*KM:.1f} km box. "
                f"The mesh changed {report['changes']} times in 3D. The displayed area changed "
                f"between {changes} pairs of frames. The finest spacing is {m.h(m.levels)*KM:.2f} km. "
                f"Peak rest density differed by up to {peak_gap:.2f}% from the coarser AMR test "
                f"over {n} common times through {pilot.t[-1]*MS:.4f} ms. Its box spanned "
                f"{pilot.mesh.length*KM:.1f} km with {pilot.mesh.h(pilot.mesh.levels)*KM:.2f} km "
                "finest spacing. Both runs use a first-order method sensitive to numerical diffusion.",
                meshLabel="AMR mesh",
                meshNote="The outlines show actual cell faces in the first layer above the "
                "equator. Each level halves the width. Colors identify coordinate widths. "
                f"The view spans {2*view(m)*KM:.1f} km. Each cell displays its own density "
                "and thermal pressure. The reported density peak is the maximum across all 3D cells.",
                chart=dict(title="What drives the refinement?",
                           description="Blocks split when densitized baryon density exceeds "
                           "the upper threshold. They can merge below a lower threshold. "
                           "Neighboring blocks can differ by one level at most. The atmosphere "
                           "and mass crossing the outer boundary are counted separately. "
                           "Fine cells stay in place if their combined state cannot represent a "
                           "physical fluid on the coarser grid.",
                           source="https://arxiv.org/abs/1504.01266"))


def render(prefix, pilot, output, fps):
    run = History(prefix)
    report = run.audit()
    info = entry(run, report, History(pilot))
    print(json.dumps(report, indent=2, allow_nan=False), flush=True)
    for grid, group in ((False, "movies"), (True, "mesh")):
        encode(output/group/(NAME+".mp4"), frames(run, report, grid), fps, report["frames"])
    (output/"mesh"/(NAME+".json")).write_text(json.dumps(info, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prefix")
    parser.add_argument("pilot")
    parser.add_argument("output", type=Path)
    parser.add_argument("--fps", default="12")
    render(**vars(parser.parse_args()))
