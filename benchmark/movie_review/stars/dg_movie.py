"""Paired movies of a verified BSk24 ADER-DG integration, from the solver's own faces."""
import argparse
import json
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

from dg_history import DgRun
from history import Run
from stellar_units import KM, MS, UNIT
from leaf_movie import level_colors
from render import (DENSITY, GOLD, GRID, INK, MINT, MUTED, PRESSURE, THERMAL, WHITE,
                    encode, label, ramp)


NAME = "bsk24_6_orbit_dg_amr"


def axis(left, width, size, span):
    s = size/(2*span)
    lo = max(0, round((left+span)*s))
    hi = min(size, round((left+width+span)*s))
    z = np.clip(((np.arange(lo, hi)+.5)/s-span-left)*(2/width), 0., 2.)
    i = np.minimum(z.astype(int), 1)
    return slice(lo, hi), i, z-i


def field(mesh, data, size, span, table, scale, colors=None):
    """Bilinear interpolation between Lobatto nodes inside a single element."""
    rgb = np.empty((size, size, 3), np.uint8)
    if colors:
        overlay = Image.new("RGBA", (size, size))
        d = ImageDraw.Draw(overlay)
    for (x, y, h, level), v in zip(mesh, data, strict=True):
        xs, i, a = axis(x-h/2, h, size, span)
        ys, j, b = axis(-y-h/2, h, size, span)
        if xs.stop <= xs.start or ys.stop <= ys.start:
            continue
        across = v[i] + a[:, None]*(v[i+1]-v[i])
        value = across[:, 2-j]+b*(across[:, 1-j]-across[:, 2-j])
        rgb[ys, xs] = table[np.minimum(1023, (scale*value.T).astype(int))]
        if colors:
            # Draw the full edge coordinates and let Pillow clip the crop.
            # The four quadrants for color sampling are not solver faces.
            s = size/(2*span)
            d.rectangle(tuple(round(z*s) for z in
                              (span+x-h/2, span-y-h/2, span+x+h/2, span-y+h/2)),
                        outline=colors[int(level)]+("65" if size > 300 else "51"))
    im = Image.fromarray(rgb)
    if colors:
        im.paste(overlay, mask=overlay)
    return im


def fixed_history(directory, run):
    """Keep the independent stretched-grid samples on their own time axis."""
    fixed = Run(directory/"p", directory/"orb")
    if ((fixed.n, fixed.h, fixed.edge, fixed.sep, fixed.py)
            != (28, .98, 200., run.mesh.sep, run.mesh.py)
            or len(fixed.t) != 433 or fixed.step[-1] != 1296 or fixed.t[-1] < run.t[-1]
            or max(abs(fixed.balance)) > 1.e-9*fixed.mass[0]
            or np.any(fixed.center > fixed.peak)):
        raise ValueError("Expected the verified extended 56³ fixed control")
    keep = fixed.t <= run.t[-1]
    return fixed.t[keep], (fixed.center/fixed.peak)[keep]


def graph(draw, run, fixed, j):
    label(draw, 894, 590, "Center density / peak", 26, WHITE, bold=True)
    label(draw, 1544, 590, f"{100*run.ratio[j]:.1f}%", 26, MINT, "rm", True)
    for f in (0, .5, 1):
        y = 779-138*f
        draw.line((967, y, 1544, y), GRID, 2)
        label(draw, 947, y, str(int(100*f)), 19, MUTED, "rm")
    x = 967+577*np.asarray(run.t)/run.t[-1]
    y = 779-138*run.ratio
    trace = list(zip(x, y))
    # Plot each diagnostic at its own actual time. The gold curve compares
    # one fixed-grid cell to the mean of the eight adaptive traces.
    tf, rf = fixed
    if len(tf) > 1:
        draw.line(list(zip(967+577*tf/run.t[-1], 779-138*rf)), GOLD, 3, joint="curve")
    draw.line(trace, "#435875", 2, joint="curve")
    label(draw, 966, 866, "AMR  /  DG3", 19, MINT, bold=True)
    if run.reduction[0] > 0:
        relative = run.reduction[j]/run.reduction[0]
        label(draw, 1255, 866, f"Reduction RMS   {relative:.3g}×", 19, MUTED, "mm")
    label(draw, 1544, 866, "Fixed  /  56³", 19, GOLD, "rm", True)
    draw.line(trace[:j+1], MINT, 4, joint="curve")
    draw.line((x[j], 638, x[j], 790), WHITE)
    draw.ellipse((x[j]-6, y[j]-6, x[j]+6, y[j]+6), MINT)
    label(draw, 967, 828, "0", 21, MUTED)
    label(draw, 1255, 828, "Time  /  ms", 21, MUTED, "mm")
    label(draw, 1544, 828, f"{MS*run.t[-1]:.4f}", 21, MUTED, "rm")


def frames(run, report, fixed, grid, indices=None):
    span = run.span
    density = np.ceil(UNIT*report["peak_density"])
    top = np.ceil(10*PRESSURE*report["max_face_pressure"])/10
    if not top:
        raise ValueError("Unresolved thermal pressure")
    colors = level_colors(run.mesh.levels)
    for j in range(len(run.t)) if indices is None else indices:
        im = Image.new("RGB", (1600, 900), INK)
        draw = ImageDraw.Draw(im)
        mesh, data = run.sheet(j)
        use = abs(mesh[:, :2]).max(axis=1) < span+mesh[:, 2]/2
        mesh, data = mesh[use], data[use]
        visible = sorted(set(mesh[:, 3].astype(int)))
        lines = colors if grid else None
        im.paste(field(mesh, data[..., 0], 808, span, DENSITY, 1023*UNIT/density, lines), (44, 46))
        im.paste(field(mesh, data[..., 1], 290, span, THERMAL, 1023*PRESSURE/top, lines), (894, 253))
        draw.rounded_rectangle((64, 63, 449, 119), 10, fill=INK)
        label(draw, 81, 91, "Rest density", 22, WHITE, bold=True)
        label(draw, 430, 91, "10¹⁴ g/cm³", 21, MUTED, "rm")
        draw.rounded_rectangle((64, 753, 437, 834), 10, fill=INK)
        ramp(im, DENSITY, 82, 768, 337, 16)
        for k in range(3):
            label(draw, 82+168*k, 805, f"{density*k/2:g}", 19, MUTED, ("lm","mm","rm")[k])
        left = 812-round(808*10/(2*span*KM))
        draw.rounded_rectangle((left-15, 759, 828, 834), 10, fill=INK)
        draw.line((left, 809, 812, 809), WHITE, 3)
        for x in (left, 812):
            draw.line((x, 802, x, 816), WHITE, 3)
        label(draw, (812+left)//2, 783, "10 km", 20, WHITE, "mm")
        label(draw, 894, 71, "BSk24    /    1.4 + 1.4 M☉", 21, MINT, bold=True)
        label(draw, 1546, 71, f"{run.t[j]*MS:.4f} ms", 26, WHITE, "rm", True)
        label(draw, 891, 131, "Orbital encounter", 48, WHITE, bold=True)
        label(draw, 895, 181, "3D ADER-DG   /   coarse mesh diagnostic", 23, MUTED)
        changes = int(run.changes[j])
        noun = "change" if changes == 1 else "changes"
        label(draw, 895, 220, f"{int(run.cells[j]):,} elements    ·    {changes} mesh {noun}", 21, MINT)
        label(draw, 1213, 282, "Thermal pressure", 26, WHITE, bold=True)
        label(draw, 1213, 322, "10³³ dyn/cm²", 23, MUTED)
        ramp(im, THERMAL, 1214, 361, 330, 17)
        for k in range(3):
            label(draw, 1214+165*k, 405, f"{top*k/2:.3g}", 19, MUTED, ("lm","mm","rm")[k])
        label(draw, 1213, 471, "Peak rest density", 20, MUTED)
        label(draw, 1213, 514, f"{run.peak[j]*UNIT:.2f} × 10¹⁴ g/cm³", 26, GOLD, bold=True)
        draw.line((894, 556, 1546, 556), GRID, 2)
        if grid:
            draw.rounded_rectangle((556, 63, 831, 118+32*len(visible)), 10, fill=INK)
            label(draw, 576, 91, "Element width", 22, WHITE, bold=True)
            for r, level in enumerate(visible):
                y = 128+32*r
                draw.rectangle((577, y-8, 593, y+8), outline=colors[level], width=2)
                label(draw, 616, y, f"{run.mesh.h(level)*KM:.2f} km", 20, colors[level])
        graph(draw, run, fixed, j)
        yield im


def entry(run, report):
    s = run.mesh
    if (not run.setup or not s.levels or not s.py or not report["changes"] or not report["view_changes"]
            or len(report["view_levels"]) < 2 or report["max_floor"] > .005*run.mass[0]
            or abs(report["final_ms"]-2.) > 1.e-10 or not report["updates"]):
        raise ValueError("Need a complete 2 ms orbital DG3 run, visible adaptive mesh and mass budget")
    gauge = "frozen shift" if run.setup["shift"] == "frozen" else "evolving Γ-driver shift"
    event = report["dense_ms"]
    text = (f"The first of two consecutive AMR samples above 90% occurs at {event:.4f} ms."
            if event is not None else "The AMR center did not exceed 90% of the peak for two saved frames.")
    warning = (f"The spacetime derivative error (reduction RMS) reached "
               f"{report['max_reduction']/run.reduction[0]:.3g} times its initial value. "
               if run.reduction[0] > 0 else "")
    return dict(
        id=NAME, premiere=True, adaptive=True, title="BSk24 · Orbital encounter on an adaptive mesh",
        field="General relativity",
        detail=f"3D ADER-DG · {s.width}³ base · {s.levels+1} levels · {report['final_ms']:.4f} ms",
        description=f"The stars and spacetime evolve together with 1+log slicing and {gauge}. "
        "Compare the center density as a "
        "fraction of each run’s peak. Teal averages eight traces at the origin on the adaptive grid. "
        "Gold follows one cell beside the origin in the earlier fixed-grid movie. "+text,
        cue=warning+"The inset shows thermal pressure as the stars approach. "
        "On this coarse grid even a dense center cannot establish a physical merger or collapse.",
        meshLabel="AMR mesh",
        meshNote=f"The outlines are the actual element faces above the equator, spanning "
        f"{2*run.span*KM:.1f} km in this view. The finest width is {s.h(s.levels)*KM:.2f} km. "
        "Colors are interpolated between the nine nodes "
        "of each equatorial face separately. The 3D mesh changed "
        f"{report['changes']} times. The solver blocked {report['vetoes']:,} unsafe coarsening requests.",
        chart=dict(title="Baryon conservation", xlabel="Time (ms)", ylabel="Mass residual (10⁻¹³ M☉)",
                   description="In a conservative update the change in baryon mass plus the net "
                   "outward flux, minus the mass added by atmosphere corrections, should vanish. "
                   "This is a conservation check. It does not measure orbital accuracy.",
                   source="https://arxiv.org/abs/1504.01266",
                   x=[t*MS for t in run.t],
                   series=[dict(label="Conservation", y=[0.]*len(run.t)),
                           dict(label="Measured", y=[b*1.e13 for b in run.balance])]))


def render(prefix, fixed_dir, output, fps):
    run = DgRun(prefix)
    report = run.audit()
    print(json.dumps(report, indent=2, allow_nan=False), flush=True)
    fixed = fixed_history(fixed_dir, run)
    info = entry(run, report)
    for grid, folder in ((False, "movies"), (True, "mesh")):
        encode(output/folder/(NAME+".mp4"), frames(run, report, fixed, grid), fps, report["frames"])
    (output/"mesh"/(NAME+".json")).write_text(json.dumps(info, allow_nan=False, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prefix", type=Path)
    parser.add_argument("fixed_dir", type=Path, help="Folder with the 56³ control orb and p.0")
    parser.add_argument("output", type=Path)
    parser.add_argument("--fps", default="18")
    render(**vars(parser.parse_args()))
