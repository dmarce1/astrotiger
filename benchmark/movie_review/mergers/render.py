"""Render paired black-hole films from the same checked numerical snapshots."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from PIL import Image, ImageDraw


sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from compact_planes import mesh, palette, pixels, ramp
from measure import area_screen
from mesh_movies import encode
from slices import GOLD, MINT, MUTED, WHITE, label

INK = "#080e1b"
GRID = "#293449"
LAPSE = ["050915", "110f29", "31164d", "692265", "ad3658", "e96043", "feab57", "fff1a5"]
CURVE = ["85fcff", "3185d8", "22388c", "101533", "a93266", "ff7645", "ffe27f"]


ALPHA, TRACE = palette(LAPSE), palette(CURVE)


def outlines(im, tracks, solution, span):
    side = im.width
    # Supersample the fine contours only. No interpolation in time.
    layer = Image.new("RGBA", (side*2, side*2))
    d = ImageDraw.Draw(layer)

    def xy(points):
        a = side*(1 + np.asarray(points)*[1/span, -1/span])
        return [tuple(row) for row in a]

    for sign in (1, -1):
        past = xy(sign*tracks)
        if len(past) > 1:
            d.line(past, (255, 216, 134, 185), 3, joint="curve")
        x, y = past[-1]
        d.ellipse((x-7, y-7, x+7, y+7), GOLD)
        if solution and (sign > 0 or not solution["common"]):
            path = xy(sign*np.array(solution["contour"]))
            d.line(path, (5, 10, 27, 220), width=9, joint="curve")
            d.line(path, MINT, width=5, joint="curve")
    layer = layer.resize(im.size, Image.Resampling.LANCZOS)
    im.paste(layer, mask=layer)


def signal(draw, a, step, orbit):
    wave, t = a["wave"], a["time"]
    # The refined recordings contain no field data between the initial
    # slice and 15.68. Never join those two curvature samples with a line.
    first = 1 if t[1]-t[0] > 1 else 0
    t, wave = t[first:], wave[first:]
    step -= first
    x = 914 + (t-t[0])/(t[-1]-t[0])*627
    peak = np.max(abs(wave[:, 1:]))
    label(draw, 908, 599, "Local Weyl curvature", 26, WHITE, bold=True)
    label(draw, 1542, 599, f"+z   ·   r = {wave[0, 0]:.2f}", 23, MUTED, "rm")
    for y in (654, 725, 796):
        draw.line((914, y, 1542, y), GRID, width=2 if y == 725 else 1)
    for j, color in ((1, MINT), (2, GOLD)):
        if j == 2 and not orbit:
            continue
        y = 725 - wave[:, j]*71/peak
        points = list(zip(x, y))
        draw.line(points, "#444962", 2)
        if step >= 0:
            draw.line(points[:step+1], color, 4, joint="curve")
            draw.ellipse((x[step]-5, y[step]-5, x[step]+5, y[step]+5), color)
    if step >= 0:
        draw.line((x[step], 641, x[step], 809), "#d6dce6", 1)
    label(draw, 910, 839, "Re Ψ₄", 22, MINT, bold=True)
    if orbit:
        label(draw, 1016, 839, "Im Ψ₄", 22, GOLD, bold=True)
    interval = f"{t[0]:.2f} – {t[-1]:.2f}" if first else f"0 – {t[-1]:.1f}"
    label(draw, 1543, 839, f"±{peak:.4f}    /    t = {interval}", 21, MUTED, "rm")


def frames(meta, a, grid):
    orbit = meta["orbit"]
    span = 1.82 if orbit else 1.32
    size, little = 804, 264
    if grid:
        large_mesh, small_mesh = (mesh(s, span, meta) for s in (size, little))
    production = meta.get("production", False)
    refined = "trajectory" in meta
    track = np.asarray(meta["trajectory"]) if refined else a["track"]
    indices = meta["trackIndex"] if refined else range(len(track))
    title = "Orbital plunge" if orbit else "Head-on collision"
    kmax = np.ceil(np.max(abs(a["plane"][..., 1]))*10)/10
    for i, (t, fields, sol) in enumerate(zip(a["time"], a["plane"], meta["solutions"], strict=True)):
        im = Image.new("RGB", (1600, 900), INK)
        d = ImageDraw.Draw(im)
        patch = pixels(fields[..., 0], a["x"], size, span, ALPHA, 0, .8)
        inset = pixels(fields[..., 1], a["x"], little, span, TRACE, -kmax, kmax)
        if grid:
            patch.paste(large_mesh, mask=large_mesh)
            inset.paste(small_mesh, mask=small_mesh)
        outlines(patch, track[:indices[i]+1], sol, span)
        im.paste(patch, (48, 48))
        im.paste(inset, (908, 262))
        d.rounded_rectangle((66, 66, 460, 115), 10, INK)
        label(d, 86, 91, "Lapse α", 22, WHITE, bold=True)
        label(d, 209, 91, "0", 20, WHITE)
        ramp(im, ALPHA, 235, 85, 149, 12)
        label(d, 402, 91, "0.8", 20, WHITE)
        width = size*.5/(span*2)
        d.rounded_rectangle((66, 784, 150+width, 832), 9, INK)
        d.line((84, 808, 84+width, 808), WHITE, width=4)
        label(d, 99+width, 808, "0.5", 21)
        label(d, 908, 65, "OCTO II    /    GENERAL RELATIVITY", 19, MINT, bold=True)
        badge = f"N{meta['n']}   /   PRODUCTION" if production else ("02" if orbit else "01")
        label(d, 1546, 65, badge, 20 if production else 21, MUTED, "rm", True)
        label(d, 905, 128, title, 53, bold=True)
        if refined and meta["n"] >= 112:
            stamp = f"{t:.8f}".rstrip("0")
            stamp += "0"*max(0, 2-len(stamp.split(".")[1]))
        else:
            stamp = f"{t:08.5f}" if refined else f"{t:05.2f}"
        label(d, 909, 194, "t = " + stamp, 30, GOLD, bold=True)
        plane = "58-field FO-CCZ4" if production else "Equatorial slice"
        if refined:
            if i == 0:
                plane = "Next slice at 15.68"
            elif i == 1:
                plane = "Jump from initial data"
            elif meta["n"] >= 112:
                if i+1 < len(indices):
                    plane = f"Δt = {a['time'][i+1]-t:.8f}".rstrip("0")
            elif 288 <= indices[i] < 328:
                plane = "8× slower"
        label(d, 1542, 194, plane + ("   ·   grid" if grid else ""), 22, MUTED, "rm")
        for y in (232, 558):
            d.line((908, y, 1545, y), GRID, width=2)
        label(d, 1204, 281, "Extrinsic curvature", 24, WHITE, bold=True)
        label(d, 1204, 324, f"−{kmax:.1f}", 19, MUTED)
        ramp(im, TRACE, 1260, 317, 218, 14)
        label(d, 1543, 324, f"+{kmax:.1f}", 19, MUTED, "rm")
        label(d, 1204, 363, "Trace K", 20, MUTED)
        d.line((1204, 394, 1544, 394), GRID)
        if sol:
            name = "Common horizon" if sol["common"] else "Two horizons"
            unit = "Area" if sol["common"] else "Area per hole"
            label(d, 1204, 432, name, 24, MINT, bold=True)
            label(d, 1204, 473, f"{unit}   {sol['area']:.2f}", 21, WHITE)
        else:
            label(d, 1204, 445, "Horizon unresolved", 23, MUTED)
        label(d, 1204, 514, "●   Puncture tracks", 20, GOLD)
        signal(d, a, i, orbit)
        yield im

def description(meta, a):
    orbit = meta["orbit"]
    track, time = a["track"], a["time"]
    initial, final = a["ray"], a["last"]
    pos = a.get("ray_x", a["x"])
    marks = [s is not None and s["common"] for s in meta["solutions"]]
    area_screen(meta)
    first = time[marks.index(True)]
    radius = a["wave"][0, 0]
    if orbit:
        title = "Orbital plunge"
        stem = "black_hole_orbit"
        description = ("Two equal, nonspinning holes start with opposite sideways momenta. "
                       "The QC-0 binary is already close to merger. Follow the final turn "
                       "and plunge in the equatorial plane. The amber trails follow the "
                       "punctures through the computed shift field.")
        keep = abs(pos) < 3
        h = pos[meta["n"]]
        d = track[0, 0]
        unboosted = (1 + sum(.453/2/np.sqrt((pos-s)**2+2*h*h) for s in (d, -d)))**-2
        if np.any(initial > unboosted+1.e-7) or np.max(unboosted-initial) < 1.e-4:
            raise ValueError("Missing elliptic correction")
        chart = dict(title="What orbital momentum changes",
                     description="At the same positions and bare masses, holes at rest have an "
                     "analytic conformal factor W = (1 + Σ mᵢ/2rᵢ)⁻². Giving them equal and "
                     "opposite momenta changes the Hamiltonian constraint. The computed curve "
                     "includes the Bowen–York correction at t = 0. The gap shows the effect of that correction.",
                     source="https://arxiv.org/abs/gr-qc/9703066",
                     xlabel="Position x", ylabel="Initial conformal factor W",
                     x=pos[keep].tolist(),
                     series=[dict(label="At rest", y=unboosted[keep].tolist()),
                             dict(label="Orbit", y=initial[keep].tolist())])
        units = "QC-0 code units, G = c = 1"
    else:
        title = "Head-on collision"
        stem = "black_hole_head_on"
        description = ("Two equal black holes start at rest. Darker regions in the large panel "
                       "show a smaller lapse, so less proper time passes for observers normal "
                       "to each time slice. The inset shows the trace of extrinsic curvature, "
                       "which measures how their local volume changes.")
        x = pos[meta["n"]:]
        keep = x <= 2.
        h = x[0]
        d = track[0, 0]
        exact = (1+sum(.25/np.sqrt((x-s)**2+2*h*h) for s in (d, -d)))**-2
        np.testing.assert_allclose(initial, exact, atol=1.e-7, rtol=0)
        chart = dict(title="The initial two-hole geometry",
                     description="Brill–Lindquist data give α = (1 + 1/4r₁ + 1/4r₂)⁻² "
                     "for the chosen initial lapse. Compare the actual first row of cells "
                     f"at y = z = {h:.5f} to that prediction. The last frame shows the "
                     "evolved gauge. Only the initial curve has this analytic form.",
                     source="https://arxiv.org/pdf/1211.6632#page=10",
                     xlabel="Position x / M", ylabel="Lapse α", x=x[keep].tolist(),
                     series=[dict(label=name, y=y[keep].tolist()) for name, y in
                             (("Analytic initial", exact), ("OctoII initial", initial),
                              ("OctoII final", final))])
        units = "G = c = M = 1"
    cue = (f"Mint outlines trace surfaces where outgoing light has zero expansion. "
           f"The first resolved common surface in this cut is at t = {first:.2f}. "
           "A missing outline means the finder could not verify that frame. "
           f"Ψ₄ at z = {radius:.2f} measures local curvature, including the near field. "
           "It is unsuitable for estimating the radiated energy.")
    return dict(id=stem, title=title, field="General relativity", premiere=True,
                detail=f"3D CCZ4 · {2*meta['n']}³ with symmetry · t = 0 to {time[-1]:.2f} · {units}",
                description=description, cue=cue, meshLabel="Solver grid",
                meshNote="The equatorial slice shows the actual fixed, stretched Cartesian "
                f"grid. The smallest spacing is {meta['h']:.4f}. Every fourth face is "
                "brighter. No adaptive refinement was used.", chart=chart)


def refined_entry(entry, meta, a):
    n = meta["n"]
    times = a["time"].round(8).tolist()
    entry.update(id=f"black_hole_orbit_n{n}", title=f"Orbital plunge · N{n} production",
                 compareOrbit="black_hole_orbit", orbitLabel=f"N{n}", orbitTimes=times,
                 detail=f"58-field FO-CCZ4 · {2*n}³ with symmetry · QC-0 code units",
                 description="Follow the same binary through merger on a finer grid. "
                 "After the initial slice the movie jumps to t = 15.68. "
                 "From 17.64 to 20.09 playback slows eightfold to show the extra snapshots. "
                 "The amber tracks use the full puncture history.",
                 cue=meta["horizonNote"])
    if n >= 112:
        fine = np.flatnonzero(np.diff(meta["trackIndex"]) == 1)
        begin, end = times[fine[0]], times[fine[-1]+1]
        entry["description"] = (
            "After the initial slice, the movie jumps to t = 15.68. Playback slows near "
            f"merger to show every solver step from {begin} to {end}. "
            f"Each of the {len(times)} frames shows one saved slice. Δt gives the interval "
            "to the next frame. Amber trails follow every step of the two punctures.")


def render(folder, output, fps):
    meta = json.loads((folder/"surfaces.json").read_text())
    with np.load(folder/"frames.npz") as data:
        a = dict(data)
    entry = description(meta, a)
    if "trajectory" in meta:
        refined_entry(entry, meta, a)
    elif meta.get("production"):
        entry.update(id="black_hole_orbit_n64", title="Orbital plunge · N64 production",
                     compareOrbit="black_hole_orbit",
                     detail="58-field FO-CCZ4 · 128³ with symmetry · t = 0 to 23.52 · QC-0 code units",
                     description="The same two black holes spiral together on the same grid. "
                     "The production solver evolves all 58 fields, including spatial derivatives. "
                     "The original reconstructs those derivatives at each stage. Both films run "
                     "at the same speed. This one uses 49 saved snapshots and follows the merger longer.",
                     cue="The mint outlines mark apparent horizons. The common surface is unresolved "
                     "at t = 19.11 and first detected at 19.60. Its measured area grows from "
                     f"{meta['solutions'][40]['area']:.2f} to {meta['solutions'][-1]['area']:.2f}. "
                     "Snapshot spacing limits the timing comparison. The graph shows local "
                     "curvature, including the near field.")
    for grid, name in [(False, "movies"), (True, "mesh")]:
        encode(output/name/(entry["id"]+".mp4"), frames(meta, a, grid), fps, len(a["time"]))
    (output/"mesh"/(entry["id"]+".json")).write_text(
        json.dumps(entry, ensure_ascii=False, allow_nan=False, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--fps", default="10")
    render(**vars(parser.parse_args()))
