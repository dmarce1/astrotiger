"""Render synchronized central planes from both runs of carbuncle.sh."""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np
from PIL import Image, ImageDraw

from compact_planes import palette, ramp
from mesh_movies import encode
from slices import GOLD, MINT, MUTED, WHITE, label

N, DURATION, STRIDE = 61, 16, 16
MID, DR = N//2, 1.25/N
PROBE = int(np.argmin(abs((np.arange(N)+.5)*DR-.12)))
RADIUS = 1+(PROBE+.5)*DR
STEM = "carbuncle_mach20"
W, H = 744, 456
INK, ROCK, EDGE = "#080f1e", "#24334a", "#30415a"
OFF, ON = "#ffa569", MINT
# Both sides share the same density transfer function for the whole film.
COLORS = palette(["131e43", "213571", "35488b", "693d8a", "993971",
                  "c73e56", "ee633c", "ffb84a", "fff6b0", "ffffff"])
LOW, HIGH = 1., 5.5


def read(folder, mode):
    base = folder/mode
    count = 1+DURATION*4*N//STRIDE
    data = np.fromfile(base.with_suffix(".planes"), "=f8").reshape(count, 2+(N+2)*N)
    time, pressure = data[:, 0], data[:, 1]
    rho = data[:, 2:].reshape(count, N+2, N)
    if not np.isfinite(data).all() or np.min(data[:, 1:]) <= 0:
        raise ValueError(f"Bad physical state in {mode}")
    np.testing.assert_allclose(time, np.arange(count)*STRIDE/(4*N), atol=1.e-14, rtol=0)
    trace = np.genfromtxt(base.with_suffix(".csv"), names=True, delimiter=",")
    np.testing.assert_allclose(trace["time"], np.arange(65)/4)
    np.testing.assert_allclose(trace["nose_p"][::16], pressure[::N], rtol=1.e-13)
    balance = max(abs(trace["mass_error"]).max(), abs(trace["energy_error"]).max())
    if not (balance < 1.e-10 and trace["min_thermal_fraction"].min() > .001):
        raise ValueError(f"Check conservation and thermal resolution in {mode}")
    # Compare the recorder with the benchmark's independent final full dump.
    u = np.memmap(base.with_suffix(".bin"), mode="r", dtype="=f8").reshape(N, N, N, 6)
    np.testing.assert_array_equal(rho[-1, :N], u[:, MID, :, 3])
    np.testing.assert_array_equal(rho[-1, N:], u[MID, [MID-1, MID+1], :, 3])
    ref = u[MID, MID, 0]
    np.testing.assert_allclose(pressure[-1], 2/3*(ref[4]-.5*(ref[:3] @ ref[:3])/ref[3]),
                               rtol=1.e-12)
    neighbors = rho[:, [MID-1, MID+1, N, N+1], PROBE].mean(axis=1)
    spike = 100*(rho[:, MID, PROBE]/neighbors-1)
    print(mode, "axis excess (%)", spike[-1], "nose pressure", pressure[-1],
          "peak conservation error", balance, "density range", rho.min(), rho.max())
    return time, pressure, rho, spike


def geometry():
    """Intersect actual corner rays at beta = ±half a cell with the z = 0 plane."""
    # At z = 0 each of these edges is halfway between the two symmetric vertices.
    a = np.tan(np.pi/3*(2*np.arange(N+1)/N-1))
    norm = np.sqrt(1+a*a+np.tan(np.pi/(3*N))**2)
    x = (1+DR*np.arange(N+1)[None, :])/norm[:, None]
    scale = W/.87
    xy = np.rint(np.stack(((x-.76)*scale, H/2-x*a[:, None]*scale), axis=2)).astype(int)
    cells = Image.new("I", (W, H), N*N)
    net = Image.new("RGBA", (W, H))
    draw, grid = ImageDraw.Draw(cells), ImageDraw.Draw(net)
    for j in range(N):
        for k in range(N):
            quad = xy[[j, j+1, j+1, j], [k, k, k+1, k+1]]
            draw.polygon([tuple(p) for p in quad], j*N+k)
    for lines in (xy, xy.transpose(1, 0, 2)):
        for i, line in enumerate(lines):
            grid.line([tuple(p) for p in line], (222, 248, 255, 120 if i % 4 == 0 else 60))
    boundary = [tuple(p) for p in xy[:, 0]]
    center = tuple(np.rint(xy[MID:MID+2, PROBE:PROBE+2].mean(axis=(0, 1))).astype(int))
    return np.asarray(cells), net, boundary, center


def paint(rho, geom, mesh):
    cells, net, boundary, (x, y) = geom
    index = np.clip((rho[:N]-LOW)*(1023/(HIGH-LOW)), 0, 1023).astype(int)
    colors = np.empty((N*N+1, 3), dtype="uint8")
    colors[:-1] = COLORS[index.ravel()]
    colors[-1] = tuple(bytes.fromhex(ROCK[1:]))
    im = Image.fromarray(colors[cells])
    if mesh:
        im.paste(net, mask=net)
    d = ImageDraw.Draw(im)
    d.line(boundary, "#bdcee1", 2)
    label(d, 24, H//2, "Sphere", 21, WHITE, bold=True)
    for r, c in ((13, INK), (11, WHITE)):
        d.ellipse((x-r, y-r, x+r, y+r), outline=c, width=2)
    d.line((W-44, 44, W-143, 44), WHITE, 3)
    d.polygon([(W-152, 44), (W-137, 36), (W-137, 52)], WHITE)
    label(d, W-46, 79, "Mach 20", 19, WHITE, "rm", True)
    return im


def frames(cuts, mesh):
    geom = geometry()
    times = cuts[0][0]
    floor = min(-1., np.floor(min(s.min() for _, _, _, s in cuts)))
    top = max(2., np.ceil(max(s.max() for _, _, _, s in cuts)))
    left, right = 503, 1542
    bottom = 824
    x = left+(right-left)*times/DURATION

    def y(v):
        return bottom-142*(v-floor)/(top-floor)

    base = Image.new("RGB", (1600, 900), INK)
    d = ImageDraw.Draw(base)
    label(d, 44, 51, "Carbuncle instability", 39, WHITE, bold=True)
    label(d, 590, 52, "Mach 20 bow shock   /   61³ cells" + ("   /   grid" if mesh else ""), 25, MUTED)
    d.line((46, 94, 1554, 94), EDGE, 2)
    label(d, 48, 690, "Density on the axis", 26, WHITE, bold=True)
    label(d, 48, 733, f"Excess at r = {RADIUS:.3f} R", 22, MUTED)
    label(d, 48, 768, "relative to four neighbors", 22, MUTED)
    label(d, 48, 824, "ρ / ρ∞", 21, WHITE)
    ramp(base, COLORS, 135, 817, 230, 14)
    label(d, 135, 856, "1", 18, MUTED)
    label(d, 365, 856, "5.5", 18, MUTED, "rm")
    for v in (0., top*.5, top):
        d.line((left, y(v), right, y(v)), EDGE, 2)
        label(d, left-14, y(v), f"{v:g}%", 19, MUTED, "rm")
    for tick in range(0, 17, 4):
        label(d, left+(right-left)*tick/DURATION, 849, str(tick), 19, MUTED, "mm")
    label(d, (left+right)/2, 878, "Flow time   t U∞ / R", 18, MUTED, "mm")
    for i, t in enumerate(times):
        im = base.copy()
        d = ImageDraw.Draw(im)
        label(d, 1554, 52, f"t = {t:.3f}", 27, GOLD, "rm", True)
        d.line((x[i], 677, x[i], bottom), "#8797ab", 1)
        for j, (_, _, rho, excess) in enumerate(cuts):
            offset = (44, 812)[j]
            c = (OFF, ON)[j]
            label(d, offset, 136, ("Correction off", "Correction on")[j], 29, c, bold=True)
            label(d, offset+W, 136, f"{excess[i]:+.2f}%", 28, c, "rm", True)
            im.paste(paint(rho[i], geom, mesh), (offset, 173))
            yy = y(excess[:i+1])
            if i:
                d.line(list(zip(x[:i+1], yy)), c, 4, joint="curve")
            d.ellipse((x[i]-5, yy[-1]-5, x[i]+5, yy[-1]+5), c)
        yield im


def description(off, on):
    # A normal shock followed by isentropic deceleration on the stagnation line.
    gamma, m2 = 5/3, 20**2
    p2 = 1/(gamma*m2)+2*(1-1/m2)/(gamma+1)
    down = (2+(gamma-1)*m2)/(2*gamma*m2-(gamma-1))
    p0 = p2*(1+.5*(gamma-1)*down)**(gamma/(gamma-1))
    return dict(id=STEM, title="Carbuncle instability", field="Hydrodynamics", premiere=True,
                detail="Mach 20 · 61³ cells · HLLC with shock control off and on",
                description="A supersonic wind hits a sphere from the right. A bow shock forms "
                "ahead of the nose. Watch the narrow streak behind the shock on the left. "
                "This artificial density spike is a numerical instability called a carbuncle. "
                "The right panel adds diffusion at strong shocks and along their fronts.",
                cue=f"The circles mark the same cell at r = {RADIUS:.3f} R. At the end, "
                f"its density differs from the mean of four neighbors by {off[3][-1]:+.2f}% "
                f"with the correction off and {on[3][-1]:+.2f}% with it on. "
                "The two runs use identical initial noise, time steps and color scales. "
                "A smooth curved flow can still show a small difference.",
                meshLabel="Solver grid",
                meshNote="The lines trace the actual fixed cell faces where the sphere’s "
                "angular and radial grid cuts the central plane. Every fourth face is brighter.",
                chart=dict(title="Pressure at the nose",
                           description="Along the axis, a normal shock followed by adiabatic, "
                           f"reversible slowing to rest predicts a steady pressure of {p0:.5f}. "
                           "The curves sample the cell next to the sphere through startup. "
                           "This pressure tests a different quantity from the density spike.",
                           source="https://www.grc.nasa.gov/www/k-12/airplane/normal.html",
                           xlabel="Flow time", ylabel="Pressure / (ρ∞ U∞²)", x=off[0].tolist(),
                           series=[dict(label="Steady limit", y=[p0]*len(off[0])),
                                   dict(label="Off", y=off[1].tolist()),
                                   dict(label="On", y=on[1].tolist())]))


def render(folder, output):
    cuts = [read(folder, mode) for mode in ("off", "on")]
    off, on = cuts
    np.testing.assert_array_equal(off[0], on[0])
    np.testing.assert_array_equal(off[2][0], on[2][0])
    if not (off[3][-1] > 5 and abs(on[3][-1]) < 1):
        raise ValueError("Check the shock-control comparison before publishing")
    for grid, subdir in ((False, "movies"), (True, "mesh")):
        path = output/subdir/(STEM+".mp4")
        encode(path, frames(cuts, grid), "15", len(off[0]))
        subprocess.run(["ffmpeg", "-v", "error", "-xerror", "-threads", "1", "-filter_threads", "1",
                        "-hwaccel", "none", "-i", str(path), "-f", "null", "-"], check=True)
    (output/"mesh"/(STEM+".json")).write_text(
        json.dumps(description(off, on), ensure_ascii=False, allow_nan=False, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    render(**vars(parser.parse_args()))
