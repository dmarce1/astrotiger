"""Three analytic comparisons and the rotating binary. No resampled time steps."""
import argparse
import json
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

from compact_planes import palette, ramp
from mesh_movies import encode
from slices import GOLD, GRID, MINT, MUTED, WHITE, label

INK = "#080e1b"
COLD = palette(["060d1e", "123563", "087691", "4cbab4", "ffe497", "fff9dd"])
HEAT = palette(["080e1b", "1f2656", "642575", "d34560", "ff923b", "fff2aa"])
SIGNED = palette(["42ddd9", "136f98", "132952", "0b1021", "592142", "d65359", "ffcd75"])
META = {
    "sedov": ("sedov_3d_amr", "A blast that slows by a power law", "Hydrodynamics", "sedov_front"),
    "alfven": ("alfven_wave_3d_amr", "One turn of a magnetic wave", "Magnetohydrodynamics", "alfven_turn"),
    "jeans": ("jeans_stable_unstable", "The line between sound and collapse", "Self-gravity", "jeans_pair"),
    "binary": ("synchronized_binary_driven_amr", "First contact? · Adaptive grid", "Self-gravity", "binary"),
}


class Run:
    def __init__(self, path, cube=False, magnetic=False):
        self.path, self.cube, self.magnetic = path, cube, magnetic
        rows = np.genfromtxt(path/"log.csv", names=True, delimiter=",")
        for k in rows.dtype.names:
            if not np.all(np.isfinite(rows[k])):
                raise ValueError(k)
            setattr(self, k, rows[k])
        self.n = int(self.width[0])
        t = self.time
        if (t[0] != 0 or not np.all(np.diff(t) > 0) or not np.all(np.diff(self.step) > 0)
                or not np.all(self.width == self.n)
                or not np.allclose(t, np.linspace(0, t[-1], len(t)), rtol=1.e-12, atol=1.e-15)):
            raise ValueError("Inconsistent physical times")
        if cube and not np.allclose(self.mass, self.mass[0], rtol=1.e-9, atol=0):
            raise ValueError("Mass drift")
        if magnetic and max(self.divB.max(), self.jump.max()) > 1.e-8:
            raise ValueError("Magnetic constraint failure")
        print(path, "samples", len(t), "steps", self.step[-1], "cells", self.leaves.min(), self.leaves.max(),
              "changes", self.changes[-1], "last time", self.time[-1])

    def plane(self, i):
        p = self.path/f"{i}.bin"
        a = np.fromfile(p, "<f4", offset=8 if self.cube else 0).reshape(-1, self.n, self.n)
        if self.cube and np.fromfile(p, "<f8", 1)[0] != self.time[i]:
            raise ValueError("Mistimed plane")
        if self.magnetic:
            b = np.fromfile(str(p)+".bx", "<f4", offset=8).reshape(self.n, self.n)
            a = np.stack([a[0], a[1], b, a[2]])
        if not np.isfinite(a).all() or np.any(a[-1] < 0):
            raise ValueError("Invalid or incomplete slice")
        return a


def linework(image, levels, maximum):
    # A coarse pixel footprint contains 2**(maximum-level) fine pixels per side.
    n = len(levels)
    unit = 2**(maximum-levels.astype(int))
    y, x = np.indices((n, n))
    if np.any(unit < 1) or np.any(levels != levels.astype(int)):
        raise ValueError("Invalid refinement level")
    edges = np.rint(np.linspace(0, image.width-1, n+1)).astype(int)
    layer = Image.new("RGBA", image.size)
    d = ImageDraw.Draw(layer)
    for j, i in zip(*np.where((x % unit == 0) & (y % unit == 0))):
        s = unit[j, i]
        if not np.all(unit[j:j+s, i:i+s] == s):
            raise ValueError("Invalid leaf footprint")
        pen = (255, 255, 255, 75) if s == 1 else (110, 233, 255, 162)
        d.rectangle((edges[i], edges[n-j-s], edges[i+s], edges[n-j]), outline=pen, width=min(2, s))
    image.paste(layer, mask=layer)


def field(data, size, table, lo, hi, levels=None, maximum=1):
    rgb = table[np.clip(1023*(data[::-1]-lo)/(hi-lo), 0, 1023).astype(int)]
    im = Image.fromarray(rgb).resize((size, size), Image.Resampling.NEAREST)
    if levels is not None:
        linework(im, levels, maximum)
    return im


def streamlines(panel, bx, by):
    # Integrate dy/dx on the periodic cut, avoiding an unphysical join at the seam.
    if bx.min() <= 0:
        raise ValueError("Non-monotonic projected field line")
    n, w = len(bx), panel.width
    def slope(x, y):
        a, b = n*x-.5, n*y-.5
        i, j = int(np.floor(a)), np.floor(b).astype(int)
        u, v = a-i, b-j
        def sample(z):
            left = (1-v)*z[j%n, i%n]+v*z[(j+1)%n, i%n]
            right = (1-v)*z[j%n, (i+1)%n]+v*z[(j+1)%n, (i+1)%n]
            return (1-u)*left+u*right
        return sample(by)/sample(bx)
    tx = np.linspace(0, 1, 129)
    ys = np.empty((len(tx), 11))
    ys[0] = np.arange(11)/11
    dx = tx[1]
    for k, x in enumerate(tx[:-1]):
        ys[k+1] = ys[k] + dx*slope(x+dx/2, ys[k]+dx*.5*slope(x, ys[k]))
    d = ImageDraw.Draw(panel, "RGBA")
    for path in ys.T:
        for offset in range(int(path.max())+1):
            points = list(zip(w*tx, w*(1+offset-path)))
            d.line(points, (2, 12, 27, 115), 4)
            d.line(points, (246, 251, 255, 208), 2)


def plate(section, title, t, end, mesh, fixed=False):
    im = Image.new("RGB", (1440, 810), INK)
    d = ImageDraw.Draw(im)
    label(d, 48, 43, section.upper(), 19, MINT, bold=True)
    label(d, 48, 95, title, 38, bold=True)
    label(d, 1392, 47, t, 26, WHITE, "rm", True)
    label(d, 1392, 94, ("Solver grid" if fixed else "AMR mesh") if mesh else end,
          20, MUTED, "rm")
    d.line((48, 133, 1392, 133), GRID, 2)
    return im, d


def timeline(d, box, t, i, title, series, low, high, unit="Time"):
    x1, y1, x2, y2 = box
    label(d, x1, y1-39, title, 22, bold=True)
    x = x1+(x2-x1)*t/t[-1]
    for f in (0., .5, 1.):
        y = y2-(y2-y1)*f
        d.line((x1, y, x2, y), GRID, 2)
        label(d, x1-12, y, f"{low+(high-low)*f:.3g}", 17, MUTED, "rm")
        label(d, x1+(x2-x1)*f, y2+25, unit if f == .5 else f"{f*t[-1]:.3g}",
              17, MUTED, "mm")
    d.line((x[i], y1, x[i], y2), MUTED)
    for (values, color, guide) in series:
        y = y2-(y2-y1)*(np.array(values)-low)/(high-low)
        pts = list(zip(x, y))
        if guide:
            for a in range(0, len(t), 4):
                d.line(pts[a:a+3], color, 3)
        else:
            d.line(pts[:i+1], color, 3)
            d.ellipse((x[i]-5, y[i]-5, x[i]+5, y[i]+5), color)


def chart(title, url, desc, t, label, curves):
    return dict(title=title, source=url, description=desc, xlabel="Time", ylabel=label, x=t.tolist(),
                series=[dict(label=k, y=y.tolist()) for k, y in curves])

def cube(run, info):
    wave = run.magnetic
    t, n = run.time, run.n
    time = t[-1]
    y, x = np.indices((n, n))
    radius = np.hypot(x+.5-n/2, y+.5-n/2)
    bins = radius.astype(int)
    counts = np.bincount(bins.ravel())
    xy, measured, guides = [], [], []
    previous, changes = None, 0
    # Intersect the central plane on its positive side, consistently with Slice.
    for i in range(len(t)):
        a = run.plane(i)
        l = a[-1].astype(int)
        changes += int(previous is not None and not np.array_equal(l, previous))
        previous = l
        if wave:
            bz, by, bx = a[:-1, n//2, n//2]
            v = (by-bx)/np.sqrt(2)
            w = (2*bz-bx-by)/np.sqrt(6)
            xy.append((v, w))
            measured.append(v)
            h = 2**(1-l[n//2, n//2])/n
            guides.append(.1*np.sinc(h)**3*np.sin(2*np.pi*(1.5+1.5*h-np.sqrt(3)*t[i])))
        else:
            # Density ridge on the central plane, with half-bin centering.
            profile = np.bincount(bins.ravel(), weights=a[0].ravel())/np.maximum(counts, 1)
            measured.append((profile.argmax()+.5)/n if i and profile.max()>1.01 else 0)
            guides.append(1.15*t[i]**.4)
    if not changes or not run.changes[-1]:
        raise ValueError("No moving refinement visible")
    print("visible changes", changes, "endpoint", measured[-1], guides[-1])
    measured, guides = np.array(measured), np.array(guides)
    info.update(detail=f"3D AMR · {n//2}³ base · {n}³ finest equivalent · {int(run.changes[-1])} mesh changes",
                meshNote=f"Actual cell faces on the upper central slice. Cyan lines mark coarse cells. "
                         f"The fine footprint changes between {changes} successive frame pairs.")
    if wave:
        if not np.isclose(time*np.sqrt(3), 1, atol=1.e-12, rtol=0):
            raise ValueError("Expected exactly one period")
        data = np.asarray(xy)
        source = "https://arxiv.org/pdf/astro-ph/0501557#page=22"
        info.update(description="A circularly polarized Alfvén wave travels along the diagonal of a periodic cube. "
                    "Magnetic tension pulls the fluid sideways. White curves follow the in-plane field projection. "
                    "The color gives the component through the slice, minus its uniform background.",
                    cue="The dot follows both transverse components in the cell just above the center. "
                        "Compare the trace with the ideal pointwise circle. A band of refinement follows the predicted crest. "
                        "The theory chart averages the exact wave over the changing probe cell.",
                    chart=chart("A full period at the center", source, "The finite-volume comparison uses the actual "
                                "cell width at each sample. The mesh changes the probe volume.", t, "Transverse B₁",
                                [("Exact mean", guides), ("Measured", measured)]))
        print("return error", np.linalg.norm(data[-1]-data[0]), "max divergence", max(run.divB))
    else:
        keep = guides > 4/n
        if keep.sum() < 3 or guides[-1] >= .48:
            raise ValueError("Insufficient times clear of deposit and box faces")
        info.update(description="An instantaneous release of energy launches a spherical shock into uniform, cold gas. "
                    "As the shock sweeps up more mass, its radius grows more slowly. Color shows density relative to the undisturbed gas.",
                    cue="The gold ring follows the point-explosion prediction. The turquoise curve tracks the densest radial bin. "
                    "A finite source and a broadened shock offset the density ridge from the ideal discontinuity.",
                    chart=chart("Sedov–Taylor expansion", "https://arxiv.org/pdf/0901.4107#page=40",
                                "Unit energy and density, γ = 5/3. The guide uses R ≃ 1.15 t²⁄⁵. Compare after R exceeds "
                                "four fine cells and before the wave touches a wall.", t[keep], "Radius",
                                [("Similarity", guides[keep]), ("Density ridge", measured[keep])]))
    def render(i, mesh):
        a = run.plane(i)
        im, d = plate(info["field"], info["title"], f"t = {t[i]:.5f}",
                      f"{int(run.leaves[i]):,} leaf cells", mesh)
        z = a[0]-1/np.sqrt(3) if wave else a[0]
        limits, table = ((-.1, .1), SIGNED) if wave else ((0, 3), HEAT)
        panel = field(z, 576, table, *limits, a[-1] if mesh else None)
        if wave:
            streamlines(panel, a[2], a[1])
            im.paste(panel, (48, 165))
            shift = 288 * 2**(1-int(a[-1,n//2,n//2]))/n
            d.ellipse((332+shift, 449-shift, 340+shift, 457-shift), fill=GOLD)
            label(d, 729, 198, "Transverse magnetic field", 24, bold=True)
            label(d, 1392, 198, f"{t[i]/time:.2f} period", 22, MINT, "rm")
            cx, cy, r = 874, 400, 124
            d.line((cx-r-14, cy, cx+r+14, cy), GRID, 2)
            d.line((cx, cy-r-14, cx, cy+r+14), GRID, 2)
            d.ellipse((cx-r, cy-r, cx+r, cy+r), outline=GOLD, width=2)
            points = [(cx+10*r*u, cy-10*r*v) for u, v in data[:i+1]]
            d.line(points, MINT, 4)
            u, v = points[-1]
            d.line((cx, cy, u, v), WHITE, 2)
            d.ellipse((u-6, v-6, u+6, v+6), MINT)
            label(d, 1060, 326, "Ideal radius    0.100", 23, GOLD)
            label(d, 1060, 399, f"B₁    {data[i,0]:+.4f}", 23, MINT)
            label(d, 1060, 450, f"B₂    {data[i,1]:+.4f}", 23, MINT)
            timeline(d, (758, 621, 1374, 742), t, i, "Probe cell   /   B₁", [(guides,GOLD,True),
                     (measured,MINT,False)], -.105, .105)
        else:
            im.paste(panel, (48, 165))
            r = 576*guides[i]
            if r > 0:
                d.ellipse((336-r, 453-r, 336+r, 453+r), outline=GOLD, width=2)
            label(d, 730, 215, "Shock radius", 29, bold=True)
            label(d, 730, 310, f"{measured[i]:.3f}", 58, MINT, bold=True)
            label(d, 1050, 310, f"{guides[i]:.3f}", 58, GOLD, bold=True)
            label(d, 730, 379, "Density ridge", 23, MINT)
            label(d, 1050, 379, "1.15 × t²⁄⁵", 23, GOLD)
            timeline(d, (758, 518, 1374, 742), t, i, "Radius   /   box width",
                     [(guides,GOLD,True), (measured,MINT,False)], 0, np.ceil(10*max(max(guides), max(measured)))/10)
        ramp(im, table, 48, 764, 135, 10)
        label(d, 205, 769, "Bz − mean     −0.10 to +0.10" if wave else "Density     0 to 3", 19, MUTED)
        return im
    return render


def pair(a, b, binary, info):
    n, t = a.n, a.time
    if a.n != b.n or not np.array_equal(t, b.time):
        raise ValueError("The comparison requires matched samples")
    if binary:
        scale = max(a.peak.max(), b.peak.max())
        curves = [r.separation for r in (a, b)]
        if not np.array_equal(a.plane(0), b.plane(0)) or not b.torque[-1] < 0 or a.torque[-1]:
            raise ValueError("Expected identical seed and negative driving only on the right")
        if min(a.changes[-1], b.changes[-1]) < 1:
            raise ValueError("No accepted mesh change")
        ratio = abs(b.dJ[-1]/b.torque[-1])
        def budget(r):
            mass_out = r.dm[-1] + r.mass[0] - r.mass[-1]
            j_out = r.dJ[-1] + r.J[0] + r.torque[-1] - r.J[-1]
            return (f"outgoing mass {mass_out:.5g}, outgoing J {j_out:.5g}, angular error {r.dJ[-1]:+.6g}, "
                    f"cumulative |ΔJ| from frame projection {r.frame_projection[-1]:.3g}, "
                    f"raw energy change {r.raw[-1]:+.10g}, thermal repairs {r.repair[-1]:+.10g}, "
                    f"remaining energy error {r.energy[-1]:+.3g}.")
        info.update(original="synchronized_binary_driven",
                    detail=f"Diagnostic · AMR fluid {n//2}³–{n}³ · Fixed James gravity · {t[-1]:g} orbit",
                    description="Two stars begin in a synchronized orbit. The left run is undriven. "
                    "The right run removes angular momentum at 1% per initial orbit. Both use the same "
                    "rotating frame prescription and the same initial stars. The view follows the equatorial plane.",
                    cue="Compare the density around the narrow gap. Motion in both panels can come from "
                    "initial adjustment. This short interval does not establish contact or mass transfer. "
                    f"Both panels share a logarithmic density scale. At the endpoint the driven run’s "
                    f"angular momentum error is {ratio:.1f} times the imposed loss.",
                    chart=dict(title="Applied torque and angular momentum error", xlabel="Initial orbits",
                               ylabel="Change / initial J (%)", x=t.tolist(),
                               source="https://arxiv.org/abs/2101.08226",
                               description=("Angular error includes boundary losses and subtracts the integrated torque. "
                                            f"The driven run removes {abs(b.torque[-1]):.5g} in code units. "
                                            f"Without driving we measure {budget(a)} "
                                            f"With driving we measure {budget(b)}"),
                               series=[dict(label=label, y=(100*v/b.J[0]).tolist()) for label, v in
                                       [("Imposed", b.torque), ("Driven error", b.dJ), ("Control error", a.dJ)]]),
                    meshNote=f"Actual {n//2}³ to {n}³ adaptive fluid leaves. Cyan shows coarse cells, white shows fine cells. "
                    f"Recorded {int(a.changes[-1])} control and {int(b.changes[-1])} driven layout changes. "
                    f"Gravity uses a fixed {n}³ lattice with isolated James boundaries.")
    else:
        curves = [r.sine/r.sine[0] for r in (a, b)]
        truth = [np.cos(np.pi*np.sqrt(3)*t), np.exp(np.pi*np.sqrt(5)*t)]
        if not np.allclose(a.plane(0), b.plane(0), atol=1.e-12, rtol=0):
            raise ValueError("Initial Jeans densities differ")
        gain = 16.  # Set the shoulder below the initial amplitude on both panels.
        scale = np.arcsinh(gain*truth[1][-1])
        info.update(detail=f"Euler–Poisson · Matched {n}³ periodic boxes · One sound-mode period",
                    description="Gravity competes with pressure in two gases. The same tiny density ripple travels "
                    "across the left box, while stronger gravity amplifies it on the right. The starting velocities "
                    "are chosen for a traveling wave and a growing mode respectively.",
                    cue="Watch the stripes move on the left and deepen on the right. Both panels use the same "
                    "signed color scale, asinh of 16 times the contrast in parts per million. Each plot tracks the sine component of the original wave. "
                    "The right axis is logarithmic. Gold dashes show linear theory.",
                    meshNote=f"The actual uniform {n}³ finite-volume cells on the first layer above z = 0. "
                    "Both panels show the same slice and use the same spatial resolution.",
                    chart=chart("Jeans instability", "https://arxiv.org/pdf/2012.01340#page=14",
                                "Amplitude relative to the initial sine component. With sound speed one and "
                                "wavenumber 2π, the growth rate is π√5 in the stronger gravitational field.",
                                t, "Amplitude ratio", [("Linear theory", truth[1]), ("Growing mode", curves[1])]))
        if np.any(curves[1] <= 0):
            raise ValueError("Unresolved Jeans growth")
        print("stable sine and cosine at end", curves[0][-1], a.cosine[-1]/a.sine[0],
              "growth", curves[1][-1], "theory", truth[1][-1])
    def render(i, mesh):
        stamp = f"{t[i]:.5f} orbit" if binary else f"t = {t[i]:.4f}"
        section = f"Diagnostic · {t[-1]:g} orbit · AMR fluid · Fixed James gravity" if binary else info["field"]
        im, d = plate(section, info["title"], stamp,
                      "Log density" if binary else "Density contrast", mesh, not binary)
        for k, r in enumerate((a, b)):
            left = 48+695*k
            z, l = r.plane(i)
            if binary:
                name = "No driving" if not k else "Angular momentum loss"
                if np.min(z) <= 0:
                    raise ValueError("Missing gas density")
                panel = field(np.log10(z), 432, COLD, -6, np.log10(scale), l if mesh else None)
                value = f"{int(r.leaves[i]):,} cells"
            else:
                name = ("Traveling wave" if not k else "Growing wave")
                panel = field(np.arcsinh(gain*1.e6*z), 432, SIGNED, -scale, scale, l if mesh else None, 0)
                value = f"G = {('0.25','2.25')[k]} π"
            label(d, left, 175, name, 23, MINT if not k else GOLD, bold=True)
            label(d, left+644, 175, value, 19, MUTED, "rm")
            im.paste(panel, (left, 211))
            x = left+458
            if binary:
                label(d, x, 260, "Separation", 19, MUTED)
                label(d, x, 309, f"{curves[k][i]:.5f}", 29, bold=True)
                label(d, x, 404, "Applied ΔJ / J₀", 18, MUTED)
                label(d, x, 448, f"{100*r.torque[i]/r.J[0]:+.4f}%", 23, bold=True)
                label(d, x, 547, "Density", 18, MUTED)
                ramp(im, COLD, x, 577, 169, 10)
                label(d, x, 614, "10⁻⁶", 16)
                label(d, x+169, 614, f"{scale:.2g}", 16, anchor="rm")
                label(d, left, 708, "Change in separation", 20, MUTED)
                label(d, left+644, 708, f"{100*(curves[k][i]/curves[k][0]-1):+.5f}%", 25, WHITE, "rm", True)
                label(d, left, 754, "Angular momentum error  /  initial J", 19, MUTED)
                label(d, left+644, 754, f"{100*r.dJ[i]/r.J[0]:+.5f}%", 23, GOLD, "rm", True)
            else:
                label(d, x, 265, "Mode / initial", 18, MUTED)
                label(d, x, 313, f"{curves[k][i]:+.4g}", 31, MINT, bold=True)
                label(d, x, 414, "Linear theory", 18, MUTED)
                label(d, x, 459, f"{truth[k][i]:+.4g}", 27, GOLD, bold=True)
                ramp(im, SIGNED, x, 560, 166, 12)
                label(d, x, 602, "Rare", 16)
                label(d, x+166, 602, "Dense", 16, anchor="rm")
                y = np.log10(curves[k]) if k else curves[k]
                pred = np.log10(truth[k]) if k else truth[k]
                limits = (0, 4) if k else (-1.1, 1.1)
                timeline(d, (left+52, 687, left+635, 767), t, i, "",
                         [(pred,GOLD,True), (y,MINT,False)], *limits, unit="Time · log₁₀ amplitude" if k else "Time")
        d.line((719,166,719,770), GRID, 2)
        return im
    return render


def make(case, root, output):
    key, title, sector, idea = META[case]
    info = dict(id=key, title=title, field=sector, idea=idea, premiere=True, adaptive=key.endswith("_amr"))
    if case in ("alfven", "sedov"):
        a = Run(root/case, cube=True, magnetic=case == "alfven")
        render = cube(a, info)
    else:
        names = ("control", "driven") if case == "binary" else ("jeans_stable", "jeans_unstable")
        a, b = (Run(root/name) for name in names)
        render = pair(a, b, case == "binary", info)
    count = len(a.time)
    for mesh, folder in ((False, "movies"), (True, "mesh")):
        encode(output/folder/(key+".mp4"), (render(i, mesh) for i in range(count)), "10", count)
    (output/"mesh"/(key+".json")).write_text(json.dumps(info, indent=2, allow_nan=False, ensure_ascii=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=META)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    make(**vars(parser.parse_args()))
