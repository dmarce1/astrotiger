"""Diagnostic views of the accepted Euler–Poisson updates, sampled by physical time."""

import numpy as np
from PIL import Image

from charts import limits, plot
from slices import BLUE, GOLD, MINT, MUTED, WHITE, canvas, field, label


def history(folder, case, n, end):
    h = np.genfromtxt(folder / f"{case}.csv", delimiter=",", names=True)
    if not (h.size > 2 and np.all(h["n"] == n) and h["time"][0] == 0
            and np.all(np.diff(h["time"]) > 0) and abs(h["time"][-1]-end) < 1.e-10
            and np.array_equal(h["step"], np.arange(len(h)))
            and all(np.isfinite(h[key]).all() for key in h.dtype.names)):
        raise ValueError(f"Incomplete {case} diagnostics")
    if np.max(np.abs(h["mass"]+h["mass_out"]-h["mass"][0])) > 1.e-8*h["mass"][0]:
        raise ValueError("Mass budget error")
    return h


def section(folder, name, row):
    n = int(row["n"])
    file = folder / f"{name}.{int(row['step'])}.xy.bin"
    with file.open("rb") as f:
        t, = np.fromfile(f, dtype="<f8", count=1)
        a = np.fromfile(f, dtype="<f4").reshape(3, n, n)
    if t != row["time"] or not np.isfinite(a).all() or a[0].min() <= 0:
        raise ValueError(f"Invalid {file}")
    return a


def nearest(h, t):
    return int(np.argmin(np.abs(h["time"]-t)))


def rebound(folder, n=64, end=1.):
    h = history(folder, "evrard", n, end)
    shells = np.genfromtxt(folder/"evrard_shells.csv", delimiter=",", names=True).reshape(len(h), n//2)
    if not (np.all(shells["time"] == h["time"][:, None]) and np.all(shells["entropy"] > 0)):
        raise ValueError("Invalid radial profiles")
    radial = np.fromfile(folder / "radial.bin", dtype=[("time","<f8"),("data","<f4",(3,1024))])
    if not (len(radial) == 145 and radial["time"][0] == 0 and radial["time"][-1] == end
            and np.all(np.diff(radial["time"]) > 0) and np.all(np.isfinite(radial["data"]))):
        raise ValueError("Incomplete spherical reference")
    rho, velocity, entropy = radial["data"].transpose(1,0,2)
    if np.min(entropy) <= 0 or np.min(rho) <= 0:
        raise ValueError("Invalid reference fields")
    # Follow the strongest compression in the inner cloud. The entropy
    # increase on its downstream side distinguishes a shock from infall.
    front = 1 + np.argmax(-np.diff(velocity[:, :384],axis=1),axis=1)
    j = np.arange(len(front))
    a = np.maximum(0,front-3)
    b = front+4
    ratio = entropy[j,a] / entropy[j,b]
    jump = velocity[j,a] - velocity[j,b]
    if not (front[-1] > front[-30] and ratio[-1] > 1 and jump[-1] > 0):
        raise ValueError("No propagating entropy jump resolved")
    print(f"Final compression r={front[-1]/512:.5f}, entropy ratio={ratio[-1]:.4f}")
    size = 498
    coord = (np.arange(size)+.5)/size * 2 - 1
    ring = (512*np.hypot(coord[:,None], coord[None,:])).astype(int)
    r = (np.arange(512)+.5)/512
    for k, t in enumerate(radial["time"]):
        i = nearest(h,t)
        # Show the same radius interval throughout the collapse. No
        # substitution of interpolated states for the Cartesian samples.
        image, draw = canvas("Gravity’s rebound", "AstroTiger   /   Evrard collapse", t)
        blend = np.clip((t-.52)/.1, 0., 1.)
        # Take the logarithm once per shell before expanding to screen pixels.
        if blend < 1:
            density = field(np.log10(rho[k])[ring], 3.1, (size,size), "inferno", -4)
        if blend > 0:
            vr = field(velocity[k][ring], 1.5, (size,size), "RdBu_r", -1.5)
        section_view = (density if blend == 0 else vr if blend == 1
                        else Image.blend(density, vr, float(blend)))
        image.paste(section_view, (55, 151))
        title = "Gas density   ·   log scale" if not blend else ("Radial velocity" if blend == 1
                 else "Density  →  radial velocity")
        label(draw, 55, 121, title, 21, WHITE, bold=True)
        if blend == 1:
            label(draw, 553, 121, "Inward", 17, BLUE, "rm")
            label(draw, 464, 121, "Outward", 17, "#ff8785", "rm")
        for top, title, values, variable, bounds in (
            (168,"Radial velocity",velocity,"v_r",(-2.2,.6)),
            (444,"Entropy proxy   ·   P / ρ^(5/3)",entropy,"entropy",(0.,.6))):
            bottom = top+137
            plot(draw,(717,top,1201,bottom),title,r,1.,[("",MINT,values[k,:512])],bounds,"Radius")
            # The chart has fixed limits. Do not draw out-of-range or exterior cells.
            for cell in shells[i,:n//4]:
                value = cell[variable]
                if bounds[0] <= value <= bounds[1]:
                    x = 717+484*cell["r"]
                    y = bottom-137*(value-bounds[0])/(bounds[1]-bounds[0])
                    draw.ellipse((x-4,y-4,x+4,y+4), GOLD)
        if jump[k] > .25 and ratio[k] > 1.15:
            radius = front[k]/512
            label(draw, 553, 669, f"Shock   r ≈ {radius:.3f}", 18, WHITE, "rm")
            for top in [168,444]:
                x = 717+484*radius
                draw.line((x,top,x,top+137), MUTED, 1)
        label(draw, 55, 694, "Spherical section and curves   ·   1,024 shells", 17, MINT)
        label(draw, 529, 694, f"Dots   ·   {n}³ grid at t = {h['time'][i]:.3f}", 17, GOLD)
        yield image


def binary(folder, n=64, end=.025):
    names = ("control", "driven")
    runs = [history(folder, mode, n, end) for mode in names]
    reference, forced = runs
    if not (np.array_equal(section(folder, "control", reference[0]), section(folder, "driven", forced[0]))
            and np.all(reference["dJ_drive"] == 0) and forced["dJ_drive"][-1] < 0):
        raise ValueError("Expected identical initial states and one imposed torque")
    series = []
    for data in runs:
        delta = data["donor_mass"] - data["donor_mass"][0] + data["donor_out"] + data["net_transfer"]
        if np.max(np.abs(delta)) >= 1.e-8:
            raise ValueError("Mass transfer budget failed")
        series.append(100*data["net_transfer"]/data["donor_mass"][0])
        print("Final plane flux fraction, angular defect, imposed torque",
              series[-1][-1]*.01, data["J_defect"][-1], data["dJ_drive"][-1])
    line_range = limits(np.concatenate(series))
    initial = section(folder, "control", reference[0])[0]
    peak = np.log10(max(h["rho_max"].max() for h in runs))
    colors = (BLUE, GOLD)
    size = 367
    p = ((np.arange(size)+.5)/size-.5)*2.18
    for t in np.linspace(0., end, 145):
        image, draw = canvas("First contact?", f"AstroTiger   /   {n}³    ·    Initial orbital periods", t)
        indices = [nearest(data, t) for data in runs]
        angle = -.02*np.pi*max(0., 1.-t/.02)**2
        # The camera is shared. Once locked, the one-dimensional axes
        # broadcast directly without allocating two full coordinate planes.
        if angle:
            c, s = p*np.cos(angle), p*np.sin(angle)
            dx, dy = c[None,:]+s[:,None], c[:,None]-s[None,:]
        else:
            dx, dy = p[None,:], p[:,None]
        weight = float(np.clip((t-.012)/.006, 0., 1.))
        for k, (case, data, i) in enumerate(zip(names, runs, indices)):
            row = data[i]
            rho, _, _ = section(folder, case, row)
            x, y = 48+k*407, 152
            label(draw, x, 121, ("Unforced", "Driven")[k], 21, colors[k], bold=True)
            label(draw, x+size, 121, f"t = {row['time']:.4f}", 17, MUTED, "rm")
            # Sample the XY field in a turning camera frame, then lock to the stars.
            ux = dx + row["axis"]
            ix = np.clip((ux/row["h"]+n/2).astype(int), 0, n-1)
            iy = np.clip((dy/row["h"]+n/2).astype(int), 0, n-1)
            if weight < 1:
                view = np.log10(rho)[iy, ix]
                view[(np.abs(ux) > 1.25) | (np.abs(dy) > 1.25)] = -5
                density = field(view, peak, (size, size), "inferno", -5)
            if weight > 0:
                change = field(np.log2(rho / initial)[iy, ix], 1., (size, size), "RdBu_r", -1.)
            panel = (density if weight == 0 else change if weight == 1
                     else Image.blend(density, change, weight))
            image.paste(panel, (x,y))
            if angle == 0:
                split = x+size*(.5+(row["face_x"]-row["axis"])/2.18)
                for yp in range(y, y+size, 13):
                    draw.line((split,yp,split,yp+6), MINT, 2)
            label(draw, x, 550, f"Separation   {row['separation']:.7f}", 19, colors[k])
            label(draw, x, 585, f"Net crossing   {series[k][i]:+.4g}% of donor", 17, WHITE)
        # The density here is the driven slice in the original rotating frame.
        split = int(round(row["face_x"]/row["h"])) + n//2
        half = n//8
        xy = np.s_[n//2-half:n//2+half, split-half:split+half]
        near = field(np.log10(rho[xy]), peak, (192,192), "inferno", -5)
        image.paste(near, (943, 149))
        draw.line((1039, 149, 1039, 341), MINT, 2)
        label(draw, 1039, 121, "Driven   ·   near initial L1", 19, GOLD, "mm", True)
        left, right, top, bottom = 934, 1216, 421, 566
        plot(draw, (left,top,right,bottom), "Net crossing (% of donor)", [], end, [], line_range,
             "Initial orbital periods")
        for k, (data,i) in enumerate(zip(runs,indices)):
            points = [(left+(right-left)*time/end,
                       bottom-(bottom-top)*(v-line_range[0])/(line_range[1]-line_range[0]))
                      for time,v in zip(data["time"][:i+1],series[k][:i+1])]
            if len(points) > 1:
                draw.line(points, colors[k], 3)
        if weight == 0:
            caption = "Gas density on a log scale    ·    The inset stays on the initial L1 region."
        elif weight == 1:
            caption = "Density relative to start     /     Blue   ≤ ½     ·     White   1     ·     Red   ≥ 2"
        else:
            caption = "Gas density   →   change from the initial density"
        label(draw, 48, 637, caption, 18, MUTED)
        label(draw, 48, 693, "Driven torque    −1% per orbit    ·    Fixed plane includes atmosphere", 18, MUTED)
        yield image
