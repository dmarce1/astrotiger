"""Radiation-driven shell from matching central slices and a whole-volume diagnostic."""

import numpy as np
from PIL import Image

from charts import limits, plot
from slices import GOLD, MINT, MUTED, WHITE, canvas, field, label


def load_shell(folder, n, end):
    paths = sorted(folder.glob("dusty_shell_3d_m1.*.bin"), key=lambda p: int(p.name.split(".")[1]))
    dtype = np.dtype([("t", "<f8"), ("r", "<f8"), ("residual", "<f8"),
                      ("rho", "<f4", (n, n)), ("light", "<f4", (n, n))])
    times, radii = [], []
    gas_peak = rad_peak = 0.
    for path in paths:
        if path.stat().st_size != dtype.itemsize:
            raise ValueError(f"Unexpected data size in {path}")
        t, r, residual, rho, light = np.fromfile(path, dtype=dtype)[0]
        if not (np.isfinite([t, r, residual]).all() and r > 0 and np.isfinite(rho).all()
                and np.isfinite(light).all() and rho.min() > 0 and light.min() >= 0):
            raise ValueError(f"Invalid diagnostics in {path}")
        times.append(t)
        radii.append(r)
        gas_peak = max(gas_peak, rho.max())
        rad_peak = max(rad_peak, light.max())
    if not (len(paths) > 2 and times[0] == 0 and abs(times[-1]-end) < 1.e-10
            and np.all(np.diff(times) > 0) and gas_peak > 0 and rad_peak > 0):
        raise ValueError("Incomplete dusty shell")
    return paths, dtype, np.array(times), np.array(radii), gas_peak, rad_peak


def shell(folder, n, end):
    paths, dtype, times, radii, gas_peak, rad_peak = load_shell(folder, n, end)
    L = 524
    center = (68+L/2, 149+L/2)
    bounds = limits(radii, False)
    for i, path in enumerate(paths):
        t, r, _, rho, light = np.fromfile(path, dtype=dtype)[0]
        detail = f"AstroTiger   /   {n}³   ·   M1 radiation hydrodynamics"
        image, draw = canvas("When light moves matter", detail, t)
        blend = np.clip((t/end-.12)/.17, 0, 1)
        if blend < 1:
            photons = field(np.sqrt(light/rad_peak), 1., (L, L), "inferno")
        if blend > 0:
            gas = field(np.sqrt(rho/gas_peak), 1., (L, L), "magma")
        view = (photons if blend == 0 else gas if blend == 1
                else Image.blend(photons, gas, float(blend)))
        image.paste(view, (68, 149))
        caption = ("Radiation energy density" if blend == 0 else "Gas density" if blend == 1
                   else "Radiation   →   gas density")
        label(draw, 68, 120, caption, 20, WHITE, bold=True)
        label(draw, 68+L, 120, "Central slice", 17, MUTED, "rm")
        cx, cy = center
        rad = L/8
        for angle in range(0, 360, 12):
            draw.arc((cx-rad, cy-rad, cx+rad, cy+rad), angle, angle+7, MINT, 2)
        label(draw, 719, 156, f"Mean radius    {r:.3f} R₀", 27, GOLD, bold=True)
        label(draw, 719, 201, "The dashed ring marks R₀.", 20, MINT)
        plot(draw, (720, 310, 1200, 540), "Mean shell radius   /   R₀",
             times[:i+1], end, [("", GOLD, radii[:i+1])], bounds)
        label(draw, 718, 643, "Brightness follows a fixed square root scale per field.", 17, MUTED)
        yield image
