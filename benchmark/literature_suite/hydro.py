"""Figures H01–H10 for the fixed-grid Newtonian hydro campaign."""

import matplotlib.pyplot as plt
import numpy as np


_INK = "#193047"
_BLUE = "#00699b"
_ORANGE = "#cf4b1b"
_MUTED = "#445f72"


def _read(data, name):
    """Read the writer's row-major cell means, including native reference fields."""
    file = data / name / (name + ".csv")
    if not file.is_file():
        file = data / (name + ".csv")
    with file.open() as stream:
        names = stream.readline().strip().split(",")
        values = np.loadtxt(stream, delimiter=",", ndmin=2)
    if values.shape[1] != len(names) or not np.isfinite(values).all():
        raise ValueError(f"Malformed hydro snapshot in {file}")
    row = dict(zip(names, values.T))
    if not np.all(row["time"] == row["time"][0]):
        raise ValueError(f"Multiple snapshot times in {file}")
    nx = np.count_nonzero(row["y"] == row["y"][0])
    ny = len(values) // nx
    if nx * ny != len(values) or nx < 2:
        raise ValueError(f"Incomplete hydro grid in {file}")
    if ny > 1:
        row = {key: field.reshape(ny, nx) for key, field in row.items()}
        if not (np.all(row["x"] == row["x"][0]) and np.all(row["y"] == row["y"][:, :1])):
            raise ValueError(f"Unexpected cell ordering in {file}")
        row["x"], row["y"] = row["x"][0], row["y"][:, 0]
    row["time"] = row["time"].flat[0]
    return row


def _stamp(row):
    shape = row["rho"].shape
    grid = " × ".join(str(size) for size in reversed(shape))
    return f"t = {row['time']:.6g}   ·   {grid} cells"


def _figure(number, title, note, heights, columns, height):
    fig = plt.figure(figsize=(9.6, height), constrained_layout=True, facecolor="white")
    grid = fig.add_gridspec(len(heights) + 1, columns, height_ratios=[0.70, *heights])
    head = fig.add_subplot(grid[0, :])
    head.set_axis_off()
    head.text(0, 0.76, f"H{number:02d}   {title}", color=_INK, fontsize=16,
              weight="bold", ha="left", va="center", transform=head.transAxes)
    head.text(1, 0.76, "Code units", color=_MUTED, fontsize=10, ha="right",
              va="center", transform=head.transAxes)
    head.text(0, 0.16, note, color=_MUTED, fontsize=10.5, ha="left",
              va="center", transform=head.transAxes)
    axes = [[fig.add_subplot(grid[i + 1, j]) for j in range(columns)]
            for i in range(len(heights))]
    for line in axes:
        for ax in line:
            ax.set_facecolor("white")
            ax.tick_params(labelsize=9, colors=_MUTED)
            ax.xaxis.label.set_color(_INK)
            ax.yaxis.label.set_color(_INK)
            for edge in ax.spines.values():
                edge.set_color("#b4c4cc")
    return fig, axes


def _save(fig, out, number):
    try:
        fig.savefig(out / f"H{number:02d}.png", dpi=165, bbox_inches="tight")
    finally:
        plt.close(fig)


def _lines(ax, x, y, title, ref=None, *, log=False, xlabel="x"):
    ax.set_title(title, fontsize=11, color=_INK, loc="left", pad=7)
    ax.set_axisbelow(True)
    ax.grid(True, color="#dde6ea", linewidth=0.6)
    ax.set_xlabel(xlabel, fontsize=10)
    ax.margins(x=0, y=0.1)
    if log:
        ax.set_yscale("log")
    ax.plot(x, y, color=_BLUE, lw=1.7)
    if ref is not None:
        ax.plot(x, ref, color=_ORANGE, lw=1.45, dashes=(3, 2))


def _image(ax, row, z, title, *, cmap="viridis", limits=None, vertical=False):
    x, y = row["x"], row["y"]
    dx, dy = (x[1] - x[0]) / 2, (y[1] - y[0]) / 2
    extent = (x[0] - dx, x[-1] + dx, y[0] - dy, y[-1] + dy)
    low, high = limits if limits is not None else (None, None)
    image = ax.imshow(z, origin="lower", extent=extent, interpolation="nearest",
                      cmap=cmap, vmin=low, vmax=high)
    ax.set_title(title, fontsize=11, color=_INK, loc="left", pad=6)
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    bar = ax.figure.colorbar(image, ax=ax, orientation="vertical" if vertical else "horizontal",
                             pad=0.025 if vertical else 0.05, aspect=15 if vertical else 26,
                             shrink=0.92)
    bar.ax.tick_params(labelsize=9, colors=_MUTED)
    bar.outline.set_visible(False)


def _difference(ax, row):
    error = row["rho"] - row["rho_reference"]
    scale = max(np.max(np.abs(error)), np.finfo(float).eps)
    _image(ax, row, error, "Density error   ·   numerical − reference",
           cmap="RdBu_r", limits=(-scale, scale))


def _vortex(data, out):
    r = _read(data, "isentropic_vortex")
    error = np.mean(np.abs(r["rho"] - r["rho_reference"]))
    fig, (axes,) = _figure(1, "Advected isentropic vortex",
                           f"{_stamp(r)}   ·   Mean absolute density error {error:.3g}",
                           [4.0], 2, 5.65)
    _image(axes[0], r, r["rho"], "Density   ·   dashed analytic contours")
    axes[0].contour(r["x"], r["y"], r["rho_reference"], levels=[0.65, 0.8, 0.95],
                    colors="white", linestyles="dashed", linewidths=1)
    _difference(axes[1], r)
    _save(fig, out, 1)


def _acoustics(data, out):
    variants = [("acoustic_left", "Left-going"), ("acoustic_right", "Right-going"),
                ("acoustic_standing", "Standing")]
    cases = [_read(data, name) for name, _ in variants]
    fig, (top, bottom) = _figure(2, "Linear acoustic modes",
                                 f"{_stamp(cases[0])}   ·   Solid numerical wave   ·   "
                                 "Dashed linear reference", [2.1, 1.6], 3, 5.9)
    for a, b, r, (_, title) in zip(top, bottom, cases, variants):
        wave, ref = r["rho"] - 1, r["rho_reference"] - 1
        _lines(a, r["x"], 1e6 * wave, title, 1e6 * ref)
        a.set_ylim(-1.18, 1.18)
        a.set_xlabel("")
        residual = wave - ref
        # Keep each small residual readable, even for the almost static mode.
        peak = np.max(np.abs(residual))
        power = int(np.floor(np.log10(peak))) if peak > 0 else 0
        _lines(b, r["x"], residual / 10.0**power,
               rf"Density error  ($\times 10^{{{power}}}$)")
    top[0].set_ylabel(r"$(\rho-1)\times 10^6$")
    _save(fig, out, 2)


def _squares(data, out):
    fig, (maps, cuts) = _figure(3, "Transport of a density square",
                                "Common density scale   ·   Dashed lines show the exact translated contact",
                                [3.5, 1.65], 2, 7.4)
    for col, (name, title) in enumerate([("advected_square_slow", "Slow"),
                                         ("advected_square", "Fast")]):
        r = _read(data, name)
        ref = r["rho_reference"]
        _image(maps[col], r, r["rho"], f"{title}   ·   {_stamp(r)}", limits=(1, 4))
        maps[col].contour(r["x"], r["y"], ref, [2.5], colors="white",
                          linestyles="dashed", linewidths=1.3)
        center = (0.5 + r["vy_reference"][0, 0] * r["time"]) % 1
        j = np.argmin(np.abs(r["y"] - center))
        _lines(cuts[col], r["x"], r["rho"][j], f"Density at y = {r['y'][j]:.3g}", ref[j])
        cuts[col].set_ylim(0.8, 4.2)
    _save(fig, out, 3)


def _tube(data, out, number, name, title, gamma):
    row = _read(data, name)
    fig, ((a, b), (c, d)) = _figure(
        number, title, f"{_stamp(row)}   ·   Solid numerical solution   ·   Dashed Riemann reference",
        [2.15, 2.15], 2, 6.45)
    x = row["x"]
    _lines(a, x, row["rho"], "Density", row["rho_reference"], log=number == 4)
    _lines(b, x, row["vx"], "Velocity", row["vx_reference"])
    _lines(c, x, row["p"], "Pressure", row["p_reference"], log=True)
    e_ref = row["p_reference"] / ((gamma - 1) * row["rho_reference"])
    _lines(d, x, row["specific_internal_energy"], "Specific internal energy", e_ref)
    _save(fig, out, number)


def _shu_osher(data, out):
    row = _read(data, "shu_osher")
    x, rho = row["x"], row["rho"]
    jump = np.argmax(-np.diff(row["p"]))
    shock = 0.5 * (x[jump] + x[jump + 1])
    fig, ((a,), (b,)) = _figure(6, "Shu–Osher shock and entropy wave",
                                f"{_stamp(row)}   ·   Strongest pressure drop at x ≈ {shock:.4g}",
                                [2.35, 1.85], 1, 6.0)
    _lines(a, x, rho, "Density across the domain")
    dx = x[1] - x[0]
    upstream = x > shock + 3 * dx
    # Exact cell average of the undisturbed sinusoid, ahead of the shock only.
    ref = 1 + 0.2 * np.sinc(2.5 * dx / np.pi) * np.sin(5 * x[upstream])
    a.plot(x[upstream], ref, color=_ORANGE, lw=1.5, dashes=(3, 2),
           label="Undisturbed upstream density")
    a.legend(loc="upper right", fontsize=9, frameon=True)
    focus = (x > shock - 2.0) & (x < shock - max(0.1, 2 * dx))
    if np.count_nonzero(focus) > 5:
        a.axvspan(x[focus][0], x[focus][-1], color=_BLUE, alpha=0.09, lw=0)
        _lines(b, x[focus], rho[focus], "Compressed density waves behind the shock")
    else:
        _lines(b, x, row["p"], "Pressure across the domain")
    _save(fig, out, 6)


def _blasts(data, out):
    row = _read(data, "interacting_blasts")
    x, rho = row["x"], row["rho"]
    dx = x[1] - x[0]
    energy = dx * np.sum(row["energy"])
    fig, ((a, b), (c, d)) = _figure(7, "Interacting blast waves",
                                     f"{_stamp(row)}   ·   Total energy per unit area {energy:.8g}"
                                     "   ·   Initial value 275.02", [2.15, 2.15], 2, 6.45)
    _lines(a, x, rho, "Density")
    _lines(b, x, row["vx"], "Velocity")
    _lines(c, x, row["p"], "Pressure")
    _lines(d, x, row["specific_internal_energy"], "Specific internal energy")
    _save(fig, out, 7)


def _implosion(data, out):
    row = _read(data, "implosion")
    rho = row["rho"]
    mismatch = np.mean(np.abs(rho - rho.T))
    fig, ((a, b),) = _figure(8, "Implosion in a reflecting quadrant",
                              f"{_stamp(row)}   ·   Mean |ρ(x, y) − ρ(y, x)| = {mismatch:.3g}",
                              [4.0], 2, 5.65)
    _image(a, row, rho, "Density   ·   dashed symmetry axis")
    a.plot([0, 0.3], [0, 0.3], color="white", lw=0.95, dashes=(3, 3))
    _image(b, row, row["p"], "Pressure   ·   arrows show velocity", cmap="magma")
    # One shared velocity scale preserves the relative magnitudes of the arrows.
    stride = max(1, int(np.ceil(len(row["x"]) / 16)))
    sel = slice(stride // 2, None, stride)
    u, v = row["vx"][sel, sel], row["vy"][sel, sel]
    vmax = np.max(np.hypot(u, v))
    if vmax > 0:
        b.quiver(row["x"][sel], row["y"][sel], u, v, angles="xy", pivot="mid",
                 scale=14 * vmax, color="white", edgecolor=_INK, linewidth=0.2, width=0.0045)
    _save(fig, out, 8)


def _double_mach(data, out):
    row = _read(data, "double_mach")
    fig, ((a,), (b,)) = _figure(9, "Double Mach reflection",
                                f"{_stamp(row)}   ·   Dashed line shows the unreflected incident front",
                                [2.2, 2.2], 1, 6.85)
    _image(a, row, row["rho"], "Density", vertical=True)
    _image(b, row, row["p"], "Pressure", cmap="magma", vertical=True)
    y = np.array([0.0, 1.0])
    x = 1 / 6 + (y + 20 * row["time"]) / np.sqrt(3)
    for ax in [a, b]:
        ax.plot(x, y, color="white", lw=1.2, dashes=(4, 3), scalex=False, scaley=False)
    _save(fig, out, 9)


def _disk(data, out):
    row = _read(data, "keplerian_disk")
    period = 2 * np.pi * 1.01**0.75
    fig, ((a, b), (c, d)) = _figure(10, "Cold Keplerian disk",
                                     f"{_stamp(row)}   ·   {row['time'] / period:.4g} orbits at r = 1"
                                     "   ·   Dashed curves show equilibrium",
                                     [3.6, 1.9], 2, 7.9)
    _image(a, row, row["rho"], "Surface density")
    _difference(b, row)

    # Average over annuli one cell wide, excluding the partially covered
    # rings beyond the inscribed circle. Exclude r=0 from v_phi = Lz/r.
    r = row["r"]
    n = len(row["x"]) // 2
    dr = row["x"][1] - row["x"][0]
    keep = (r > 0) & (r < n * dr)
    bins = np.floor(r[keep] / dr).astype(int)
    count = np.bincount(bins, minlength=n)
    nonempty = count > 0

    def mean(values):
        sums = np.bincount(bins, weights=values, minlength=n)
        return sums[nonempty] / count[nonempty]

    radii = mean(r[keep])
    vphi = row["specific_angular_momentum"][keep] / r[keep]
    _lines(c, radii, mean(row["rho"][keep]), "Mean surface density",
           mean(row["rho_reference"][keep]), xlabel="Radius r")
    _lines(d, radii, mean(vphi), "Mean tangential velocity",
           mean(row["circular_velocity"][keep]), xlabel="Radius r")
    _save(fig, out, 10)


def plot(data, out):
    """Write one PNG per hydro problem. All quantities use the benchmark code units."""
    _vortex(data, out)
    _acoustics(data, out)
    _squares(data, out)
    _tube(data, out, 4, "leblanc", "LeBlanc shock tube", 5.0 / 3.0)
    _tube(data, out, 5, "double_rarefaction", "Einfeldt double rarefaction", 1.4)
    _shu_osher(data, out)
    _blasts(data, out)
    _implosion(data, out)
    _double_mach(data, out)
    _disk(data, out)
