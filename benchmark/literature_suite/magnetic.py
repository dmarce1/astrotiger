"""Figures B01–B07 from AstroTiger's MHD leaf-cell profiles and solver logs."""

import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
import numpy as np


_INK = "#142e43"
_BLUE = "#00699a"
_ORANGE = "#d65812"
_GREEN = "#008366"


class _Run:
    def __init__(self, data, name, fields):
        directory = data / name
        csv = directory / (name + ".csv")
        log = directory / "run.log"
        if not directory.is_dir():   # Also accept the flat output of local checks.
            csv = data / (name + ".csv")
            log = data / (name + ".log")
        elif not log.is_file():
            log = directory / (name + ".log")

        self.info = {}
        self.history = []
        for line in log.read_text(errors="replace").splitlines():
            row = dict(part.split("=", 1) for part in line.split() if "=" in part)
            self.info.update(row)
            if "time" in row and "magnetic_energy" in row:
                self.history.append(row)
        with csv.open() as source:
            columns = source.readline().strip().split(",")
            keys = (["time", "x", "y", "h"] if "h" in columns else ["x"]) + fields.split()
            values = np.loadtxt(source, delimiter=",", usecols=[columns.index(k) for k in keys],
                                unpack=True, ndmin=2)
        self.fields = dict(zip(keys, values))
        self.x = self["x"]
        if "h" not in columns:
            self.time = self.number("final_time")
            self.mesh = f"{len(self.x)} cells"
            return

        self.time = self["time"][0]
        self.y, self.h = self["y"], self["h"]
        self.uniform = np.all(self.h == self.h[0])
        n = int(round(np.sqrt(self.x.size)))
        self.mesh = f"{n} × {n}" if self.uniform else f"{self.x.size:,} leaves"
        self.bounds = (np.min(self.x - self.h / 2), np.max(self.x + self.h / 2),
                       np.min(self.y - self.h / 2), np.max(self.y + self.h / 2))
        if self.uniform:
            # Patches and the C++ cell iterator need not be ordered like an image.
            if self.x.size != n * n:
                raise ValueError(f"{name} does not contain a complete square mesh")
            self.image_order = np.lexsort((self.x, self.y)).reshape(n, n)
        else:
            corners = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]])
            self.quads = (np.column_stack((self.x, self.y))[:, None, :]
                          + self.h[:, None, None] * (0.5 * corners))

    def __getitem__(self, key):
        return self.fields[key]

    def number(self, key):
        return float(self.info[key])

    def label(self):
        return f"{self.mesh}   ·   t = {self.time:.6g}"

    def cut(self, direction="x", center=0.5):
        # Select the upper/right cell when the cut falls on a face.
        if direction == "x":
            along, transverse = self.x, self.y - center
        else:
            along, transverse = self.y, self.x - center
        cells = np.flatnonzero(np.abs(transverse / self.h - 1e-9) < 0.5)
        return cells[np.argsort(along[cells])]


def _figure(title, footer, size=(10.2, 7.5)):
    fig = plt.figure(figsize=size, facecolor="white", constrained_layout=True)
    fig.suptitle(title, color=_INK, fontsize=15, weight="bold")
    fig.supxlabel(footer, color=_INK, fontsize=10)
    return fig


def _save(fig, out, number):
    try:
        fig.savefig(out / f"B{number:02d}.png", dpi=165, bbox_inches="tight")
    finally:
        plt.close(fig)


def _map(ax, run, z, title, cmap="viridis", limits=None, window=None):
    low, high = limits if limits is not None else (np.min(z), np.max(z))
    if run.uniform:
        image = ax.imshow(z[run.image_order], extent=run.bounds, origin="lower",
                          interpolation="nearest", vmin=low, vmax=high, cmap=cmap)
    else:
        image = PolyCollection(run.quads, array=z, edgecolors="none", antialiased=False,
                               cmap=cmap)
        image.set_clim(low, high)
        ax.add_collection(image)
    x0, x1, y0, y1 = window if window is not None else run.bounds
    ax.set(aspect="equal", xlim=(x0, x1), ylim=(y0, y1), xlabel="x", ylabel="y")
    ax.set_title(title, color=_INK, fontsize=12, pad=7)
    bar = ax.figure.colorbar(image, ax=ax, shrink=0.85, pad=0.025)
    bar.ax.tick_params(labelsize=9)
    bar.formatter.set_powerlimits((-3, 3))
    bar.update_ticks()


def _profile(ax, title, ylabel, xlabel="x"):
    ax.set_title(title, fontsize=11.5, color=_INK, pad=7)
    ax.set(xlabel=xlabel, ylabel=ylabel)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(alpha=0.22, linewidth=0.7)
    ax.margins(x=0.015)
    ax.ticklabel_format(axis="y", style="sci", scilimits=(-3, 3), useOffset=False)


def _compare(ax, x, actual, reference, label, steps=False):
    ax.plot(x, reference, color=_ORANGE, linewidth=1.8, label=label,
            drawstyle="steps-mid" if steps else "default")
    if steps:
        ax.plot(x, actual, color=_BLUE, marker=".", markersize=2.6, linewidth=0.85,
                label="Numerical")
    else:
        ax.plot(x, actual, linestyle="none", color=_BLUE, marker="o", markersize=4,
                markerfacecolor="white", markeredgewidth=1, label="Numerical")


def _vortex(data, out):
    run = _Run(data, "mhd_vortex", "Bx By Bx_ref By_ref p p_ref")
    note = (fr"Mean absolute errors      $\rho$ = {run.number('rho_l1'):.2e}"
            fr"     $v$ = {run.number('velocity_l1'):.2e}"
            fr"     $p$ = {run.number('pressure_l1'):.2e}"
            fr"     $B$ = {run.number('B_l1'):.2e}")
    fig = _figure("B1   Advected magnetic vortex   ·   " + run.label(), note)
    axes = fig.subplots(2, 2, gridspec_kw={"height_ratios": [1.32, 1]})
    center = (run.time + 10) % 20 - 10
    radius = min(10, max(3.5, 4 * np.max(run.h)))
    window = (center - radius, center + radius) * 2 if abs(center) + radius <= 10 else run.bounds
    _map(axes[0, 0], run, np.hypot(run["Bx"], run["By"]), r"In-plane field $|B_{xy}|$",
         window=window)
    error = np.hypot(run["Bx"] - run["Bx_ref"], run["By"] - run["By_ref"])
    _map(axes[0, 1], run, error, r"Vector error $|B_{xy}-B_{xy,\mathrm{ref}}|$",
         "magma", window=window)
    cells = run.cut(center=center)
    cells = cells[(run.x[cells] >= window[0]) & (run.x[cells] <= window[1])]
    for ax, field, ylabel in zip(axes[1], ("By", "p"), (r"$B_y$", "Gas pressure")):
        _profile(ax, f"Horizontal cut at y = {center:.4g}", ylabel)
        _compare(ax, run.x[cells], run[field][cells], run[field + "_ref"][cells],
                 "Translated reference")
        ax.set_xlim(window[:2])
        ax.legend(fontsize=9, loc="best", framealpha=0.93)
    _save(fig, out, 1)


def _waves(data, out):
    runs = [_Run(data, name + "_magnetosonic", "rho rho_ref") for name in ("fast", "slow")]
    fig = _figure("B2   Magnetosonic waves",
                  r"Horizontal cuts at $y=0.5$. Both panels use input amplitude $A=10^{-6}$."
                  "\n" r"The fitted mode and leakage use every cell.", (10.4, 7.1))
    axes = fig.subplots(2, 2, gridspec_kw={"height_ratios": [1.4, 1]})
    for j, (name, run) in enumerate(zip(("Fast", "Slow"), runs)):
        cells = run.cut()
        x = run.x[cells]
        rho, exact = run["rho"][cells], run["rho_ref"][cells]
        ax = axes[0, j]
        _profile(ax, f"{name}   ·   {run.label()}", r"$(\rho - 1)/A$")
        _compare(ax, x, (rho - 1) * 1e6, (exact - 1) * 1e6, "Linear reference")
        ax.set_xlim(0, 1)
        ax.legend(fontsize=9, loc="lower left")
        ax = axes[1, j]
        _profile(ax, f"Amplitude ratio {run.number('amplitude_ratio'):.9g}"
                 f"\nPhase error {run.number('phase_error_rad'):.2e} rad"
                 f"   ·   Leakage {run.number('leakage_rms_scaled'):.2e}",
                 r"$(\rho - \rho_{\rm ref})/A$")
        ax.axhline(0, color=_INK, linewidth=0.7)
        ax.plot(x, (rho - exact) * 1e6, color=_BLUE, linewidth=1.35, marker=".", markersize=3)
        ax.set_xlim(0, 1)
    _save(fig, out, 2)


def _rotor(data, out):
    run = _Run(data, "mhd_rotor", "magnetic_pressure mach")
    first = run.history[0]
    note = (fr"Core $L_z$   {float(first['core_Lz']):.4g} → {run.number('core_Lz'):.4g}"
            fr"      Ambient $L_z$   {float(first['ambient_Lz']):.4g} → {run.number('ambient_Lz'):.4g}"
            f"      Density symmetry error   {run.number('rho_symmetry_l1'):.2e}")
    fig = _figure("B3   Magnetic rotor   ·   " + run.label(), note)
    axes = fig.subplots(2, 2, gridspec_kw={"height_ratios": [1.4, 1]})
    for j, (field, title, cmap) in enumerate(
            (("magnetic_pressure", "Magnetic pressure", "magma"), ("mach", "Mach number", "viridis"))):
        _map(axes[0, j], run, run[field], title, cmap)
        ax = axes[1, j]
        _profile(ax, "Central cuts", title, "Distance from center")
        for axis, pos, label, color in (("x", run.x, "Horizontal", _BLUE),
                                        ("y", run.y, "Vertical", _ORANGE)):
            cells = run.cut(axis)
            ax.plot(pos[cells] - 0.5, run[field][cells], color=color, linewidth=1.5, label=label)
        ax.legend(fontsize=9)
    _save(fig, out, 3)


def _loop(data, out):
    run = _Run(data, "field_loop", "Bx By Bx_ref By_ref")
    note = (f"Magnetic energy retained   {run.number('magnetic_energy_ratio'):.2%}"
            fr"         Mean absolute field error   {run.number('passive_B_l1'):.3e}"
            "\nThe passive reference neglects magnetic forces.")
    fig = _figure("B4   Weak field loop   ·   " + run.label(), note)
    grid = fig.add_gridspec(2, 2, height_ratios=[1.4, 1])
    magnitude = np.hypot(run["Bx"], run["By"]) * 1e3
    reference = np.hypot(run["Bx_ref"], run["By_ref"]) * 1e3
    limits = (0, max(np.max(reference), np.max(magnitude)))
    cx = (2 * run.time + 1) % 2 - 1
    cy = (run.time + 1) % 2 - 1
    radius = 0.55
    window = ((cx - radius, cx + radius, cy - radius, cy + radius)
              if max(abs(cx), abs(cy)) + radius <= 1 else run.bounds)
    for j, (z, title) in enumerate(((magnitude, "Numerical"), (reference, "Passive reference"))):
        _map(fig.add_subplot(grid[0, j]), run, z, title + r"   ·   $10^3|B_{xy}|$",
             "viridis", limits, window)
    ax = fig.add_subplot(grid[1, :])
    cells = run.cut(center=cy)
    _profile(ax, f"Horizontal cut at y = {cy:.4g}", r"$10^{3} B_y$")
    _compare(ax, run.x[cells], 1e3 * run["By"][cells], 1e3 * run["By_ref"][cells],
             "Passive reference")
    ax.set_xlim(window[:2])
    ax.legend(fontsize=9, loc="lower right")
    _save(fig, out, 4)


def _tube(data, out):
    keys = ("rho", "p", "vx", "Bx", "vy", "By", "vz", "Bz")
    labels = (r"Density $\rho$", "Gas pressure", r"$v_x$", r"$B_x$",
              r"$v_y$", r"$B_y$", r"$v_z$", r"$B_z$")
    run = _Run(data, "ryu_jones_2a", " ".join(keys) + " " + " ".join(k + "_ref" for k in keys))
    note = (f"Density L1 error   {run.number('rho_l1'):.3e}"
            fr"       Maximum $B_x$ error   {run.number('Bx_error_max'):.2e}"
            f"       Mass   {run.number('mass'):.6g}   (expected {1.04 + 1.296 * run.time:.6g})")
    fig = _figure("B5   Ryu–Jones 2a shock tube   ·   " + run.label(), note, (10.5, 9.2))
    axes = fig.subplots(4, 2, sharex=True)
    for i, (ax, key, label) in enumerate(zip(axes.flat, keys, labels)):
        _profile(ax, "", label, "x" if i >= 6 else "")
        exact = run[key + "_ref"]
        _compare(ax, run.x, run[key], exact, "Seven-wave reference", steps=True)
        if key == "Bx" and np.max(np.abs(run[key] - exact[0])) < 1e-4:
            ax.set_ylim(exact[0] - 0.01, exact[0] + 0.01)
    axes[0, 0].set_xlim(0, 1)
    axes[1, 1].legend(fontsize=9, loc="upper right", ncol=2)
    _save(fig, out, 5)


def _blast(data, out):
    runs = [_Run(data, name, "rho magnetic_pressure") for name in ("mhd_blast", "mhd_blast_axis")]
    fig = _figure("B6   Magnetized blast   ·   " + runs[0].label(),
                  r"Signed distances follow the initial field and its perpendicular."
                  "\n" r"$R$ is the outermost sampled radius with $\rho>1.05$ on each cut.",
                  (11.1, 7.0))
    axes = fig.subplots(2, 3, gridspec_kw={"width_ratios": [1, 1, 1.16]})
    for j, (key, name, cmap) in enumerate((("rho", "Density", "viridis"),
                                          ("magnetic_pressure", "Magnetic pressure", "magma"))):
        limits = min(np.min(r[key]) for r in runs), max(np.max(r[key]) for r in runs)
        for i, (run, angle) in enumerate(zip(runs, ("45°", "0°"))):
            _map(axes[i, j], run, run[key], f"{name}   ·   {angle}", cmap, limits)
    for i, run in enumerate(runs):
        ax = axes[i, 2]
        _profile(ax, "Oblique field" if i == 0 else "Axis-aligned field",
                 "Magnetic pressure", "Signed distance")
        x, y = run.x - 0.5, run.y - 0.5
        for direction, color in (("parallel", _BLUE), ("perpendicular", _ORANGE)):
            parallel = direction == "parallel"
            if i == 0:
                a, b = ((x + y) / np.sqrt(2), (x - y) / np.sqrt(2))
                along, across = (a, b) if parallel else (b, a)
                cells = np.flatnonzero(np.abs(across) <= 0.51 * run.h)
                cells = cells[np.argsort(along[cells])]
            else:
                along = x if parallel else y
                cells = run.cut("x" if parallel else "y")
            shock = run.number("shock_" + direction)
            radius = f"{shock:.3f}" if shock > 0 else "—"
            label = ("Parallel" if parallel else "Perpendicular") + f"   R = {radius}"
            ax.plot(along[cells], run["magnetic_pressure"][cells], color=color,
                    label=label, linewidth=1.4)
        ax.legend(fontsize=8.8, loc="best")
    _save(fig, out, 6)


def _sheet(data, out):
    run = _Run(data, "current_sheet", "rho magnetic_pressure By")
    note = (r"Thermal energy includes unresolved kinetic energy.   "
            f"Density symmetry error   {run.number('rho_symmetry_l1'):.2e}")
    fig = _figure("B7   Double current sheet   ·   " + run.label(), note, (11.1, 7.0))
    grid = fig.add_gridspec(2, 3, height_ratios=[1.2, 1])
    _map(fig.add_subplot(grid[0, 0]), run, run["rho"], "Density")
    _map(fig.add_subplot(grid[0, 1]), run, run["magnetic_pressure"], "Magnetic pressure", "magma")
    limit = np.max(np.abs(run["By"]))
    _map(fig.add_subplot(grid[0, 2]), run, run["By"], r"Field reversal $B_y$",
         "RdBu_r", (-limit, limit))
    ax = fig.add_subplot(grid[1, :])
    _profile(ax, "Energy partition", "Energy per unit area", "Time")
    times = [float(line["time"]) for line in run.history]
    total = np.zeros(len(times))
    for field, color in (("magnetic", _BLUE), ("thermal", _ORANGE), ("kinetic", _GREEN)):
        values = np.array([float(line[field + "_energy"]) for line in run.history])
        total += values
        ax.plot(times, values, color=color, linewidth=1.8, marker="o", markersize=4.5,
                label=field.capitalize())
    ax.plot(times, total, color=_INK, linewidth=1.2, linestyle="--", label="Total")
    ax.set_ylim(bottom=0, top=1.22 * np.max(total))
    ax.legend(ncol=4, fontsize=9, loc="upper center", frameon=False)
    _save(fig, out, 7)


def plot(data, out):
    """Render the nine MHD cases as seven figures, releasing each before the next."""
    for draw in (_vortex, _waves, _rotor, _loop, _tube, _blast, _sheet):
        draw(data, out)
