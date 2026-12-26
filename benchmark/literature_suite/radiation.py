"""Compare gray M1, M2 and M3 profiles on a common grid for R01–R09."""
import re

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

INK = "#183248"
COLORS = ("#00699a", "#cc4b12", "#008366")
STYLES = ("-", (0, (6, 2.5)), (0, (1.5, 2.0)))


def triplet(data, base):
    tables = []
    for k in range(1, 4):
        name = f"{base}_m{k}"
        directory = data / name
        source = directory / f"{name}.csv"
        log = directory / "run.log"
        if not directory.is_dir():
            source = data / f"{name}.csv"
            log = data / f"{name}.log"
        with source.open() as f:
            cols = f.readline().strip().split(",")
            arr = np.loadtxt(f, delimiter=",", ndmin=2)
        if arr.shape[1] != len(cols) or not np.isfinite(arr).all():
            raise ValueError(f"Invalid data in {source}")
        t = dict(zip(cols, arr.T))
        with log.open() as f:
            stats = dict(re.findall(r"(\w+)=([-+\d.eE]+)(?:\s|$)", f.read()))
        t["time"] = float(stats["final_time"])
        t["n"] = int(stats["width"])
        t["stats"] = stats
        if tables:
            for col in ("x", "y", "r", "time", "n"):
                if col in t and not np.array_equal(tables[0][col], t[col]):
                    raise ValueError(f"Different {col} in {name}")
        tables.append(t)
    return tables


def panel(i, title, text, shape=(1, 2), size=(11, 4.6), reference=None):
    fig, axes = plt.subplots(*shape, squeeze=False, figsize=size, layout="constrained")
    fig.suptitle(f"R{i:02d}   {title}\n{text}", fontsize=15, fontweight="medium", color=INK)
    for ax in axes.flat:
        ax.tick_params(colors=INK, labelsize=9)
        ax.spines[["right", "top"]].set_visible(False)
        ax.grid(True, color="#dfe8eb", lw=.6, zorder=0)
        ax.set_axisbelow(True)
        ax.yaxis.get_offset_text().set_size(9)
    legend = [Line2D([], [], color=c, lw=2, ls=s, label=f"M{k}")
              for k, (c, s) in enumerate(zip(COLORS, STYLES), 1)]
    if reference:
        legend.append(Line2D([], [], color="#505966", lw=1.3, ls="-.", label=reference))
    legend_ax = axes[0, 0]
    legend_ax.legend(handles=legend, loc="best", ncol=2, fontsize=9,
                     framealpha=.90, edgecolor="none", facecolor="white")
    return fig, axes


def draw(ax, k, x, y):
    ax.plot(x, y, lw=(2.1, 1.9, 1.8)[k], ls=STYLES[k], color=COLORS[k])


def ref(ax, x, y):
    ax.plot(x, y, color="#505966", lw=1.3, ls="-.")


def labels(ax, x, y):
    ax.set_xlabel(x, color=INK)
    ax.set_ylabel(y, color=INK)
    ax.margins(x=.018)


def save(fig, out, i):
    fig.savefig(out / f"R{i:02d}.png", dpi=165, bbox_inches="tight")
    plt.close(fig)


def details(t, extent="cells", time=""):
    return f"{t['n']:,} {extent}   ·   t = {t['time']:g}{time}"


def sphere(data, out):
    fields = triplet(data, "emitting_sphere")
    a = fields[0]
    fig, axes = panel(1, "Isothermal emitting sphere", details(a, "shells") + "   ·   κR = 8",
                      (2, 2), (11, 7.6), "Transport")
    x = a["r"]
    for ax, key, exact, label in zip(axes.flat, ("E", "F_over_c", "P", "luminosity_over_c"),
                                     ("E_exact", "H_exact", "P_exact", None),
                                     ("Energy density E", "Flux F / c", "Radial pressure P", "Luminosity / c")):
        for k, t in enumerate(fields):
            draw(ax, k, x, t[key])
        ref(ax, x, a[exact] if exact else 4 * np.pi * x**2 * a["H_exact"])
        ax.axvline(1, color="#526b7b", alpha=.55, lw=.9)
        labels(ax, "Radius / R", label)
    save(fig, out, 1)


def slab(data, out):
    ts = triplet(data, "su_olson")
    fig, ((a, b),) = panel(2, "Su–Olson internal source", details(ts[0]))
    for k, t in enumerate(ts):
        draw(a, k, t["x"], t["E"])
        draw(b, k, t["x"], t["material_energy"])
    for ax, key in ((a, "Radiation energy density"), (b, "Material energy density")):
        labels(ax, "Position x", key)
        ax.set_yscale("log")
        ax.set_xlim(0, min(30, ts[0]["time"] + 2))
        ax.set_ylim(bottom=5e-11)
    save(fig, out, 2)


def reshape(t, name):
    return t[name].reshape(-1, t["n"])


def beams(data, out):
    ts = triplet(data, "crossing_beams")
    a = ts[0]
    n = a["n"]
    fig, axes = panel(3, "Crossing beams", f"{n} × {4*n} cells   ·   t = {a['time']:g}",
                      (2, 2), (11, 7.4), "Rays")
    x = reshape(a, "x")[0]
    y = reshape(a, "y")[:, 0]
    for ax, h in zip(axes.flat, (.125, .5, 1.75, 3.625)):
        j = np.argmin(abs(y-h))
        for k, t in enumerate(ts):
            draw(ax, k, x, reshape(t, "E")[j])
        ref(ax, x, reshape(a, "E_rays")[j])
        ax.set_title(f"y = {y[j]:.3f}", fontsize=11, color=INK)
        labels(ax, "Transverse position x", "Radiation energy density")
    save(fig, out, 3)


def shadows(data, out):
    ts = triplet(data, "single_shadow")
    n = ts[0]["n"]
    fig, axes = panel(4, "Shadows of an absorbing cloud",
                      f"{n} × {len(ts[0]['x'])//n} cells   ·   t = {ts[0]['time']:g}",
                      (2, 2), (11, 7.4))
    for row, name in enumerate(("Single illumination", "Double illumination")):
        if row:
            ts = triplet(data, "double_shadow")
        a, b = axes[row]
        x = reshape(ts[0], "x")[0]
        y = reshape(ts[0], "y")[:, 0]
        for k, t in enumerate(ts):
            e = reshape(t, "E")
            draw(a, k, x, e[np.abs(y) <= np.min(abs(y)) + 1e-12].mean(axis=0))
            draw(b, k, y, e[:, -1])
        a.axvspan(-.1, .1, alpha=.09, color=INK)
        a.set_title(name + "   ·   centerline", fontsize=11, color=INK)
        b.set_title(name + "   ·   exit plane", fontsize=11, color=INK)
        labels(a, "Position x", "Radiation energy density")
        labels(b, "Position y", "Radiation energy density")
    save(fig, out, 4)


def line(data, out):
    ts = triplet(data, "line_source")
    a = ts[0]
    n = a["n"]
    fig, ((left, right),) = panel(5, "Isotropically scattering line source",
                                 f"{n} × {n} cells   ·   t = {a['time']:g}")
    r = a["r"]
    bins = np.arange(n + 1) * 4 / n
    count = np.histogram(r, bins)[0]
    good = count > 0
    x = (bins[1:] + bins[:-1]) / 2
    for k, t in enumerate(ts):
        energy = np.histogram(r, bins, weights=t["E"])[0]
        draw(left, k, x[good], energy[good] / count[good])
        draw(right, k, bins[1:], np.cumsum(energy) * (4 / n)**2)
    for ax in (left, right):
        ax.axvline(a["time"], lw=.9, color=INK, alpha=.65)
        ax.set_xlim(0, 2.)
    labels(left, "Radius", "Annular mean energy density")
    labels(right, "Radius", "Enclosed energy / injected energy")
    save(fig, out, 5)


def pulse(data, out):
    ts = triplet(data, "advected_pulse")
    fig, ((a, b),) = panel(6, "Advected radiation pulse", details(ts[0], time=" s"),
                          reference="Initial")
    order = np.argsort(ts[0]["x_comoving"])
    x = ts[0]["x_comoving"][order]
    for k, t in enumerate(ts):
        draw(a, k, x, t["Tgas"][order] / 1e6)
        draw(b, k, x, (t["Trad"] - t["Tgas"])[order])
    ref(a, x, 10 * (1 + np.exp(-.5 * (x / 24)**2)))
    ref(b, x, np.zeros_like(x))
    for ax, label in ((a, "Gas temperature (MK)"), (b, "Radiation − gas temperature (K)")):
        labels(ax, "Comoving position (cm)", label)
        ax.set_xlim(-220, 220)
    save(fig, out, 6)


def tube(data, out):
    ts = triplet(data, "pressure_tube")
    fig, ((a, b),) = panel(7, "Radiation pressure tube", details(ts[0], time=" s"))
    for k, t in enumerate(ts):
        draw(a, k, t["x"], (t["p"] + t["P"]) / 1e15)
        draw(b, k, t["x"], t["v"] / 1e5)
    labels(a, "Position (cm)", "Total pressure (10¹⁵ dyn cm⁻²)")
    a.ticklabel_format(axis="y", useOffset=False)
    labels(b, "Position (cm)", "Induced speed along x (km/s)")
    save(fig, out, 7)


def wave(data, out):
    ts = triplet(data, "radiative_acoustic")
    fig, ((a, b),) = panel(8, "Radiation-modified acoustic wave",
                          details(ts[0], time=" light crossings"))
    for k, t in enumerate(ts):
        x = t["x"]
        stats = t["stats"]
        speed, damping = float(stats["phase_speed"]), float(stats["damping"])
        rho = 1e6 * (t["rho"] / np.mean(t["rho"]) - 1)
        analytic = np.exp(-damping * t["time"]) * np.cos(2 * np.pi * (x - speed * t["time"]))
        draw(a, k, x, rho)
        draw(b, k, x, rho - analytic)
    labels(a, "Position / wavelength", "Density perturbation / initial amplitude")
    labels(b, "Position / wavelength", "Deviation from each linear prediction")
    save(fig, out, 8)


def shell(data, out):
    ts = triplet(data, "dusty_shell")
    fig, axes = panel(9, "Radiation-driven dusty shell", details(ts[0], "shells", " dynamical units"),
                      (2, 2), (11, 7.6))
    for k, t in enumerate(ts):
        x = t["r"] * (4. / (t["r"][0] + t["r"][-1]))
        # The physical box is [0,4 r0]. Plot the radial mass distribution
        # in place of log density to keep the atmosphere out of the comparison.
        d = t["rho"] * (x**2 + (4 / len(x))**2 / 12)
        draw(axes[0, 0], k, x, d / (d.sum() * 4 / len(x)))
        draw(axes[0, 1], k, x, t["v"] / 1e5)
        draw(axes[1, 0], k, x, t["Trad"])
        draw(axes[1, 1], k, x, t["F_over_c"] / t["E"])
    for ax, y in zip(axes.flat, ("Mass fraction per unit r / r₀", "Radial speed (km/s)",
                                 "Radiation temperature (K)", "Reduced flux F / (c E)")):
        labels(ax, "Radius / initial shell radius", y)
    save(fig, out, 9)


def plot(data, out):
    for draw_case in (sphere, slab, beams, shadows, line, pulse, tube, wave, shell):
        draw_case(data, out)
