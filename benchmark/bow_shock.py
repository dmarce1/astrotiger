"""Run the same 3D sphere experiment with two pinned AstroTiger Euler fluxes."""
import argparse
import csv
from pathlib import Path
import subprocess
import tempfile

import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.ticker import MaxNLocator

HERE = Path(__file__).resolve().parent
VERSIONS = {"old": "0927edc8879890a4f80f6f533a20b0e5edd77cc0",
            "new": "b0ca724b7d545c4c4c92f6c70137dd36c60d0416"}
TRANSITIONS = {"continuous": "9d38bec166da16f22eea14de89bb9a96202347b3",
               "acoustic": "49ff4bdc0c0b6ac739a3ceabe742bc1106194e0c",
               "transverse": "85827f023d7cc350aee1c34ed83362d4d3c6b236"}
NAMES = {"old": "Original HLLC", "new": "HLLC with shock control"}
COLORS = {"old": "#b24221", "new": "#007676"}
SIZES = (25, 37, 49, 61)
CASES = [(49, 0, "clean49")] + [(n, 1e-6, f"n{n}") for n in SIZES]
GAMMA = 5 / 3
MACH = 20
P1 = 1 / (GAMMA * MACH**2)
P2 = P1 + 2 * (1 - 1 / MACH**2) / (GAMMA + 1)
M2SQ = (2 + (GAMMA - 1) * MACH**2) / (2 * GAMMA * MACH**2 - (GAMMA - 1))
P0 = P2 * (1 + 0.5 * (GAMMA - 1) * M2SQ)**(GAMMA / (GAMMA - 1))


def extract(path, version, *files):
    with tempfile.TemporaryFile() as stream:
        subprocess.run(["git", "archive", version, *files], check=True,
                       cwd=HERE.parent, stdout=stream)
        stream.seek(0)
        subprocess.run(["tar", "-xf", "-"], check=True, stdin=stream, cwd=path)


def build(path, key, dg, transition=None):
    version = TRANSITIONS[transition] if transition and key == "new" else VERSIONS[key]
    path.mkdir(parents=True, exist_ok=True)
    extract(path, version, "include")
    flags = ["-DORIGINAL_HLLC"] if key == "old" else []
    if dg:
        flags += ["-fopenmp", "-DNDEBUG"]
    source = HERE / ("bow_shock_dg.cpp" if dg else "bow_shock.cpp")
    if transition == "transverse":
        # Keep the same 16-bisection limiter on both sides of this comparison.
        source = Path("benchmark/bow_shock_dg.cpp")
        extract(path, TRANSITIONS[transition], source, "benchmark/bow_shock_sensor.hpp")
    subprocess.run(["g++", "-Iinclude", "-O3", "-ffp-contract=off", "-march=native",
                    "-std=c++23", *flags, source, "-o", "bow"],
                   cwd=path, check=True)


def cases(dg, transition=None):
    if transition:
        for n in SIZES:
            yield n, 1e-6, f"n{n}", 4
        return
    if dg:
        yield 25, 1e-6, "half25", 8
    for n, noise, tag in CASES:
        yield n, noise, tag, 4


def verify_dg(path, key):
    """Check reflected corners, constant flow and smooth entropy advection."""
    subprocess.run(["./bow", "--check-corners"], cwd=path, check=True)
    rows = []
    for mode, amplitude, sizes in [("wave", 0, [11]), ("wave", .05, [9, 17, 33]),
                                   ("limited", .05, [9, 17, 33])]:
        for n in sizes:
            result = subprocess.run(["./bow", str(n), ".25", str(amplitude), f"{mode}{n}",
                                     "4", mode], cwd=path, check=True, text=True, capture_output=True)
            data = dict(item.split("=") for item in result.stdout.split())
            error = float(data["density_L1"])
            order = "" if n == sizes[0] else np.log(previous/error) / np.log(n/previous_n)
            if amplitude == 0:
                assert float(data["Linf"]) < 1e-11
            elif order != "" and mode == "wave":
                assert order > 1.8
            rows.append(dict(solver=key, mode=mode, amplitude=amplitude, **data, order=order))
            previous_n, previous = n, error
    save_csv(path / "checks.csv", rows)


def run(path, key, dg, transition=None):
    build(path, key, dg, transition)
    if dg:
        verify_dg(path, key)
    for n, noise, tag, rate in cases(dg, transition):
        subprocess.run(["./bow", str(n), "16", str(noise), tag, str(rate)], cwd=path, check=True)


def fields(path, n):
    u = np.memmap(path.with_suffix(".bin"), dtype="=f8", mode="r", shape=(n, n, n, 6))
    rho = u[..., 3]
    p = (GAMMA - 1) * (u[..., 4] - 0.5 * np.einsum("...i,...i->...", u[..., :3],
                                                  u[..., :3]) / rho)
    h = np.genfromtxt(path.with_suffix(".csv"), names=True, delimiter=",")
    assert h.size == 65 and h["time"][-1] == 16
    assert np.isfinite(p).all() and p.min() > 0 and rho.min() > 0
    return rho, p, h


def radii(n):
    return (np.arange(n) + 0.5) * 1.25 / n


def nose_cap(n):
    a = np.tan((np.arange(n) - n//2) * (2 * np.pi / 3) / n)
    return a[:, None]**2 + a[None, :]**2 <= np.tan(np.pi / 12)**2


def metrics(key, n, noise, rho, p, h):
    c = n // 2
    r = radii(n)
    def crossing(f):
        line = p[c, c]
        level = P1 + f * (P2 - P1)
        k = np.flatnonzero(line >= level)[-1]
        return r[k] + (r[k+1] - r[k]) * (line[k] - level) / (line[k] - line[k+1])
    assert abs(crossing(0.5) - h["standoff"][-1]) < 1e-12
    cap = nose_cap(n)
    # Measure symmetric as well as asymmetric striping behind the shock.
    layer = rho[:, :, r <= 0.14]
    err = sum(np.sum(np.diff(layer, n=2, axis=d)[np.take(cap, range(1, n-1), axis=d)]**2)
              for d in (0, 1))
    roughness = np.sqrt(err / (2 * np.sum(layer[cap]**2))) / 4
    i = np.argmax(h["mirror_rms"][1:]) + 1
    k = np.argmin(abs(r - 0.12))
    adjacent = np.mean([rho[c+1, c, k], rho[c-1, c, k], rho[c, c+1, k], rho[c, c-1, k]])
    return dict(solver=key, n=n, noise=noise, steps=64*n, standoff_R=crossing(0.5),
                sample_radius=1+r[k], axis_density=rho[c, c, k], neighbor_density=adjacent,
                axis_excess_pct=100*(rho[c, c, k]/adjacent-1),
                thickness_cells=(crossing(0.1) - crossing(0.9)) * n/1.25,
                nose_p=p[c,c,0], pressure_error_pct=100*(p[c,c,0]/P0-1),
                mirror_initial=h["mirror_rms"][0], mirror_peak=h["mirror_rms"][i],
                peak_time=h["time"][i], mirror_final=h["mirror_rms"][-1],
                roughness=roughness, standoff_range_last4=np.ptp(h["standoff"][-17:]),
                max_mass_error=max(abs(h["mass_error"])),
                max_energy_error=max(abs(h["energy_error"])),
                min_thermal_fraction=min(h["min_thermal_fraction"]),
                inlet_pressure_deviation=np.max(abs(p[:, :, -1] - P1)))


def dg_metrics(n, rate, rho, p, h):
    # Locate the reflection error relative to the two layers bracketing
    # the axial pressure midpoint. A symmetric spike is invisible here.
    cap = nose_cap(n)
    r = radii(n)
    diff = sum(np.sum((rho[cap] - np.flip(rho, axis=d)[cap])**2, axis=0) for d in (0, 1))
    norm = 2 * np.sum(rho[cap]**2, axis=0)
    total = diff[r <= .35].sum()
    assert np.isclose(np.sqrt(total / norm[r <= .35].sum()), h["mirror_rms"][-1], atol=1e-14)
    k = np.flatnonzero(p[n//2, n//2] >= (P1 + P2)/2)[-1]
    steps = 16 * rate * n
    return dict(steps=steps, slope_rms=h["slope_rms"][-1],
                rescaled_pct=100*h["rescaled"][-1]/(2*steps*n**3),
                mirror_inner=np.sqrt(diff[r <= .14].sum()/norm[r <= .14].sum()),
                mirror_at_shock_pct=100*diff[k:k+2].sum()/total if total else 0)


def save_csv(path, rows):
    with open(path, "w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def plot(pair, path, dg):
    n = SIZES[-1]
    c = n // 2
    mpl.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "text.color": "#152b40", "axes.labelcolor": "#23384e",
                         "xtick.color": "#384b5e", "ytick.color": "#384b5e",
                         "axes.edgecolor": "#a6b3be"})
    fig = plt.figure(figsize=(14, 7.7))
    fig.text(.055, .929, "Mach 20 bow shock over a sphere", fontsize=22, weight="bold")
    method = "3D Euler, P1 DG + SSPRK2" if dg else "3D Euler"
    fig.text(.055, .881, f"{method}   /   {n}³ cells   /   γ = 5/3   /   t U∞/R = 16"
             "   /   Flow from right to left", color="#475f71", fontsize=12)
    series = fig.add_axes([.646,.563,.318,.211])
    cut = fig.add_axes([.646,.158,.318,.232])
    angle = np.linspace(-np.pi/3, np.pi/3, n+1)
    a = 0.5*(angle[1:] + angle[:-1])
    re = np.linspace(1, 2.25, n+1)
    r = 1 + radii(n)
    k = np.argmin(abs(r-1.12))
    for j, (key,(rho,p,h)) in enumerate(pair.items()):
        ax = fig.add_axes([.065+.249*j, .203,.225,.577])
        ax.set_title(NAMES[key], loc="left", color=COLORS[key], weight="bold", pad=10)
        ax.set_facecolor("#e2e8ec")
        image = ax.pcolormesh(np.outer(np.cos(angle),re), np.outer(np.sin(angle),re),
                              rho[:, c, :], norm=Normalize(1,4.7), cmap="magma",
                              shading="flat", rasterized=True)
        ax.contour(np.outer(np.cos(a),r), np.outer(np.sin(a),r), rho[:,c,:],
                   levels=[2.5,3.6,3.8,3.9,4.0,4.1,4.2,4.3], colors="#432544",
                   linewidths=0.72, alpha=.77)
        ax.plot(np.cos(angle),np.sin(angle),color="#243d52",lw=1.1)
        ax.text(.82, 0, "Sphere", color="#526678", ha="center", va="center", fontsize=10)
        ax.set(xlim=(.715,1.37), ylim=(-.46,.46), xlabel="x / R", aspect="equal")
        ax.set_xticks([.8,1.,1.2])
        if j == 0:
            ax.set_ylabel("y / R")
        else:
            ax.tick_params(labelleft=False)
        series.semilogy(h["time"], h["mirror_rms"], color=COLORS[key], lw=2.3,
                        label=NAMES[key])
        shown = abs(np.degrees(a)) <= 21
        cut.plot(np.degrees(a[shown]),rho[shown,c,k],".-", color=COLORS[key], ms=6,lw=1.8)
    bar = fig.colorbar(image, cax=fig.add_axes([.105,.099,.388,.019]),
                       orientation="horizontal", ticks=[1,2,3,4])
    bar.set_label("Density  ρ / ρ∞   •   central plane  z = 0")
    series.set_title("Density asymmetry near the nose", loc="left", weight="bold", pad=10)
    series.set(xlim=(0,16),xlabel="Flow time  t U∞/R", ylabel="Relative RMS")
    series.set_xticks([0,4,8,12,16])
    series.legend(fontsize=9, loc="best" if dg else "lower left", frameon=False)
    cut.set_title(f"Behind the shock at r = {r[k]:.3f} R", loc="left", weight="bold", pad=10)
    cut.set(xlim=(-19,19),xlabel="Angle from the nose in the z = 0 plane (degrees)",
            ylabel="Density  ρ / ρ∞")
    cut.set_xticks([-18,-9,0,9,18])
    cut.yaxis.set_major_locator(MaxNLocator(5))
    for ax in (series,cut):
        ax.grid(axis="y",color="#dce3e9", linewidth=0.8)
        ax.set_axisbelow(True)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def angular_maps(slices, path):
    """Show both angular directions, including symmetric structure away from the axis."""
    fig = plt.figure(figsize=(13, 7.5))
    fig.text(.055, .93, "Density behind the bow shock", fontsize=21, weight="bold")
    fig.text(.055, .88, "Mach 20   /   P1 DG + SSPRK2   /   t U∞/R = 16   /   "
             "Each panel spans ±18° in both angular coordinates", color="#475f71", fontsize=12)
    lo = np.floor(10*min(s.min() for s in slices.values())) / 10
    hi = np.ceil(10*max(s.max() for s in slices.values())) / 10
    for i, key in enumerate(VERSIONS):
        y = .505 - .346*i
        fig.text(.033, y + .14, NAMES[key], rotation=90, color=COLORS[key],
                 va="center", ha="center", weight="bold")
        for j, n in enumerate(SIZES):
            ax = fig.add_axes([.09 + j*.227, y, .195, .28])
            r = 1 + radii(n)
            k = np.argmin(abs(r - 1.12))
            width = slices[key, n].shape[0]
            edge = (np.arange(width + 1) - width/2) * 120/n
            image = ax.pcolormesh(edge, edge, slices[key, n].T, vmin=lo, vmax=hi, cmap="magma",
                                  shading="flat")
            ax.set(xlim=(-18,18), ylim=(-18,18), aspect="equal",
                   xticks=[-15,0,15], yticks=[-15,0,15])
            ax.tick_params(labelleft=j == 0, labelbottom=i == 1, length=3)
            if i == 0:
                ax.set_title(f"{n}³    /    r = {r[k]:.3f} R", weight="bold", pad=10)
            if j == 0:
                ax.set_ylabel("β (°)")
            if i == 1:
                ax.set_xlabel("α (°)", labelpad=1)
    bar = fig.colorbar(image, cax=fig.add_axes([.205, .046, .53, .019]), orientation="horizontal")
    bar.ax.tick_params(labelsize=10)
    fig.text(.75, .052, "Density  ρ / ρ∞", va="center")
    fig.savefig(path, dpi=150)
    plt.close(fig)


def mirror_series(rows):
    curves = {(key, n): [] for key in VERSIONS for n in SIZES}
    for row in rows:
        n = int(row["n"])
        if float(row["noise"]) == 1e-6 and int(row["steps"]) == 64*n:
            curves[row["solver"], n].append((float(row["time"]), float(row["mirror_rms"])))
    return {k: np.array(v).T for k, v in curves.items()}


def plot_transition(histories, path, transition):
    """Compare the two integrations with the preceding shock-control revision."""
    yticks = [1e-12, 1e-10, 1e-8, 1e-6, 1e-4]
    if transition == "transverse":
        yticks.insert(0, 1e-14)
        reference = "bow_shock_acoustic_history.csv"
        title = "Bow shock symmetry with earlier transverse damping"
        before, after = "Transverse Q > 2", "Transverse Q > √2"
    elif transition == "acoustic":
        yticks.insert(0, 1e-14)
        reference = "bow_shock_continuous_history.csv"
        title = "Bow shock symmetry with acoustic compression"
        before, after = "Any compression", "Acoustic threshold"
    else:
        reference = "bow_shock_dg_history.csv"
        title = "Bow shock symmetry with continuous pressure weighting"
        before, after = "Hard switch", "Continuous"
    with (HERE / "results" / reference).open() as f:
        previous = mirror_series(csv.DictReader(f))
    runs = mirror_series(histories)
    detail = transition == "transverse"
    if detail:
        fig, axes = plt.subplots(2, len(SIZES), figsize=(14, 8.1))
        panels, late = axes
        fig.subplots_adjust(left=.079, right=.97, top=.786, bottom=.092, wspace=.26, hspace=.61)
        fig.text(.045, .925, title, fontsize=20, weight="bold")
        fig.text(.045, .87, "Mach 20   /   P1 DG + SSPRK2   /   Δt = 1/(4N)", color="#475f71")
        fig.text(.079, .422, "Transverse thresholds at late times", fontsize=13, weight="bold")
        fig.text(.393, .422, "7 < t ≤ 16   /   Linear scales vary by mesh   /   Samples every 0.25",
                 fontsize=10, color="#475f71")
    else:
        fig, panels = plt.subplots(1, len(SIZES), sharey=True, figsize=(14, 4.9))
        fig.subplots_adjust(left=.084, right=.965, top=.685, bottom=.17, wspace=.15)
        fig.text(.045, .89, title, fontsize=20, weight="bold")
        fig.text(.045, .801, "Mach 20   /   P1 DG + SSPRK2   /   Corrected corner limiter",
                 color="#475f71", fontsize=11)
    for j, (n, ax) in enumerate(zip(SIZES, panels)):
        t, original = runs["old", n]
        t1, prior = previous["new", n]
        t2, current = runs["new", n]
        np.testing.assert_array_equal(t, t1)
        np.testing.assert_array_equal(t, t2)
        assert original[0] == prior[0] == current[0]
        ax.semilogy(t, original, color=COLORS["old"], lw=1.9, label="Original HLLC")
        ax.semilogy(t, prior, color="#56697e", lw=1.7, ls="--", label=before)
        ax.semilogy(t, current, color=COLORS["new"], lw=2.2, label=after)
        ax.set(xlim=(0, 16), xticks=[0, 4, 8, 12, 16], ylim=(yticks[0], 4e-3), yticks=yticks)
        ax.set_title(f"{n}³ cells", weight="bold", pad=9)
        ax.grid(axis="y", color="#dce3e9", linewidth=.8)
        ax.set_axisbelow(True)
        if detail:
            ax.tick_params(labelleft=j == 0)
            mask = t > 7
            zoom = late[j]
            for values, color, style in [(prior, "#56697e", "--"), (current, COLORS["new"], "-")]:
                zoom.plot(t[mask], values[mask] * 1e10, color=color, ls=style, marker="o",
                          markersize=2.8, lw=1.6)
            zoom.set(xlim=(7, 16.2), xticks=[8, 10, 12, 14, 16])
            zoom.set_ylim(bottom=0)
            zoom.yaxis.set_major_locator(MaxNLocator(5))
            zoom.grid(axis="y", color="#dce3e9", linewidth=.8)
            zoom.set_axisbelow(True)
    if detail:
        late[0].set_ylabel("Mirror RMS  (×10⁻¹⁰)")
    panels[0].set_ylabel("Relative density mirror RMS")
    fig.legend(*panels[0].get_legend_handles_labels(), ncol=3, frameon=False,
               loc="center right", bbox_to_anchor=(.975, .878 if detail else .815), fontsize=10.5)
    fig.text(.52, .021 if detail else .043, "Flow time  t U∞/R", ha="center", fontsize=11)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_limiter_effect(histories, path):
    """Compare like-for-like seeded runs, at the same times on every mesh."""
    archive = HERE / "results" / "bow_shock_dg_before" / "bow_shock_dg_history.csv"
    with archive.open() as stream:
        before = mirror_series(csv.DictReader(stream))
    after = mirror_series(histories)
    fig, panels = plt.subplots(2, len(SIZES), sharex=True, sharey=True, figsize=(14, 7.4))
    fig.subplots_adjust(left=.094, right=.967, top=.765, bottom=.125, hspace=.27, wspace=.13)
    fig.text(.045, .925, "Bow shock symmetry before and after the corner fix",
             fontsize=21, weight="bold")
    fig.text(.045, .868, "Mach 20   /   P1 DG + SSPRK2   /   Seeded runs",
             color="#475f71", fontsize=12)
    lines = []
    for i, key in enumerate(VERSIONS):
        fig.text(.024, .622 - .36*i, NAMES[key], rotation=90, va="center", ha="center",
                 color=COLORS[key], weight="bold")
        for j, n in enumerate(SIZES):
            ax = panels[i, j]
            t, corrected = after[key, n]
            t0, original = before[key, n]
            np.testing.assert_array_equal(t, t0)
            assert corrected[0] == original[0]
            line, = ax.semilogy(t, corrected, color=COLORS[key], lw=2.2)
            prior, = ax.semilogy(t, original, color="#586674", lw=1.55, ls="--")
            ax.set(xlim=(0, 16), ylim=(1e-11, 4e-3), xticks=[0, 4, 8, 12, 16],
                   yticks=[1e-10, 1e-8, 1e-6, 1e-4])
            ax.grid(axis="y", color="#dce3e9", linewidth=.8)
            ax.set_axisbelow(True)
            if i == 0:
                ax.set_title(f"{n}³ cells", weight="bold", pad=9)
            if j == 0:
                ax.set_ylabel("Relative mirror RMS")
                lines.append(line)
    fig.legend([prior, *lines], ["Previous limiter", "Corrected · original HLLC",
                               "Corrected · shock control"], ncol=3, frameon=False,
               loc="center right", bbox_to_anchor=(.973, .876), fontsize=11)
    fig.text(.53, .042, "Flow time  t U∞/R", ha="center", fontsize=12)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def summarize(root, output, dg, transition=None):
    output.mkdir(parents=True, exist_ok=True)
    name = "bow_shock_dg" if dg else "bow_shock"
    if transition:
        name = f"bow_shock_{transition}"
    rows, histories = [], []
    slices = {}
    for n, noise, tag, rate in cases(dg, transition):
        pair = {}
        for key in VERSIONS:
            data = fields(root / key / tag, n)
            rows.append(metrics(key, n, noise, *data))
            h = data[2]
            extra = {}
            if dg:
                rows[-1].update(dg_metrics(n, rate, *data))
                extra["steps"] = rows[-1]["steps"]
                if transition == "transverse":
                    late = h[h["time"] > 7]
                    peak = late[np.argmax(late["mirror_rms"])]
                    rows[-1].update(late_peak=peak["mirror_rms"], late_peak_time=peak["time"])
                if noise and rate == 4:
                    half = int(18*n/120 + .5)
                    window = slice(n//2 - half, n//2 + half + 1)
                    k = np.argmin(abs(radii(n) - .12))
                    slices[key, n] = data[0][window, window, k].copy()
            histories.extend(dict(solver=key, n=n, noise=noise, **extra, **dict(zip(h.dtype.names, row)))
                             for row in h)
            pair[key] = data
        np.testing.assert_array_equal(pair["old"][2]["time"], pair["new"][2]["time"])
        assert pair["old"][2]["mirror_rms"][0] == pair["new"][2]["mirror_rms"][0]
    save_csv(output / f"{name}.csv", rows)
    save_csv(output / f"{name}_history.csv", histories)
    plot(pair, output / f"{name}.png", dg)  # Finest seeded run in CASES
    if dg:
        angular_maps(slices, output / f"{name}_angles.png")
        if transition:
            plot_transition(histories, output / f"{name}_mirror.png", transition)
        else:
            plot_limiter_effect(histories, output / f"{name}_limiter.png")
        checks = []
        for key in VERSIONS:
            with (root / key / "checks.csv").open() as stream:
                checks.extend(csv.DictReader(stream))
        save_csv(output / f"{name}_checks.csv", checks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="Directory for temporary builds and full fields")
    parser.add_argument("--output", type=Path, default=HERE / "results")
    parser.add_argument("--dg", action="store_true", help="Use P1 DG with SSPRK2 and run controls")
    variants = parser.add_mutually_exclusive_group()
    variants.add_argument("--continuous", dest="transition", action="store_const", const="continuous",
                          help="Compare original and continuous HLLC on the four seeded P1 DG meshes")
    variants.add_argument("--acoustic", dest="transition", action="store_const", const="acoustic",
                          help="Run the same four P1 DG pairs with the acoustic compression test")
    variants.add_argument("--transverse", dest="transition", action="store_const", const="transverse",
                          help="Compare original HLLC and the √2 transverse threshold on four P1 DG meshes")
    parser.add_argument("--only", choices=["old", "new", "analysis"])
    args = parser.parse_args()
    if args.transition:
        args.dg = True
        NAMES["new"] = {"continuous": "Continuous HLLC", "acoustic": "HLLC with acoustic test",
                        "transverse": "HLLC, transverse Q > √2"}[args.transition]
    for version in VERSIONS:
        if args.only in (None, version):
            run(args.root / version, version, args.dg, args.transition)
    if args.only in (None, "analysis"):
        summarize(args.root, args.output, args.dg, args.transition)
