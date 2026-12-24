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


def run(path, key):
    path.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryFile() as stream:
        subprocess.run(["git", "archive", VERSIONS[key], "include"], check=True,
                       cwd=HERE.parent, stdout=stream)
        stream.seek(0)
        subprocess.run(["tar", "-xf", "-"], check=True, stdin=stream, cwd=path)
    flags = ["-DORIGINAL_HLLC"] if key == "old" else []
    subprocess.run(["g++", "-Iinclude", "-O3", "-ffp-contract=off", "-march=native",
                    "-std=c++23", *flags, HERE / "bow_shock.cpp", "-o", "bow"],
                   cwd=path, check=True)
    for n, noise, tag in CASES:
        subprocess.run(["./bow", str(n), "16", str(noise), tag, "4"], cwd=path, check=True)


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


def metrics(key, n, noise, rho, p, h):
    c = n // 2
    r = radii(n)
    def crossing(f):
        line = p[c, c]
        level = P1 + f * (P2 - P1)
        k = np.flatnonzero(line >= level)[-1]
        return r[k] + (r[k+1] - r[k]) * (line[k] - level) / (line[k] - line[k+1])
    assert abs(crossing(0.5) - h["standoff"][-1]) < 1e-12
    a = np.tan((np.arange(n) - c) * (2 * np.pi / 3) / n)
    cap = a[:, None]**2 + a[None, :]**2 <= np.tan(np.pi / 12)**2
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


def save_csv(path, rows):
    with open(path, "w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

def plot(pair, path):
    n = SIZES[-1]
    c = n // 2
    mpl.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "text.color": "#152b40", "axes.labelcolor": "#23384e",
                         "xtick.color": "#384b5e", "ytick.color": "#384b5e",
                         "axes.edgecolor": "#a6b3be"})
    fig = plt.figure(figsize=(14, 7.7))
    fig.text(.055, .929, "Mach 20 bow shock over a sphere", fontsize=22, weight="bold")
    fig.text(.055, .881, f"3D Euler   /   {n}³ cells   /   γ = 5/3   /   t U∞/R = 16"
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
    series.legend(fontsize=9, loc="lower left", frameon=False)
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


def summarize(root, output):
    output.mkdir(parents=True, exist_ok=True)
    rows, histories = [], []
    for n, noise, tag in CASES:
        pair = {}
        for key in VERSIONS:
            data = fields(root / key / tag, n)
            rows.append(metrics(key, n, noise, *data))
            h = data[2]
            histories.extend(dict(solver=key, n=n, noise=noise, **dict(zip(h.dtype.names, row)))
                             for row in h)
            pair[key] = data
        np.testing.assert_array_equal(pair["old"][2]["time"], pair["new"][2]["time"])
        assert pair["old"][2]["mirror_rms"][0] == pair["new"][2]["mirror_rms"][0]
    save_csv(output / "bow_shock.csv", rows)
    save_csv(output / "bow_shock_history.csv", histories)
    plot(pair, output / "bow_shock.png")  # Finest seeded run in CASES


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="Directory for temporary builds and full fields")
    parser.add_argument("--output", type=Path, default=HERE / "results")
    parser.add_argument("--only", choices=["old", "new", "analysis"])
    args = parser.parse_args()
    for version in VERSIONS:
        if args.only in (None, version):
            run(args.root / version, version)
    if args.only in (None, "analysis"):
        summarize(args.root, args.output)
