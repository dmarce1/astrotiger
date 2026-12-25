"""Validate both 49³ bow shock replays and plot the relative density mirror RMS."""
import argparse
import csv
from pathlib import Path

import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

from bow_shock import GAMMA, HERE, nose_cap, radii

N = 49
RATE = 4 * N
HALF = 16 * RATE
STEPS = np.arange(2 * HALF + 1)


def verify_trace(trace):
    np.testing.assert_allclose(trace["time"], STEPS / RATE, rtol=0, atol=1e-13)
    for field in trace.dtype.names:
        assert np.isfinite(trace[field]).all(), field
    for field in ("mass_error", "energy_error"):
        error = np.abs(trace[field]).max()
        print(field, error)
        assert error < 1e-11
    assert trace["min_thermal_fraction"].min() > 0


def verify_history(trace, reference):
    verify_trace(trace)
    with (HERE / "results" / f"bow_shock_{reference}_history.csv").open() as stream:
        previous = [row for row in csv.DictReader(stream)
                    if row["solver"] == "new" and int(row["n"]) == N and float(row["noise"]) == 1e-6]
    for field in trace.dtype.names:
        # OpenMP updates the boundary flux totals in thread completion order.
        if field not in ("mass_error", "energy_error"):
            np.testing.assert_array_equal(trace[field][:HALF + 1:N],
                                          [float(row[field]) for row in previous], err_msg=field)


def verify_field(path, final):
    u = np.memmap(path, dtype="=f8", mode="r").reshape(N, N, N, 6)
    rho = u[..., 3]
    assert np.isfinite(u).all() and rho.min() > 0 and u[..., 5].min() > 0
    momentum = u[..., :3]
    p = (GAMMA - 1) * (u[..., 4] - .5 * np.einsum("...i,...i->...", momentum, momentum) / rho)
    assert p.min() > 0
    np.testing.assert_allclose(p[N//2, N//2, 0], final["nose_p"], rtol=1e-13, atol=0)
    cap = nose_cap(N)
    inner = rho[:, :, radii(N) <= .35]
    diff = sum(np.sum((inner[cap] - np.flip(inner, d)[cap])**2) for d in (0, 1))
    mirror = np.sqrt(diff / (2 * np.sum(inner[cap]**2)))
    np.testing.assert_allclose(mirror, final["mirror_rms"], rtol=1e-13, atol=0)


def history(path, reference):
    print(path.name)
    trace = np.genfromtxt(path / "sphere.csv", names=True, delimiter=",")
    verify_history(trace, reference)
    verify_field(path / "sphere.bin", trace[-1])
    rms = trace["mirror_rms"]
    print("Minimum thermal fraction", trace["min_thermal_fraction"].min())
    print("End time, median, peak, peak step, peak time, endpoint")
    for end in range(18, 33, 2):
        start, stop = (end - 2) * RATE + 1, end * RATE
        values = rms[start:stop + 1]
        peak = start + values.argmax()
        print(end, np.median(values), rms[peak], peak, peak / RATE, rms[stop])
    print("Peak when sampled every 0.25", rms[HALF + N::N].max())
    print("Standoff and pressure ranges", np.ptp(trace["standoff"][HALF:]),
          np.ptp(trace["nose_p"][HALF:]))
    return rms


def plot(out, current, prior):
    time = STEPS / RATE
    teal, purple, ink = "#006e73", "#8256a3", "#193247"
    fig, (detail, full) = plt.subplots(2, 1, figsize=(11, 7), height_ratios=[1.6, 1])
    fig.subplots_adjust(left=.107, right=.959, bottom=.094, top=.804, hspace=.46)
    fig.text(.047, .919, "How the 49³ bow shock evolves after t = 16",
             fontsize=20, weight="bold", color=ink)
    fig.text(.048, .866, "Mach 20   /   P1 DG + SSPRK2   /   Density in the 15° nose cone"
             "   /   Every step shown (Δt = 1/196)", color="#485f70", fontsize=11)
    for ax in (detail, full):
        ax.set_yscale("log")
        ax.set_ylabel("Relative mirror RMS", color=ink)
        ax.grid(axis="y", color="#dae4ec", linewidth=.8)
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["bottom", "left"]].set_color("#adbecb")
        ax.tick_params(colors=ink)
        ax.minorticks_off()
        ax.axvline(16, color="#778a9b", linestyle="--", linewidth=1)
    detail.set(xlim=(14, 32), ylim=(1e-12, 1.1e-8), xticks=range(14, 33, 2))
    detail.set_title("Transverse threshold Q > √2", loc="left", color=teal, weight="bold", pad=10)
    detail.axhline(current[HALF], lw=1, ls=":", color="#657c91")
    detail.plot(time, current, color=teal, lw=1.6)
    for step, offset in [(HALF, (6, 14)), (HALF + np.argmin(current[HALF:]), (-30, 12)),
                         (HALF + np.argmax(current[HALF:]), (8, 6)), (STEPS[-1], (-8, -24))]:
        detail.plot(time[step], current[step], "o", color=teal, mec="white", ms=7, clip_on=False)
        label = f"{current[step]:.2e}".replace("e-0", "e−").replace("e-", "e−")
        detail.annotate(label, (time[step], current[step]), xytext=offset, color=ink, weight="bold",
                        textcoords="offset points", ha="left" if offset[0] > 0 else "right",
                        arrowprops=dict(arrowstyle="-", lw=.8, color=ink, shrinkB=5))
    full.set(xlim=(0, 32), xticks=range(0, 33, 2), xlabel="Flow time")
    full.set_title("Full histories", loc="left", color=ink, weight="bold", pad=10)
    full.plot(time, prior, lw=1.1, label="Q > 2", color=purple)
    full.plot(time, current, lw=1.4, label="Q > √2", color=teal)
    full.legend(loc="lower right", ncol=2, frameon=False, bbox_to_anchor=(1, 1.005))
    fig.savefig(out / "bow_shock_49_long.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--output", type=Path, default=HERE / "results")
    args = parser.parse_args()
    current = history(args.root / "sqrt2", "transverse")
    prior = history(args.root / "q2", "acoustic")
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / "bow_shock_49_long.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["step", "sqrt2_mirror_rms", "q2_mirror_rms"])
        writer.writerows(zip(STEPS, current, prior, strict=True))
    plot(args.output, current, prior)
