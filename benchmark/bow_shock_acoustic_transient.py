"""Analyze the 61^3 P1 acoustic gate experiment, using full steps for the peak."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

rate = 244
base = Path(__file__).resolve().parent / "results"
stem = "bow_shock_acoustic_transient"
labels = {
    "prev": "Neither",
    "normalOnly": "Normal only",
    "transverseOnly": "Transverse only",
    "ac": "Both",
    "local": "Local reversal through step 375",
    "precise": "32 bisections",
    "uniform": "Zero seed amplitude",
    "early976": "Transverse reverted at 4",
    "early1342": "Transverse reverted at 5.5",
    "oldT": "Transverse reverted at 6.5",
    "oldN": "Normal reverted at 6.5",
    "both": "Both reverted at 6.5",
    "refine": "32 bisections from 6.5",
    "same": "Unchanged from 6.5",
}


def history(path):
    with path.open() as f:
        return {round(float(row["time"]) * rate): float(row["mirror_rms"])
                for row in csv.DictReader(f)}


def verify(folder, data):
    for tag, archive in (("prev", "continuous_61_long"), ("ac", "acoustic_61")):
        ref = history(base / f"bow_shock_{archive}.csv")
        samples = range(0, 2319, 61)
        assert all(data[tag][step] == ref[step] for step in samples), tag
    for tag in ["initial", "observed", "same"]:
        h = history(folder / (tag + ".csv"))
        expected = {"initial": (0, 976), "observed": (976, 2318), "same": (1586, 2135)}
        first, last = expected[tag]
        assert list(h) == list(range(first, last + 1, 61 if tag == "initial" else 1))
        assert all(v == data["ac"][s] for s, v in h.items()), tag


def peak(h):
    # Compare every run over a common window ending at 8.75.
    return max(range(7 * rate + 1, 2136), key=h.__getitem__)


def tabulate(data, output):
    with (output / f"{stem}.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["case", "start", "stop", "rms_8.5", "peak_step_7_to_8.75",
                         "peak_time_7_to_8.75", "peak_rms_7_to_8.75", "peak_time_7_to_9.5",
                         "peak_rms_7_to_9.5"])
        for tag, h in data.items():
            pk = peak(h)
            ext = max(range(7 * rate + 1, 2319), key=h.__getitem__) if 2318 in h else None
            writer.writerow([tag, min(h) / rate, max(h) / rate, h[2074], pk, pk / rate, h[pk],
                             ext / rate if ext else "", h[ext] if ext else ""])
            print(f"{tag:16}   t=8.5 {h[2074]:.6g}    peak {h[pk]:.6g} at {pk / rate:.6g}")
    with (output / f"{stem}_history.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["step", "time", *data])
        for s in range(4 * rate, 2319):
            writer.writerow([s, f"{s / rate:.9f}", *[f"{h[s]:.8g}" if s in h else ""
                                                      for h in data.values()]])


def flags(folder, output):
    # One record per RK stage. Counts are comparison counts, not numbers of unique faces.
    a = np.concatenate([np.loadtxt(folder / f, delimiter=",") for f in ["early.log", "trace.log"]])
    np.testing.assert_array_equal(2 * (a[:, 0] - 1) + a[:, 1], np.arange(2 * 2318))
    changed = a[a[:, 5] > 0]
    print("transverse changes", len(changed), "stages, last step", int(changed[-1, 0]))
    with (output / f"{stem}_flags.csv").open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["time_end", "mirror_normal", "mirror_transverse", "criterion_normal",
                    "criterion_transverse", "max_weight_gap", "max_mass_flux_gap",
                    "unequal_scales", "max_scale_gap"])
        for block in a.reshape(-1, 122, 10):
            w.writerow([block[-1, 0] / rate, *block[:, 2:6].sum(0).astype(int),
                        *block[:, 6:8].max(0), int(block[:, 8].sum()), block[:, 9].max()])
    for t0, t1 in [(0, 4), (4, 6.5), (6.5, 8.5), (8.5, 9.5)]:
        b = a[int(488 * t0):int(488 * t1)]
        print("stages", t0, t1, b[:, 2:6].sum(0), b[:, 6:8].max(0),
              int(b[:, 8].sum()), b[:, 9].max())


def density(path):
    # A .rho file is the same central cutout saved for small transfers across hosts.
    cutout = path.with_suffix(".snap.rho")
    if cutout.exists():
        return np.fromfile(cutout).reshape(17, 17, 17)
    u = np.memmap(path, dtype="=f8", mode="r", offset=68, shape=(63, 63, 63, 4, 6))
    return u[23:40, 23:40, 1:18, 0, 3].copy()


def spatial(folder, output, data):
    x = np.tan(np.arange(-8, 9) * 2 * np.pi / (3 * 61))**2
    cap = x[:, None] + x[None, :] <= np.tan(np.pi / 12)**2
    profiles = {}
    with (output / f"{stem}_layers.csv").open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["case", "time", "largest_column_fraction", "max_abs_delta_rho",
                    *[f"k{k}" for k in range(1, 18)]])
        for tag in ("prev", "ac"):
            for step in range(976, 2197, 122):
                r = density(folder / f"{tag}{step}.snap")
                delta = np.array([r - np.flip(r, axis=ax) for ax in (0, 1)]) * cap[None, :, :, None]
                e = np.sum(delta**2, axis=0)
                rms = np.sqrt(e.sum() / (2 * np.sum(r[cap]**2)))
                np.testing.assert_allclose(rms, data[tag][step], rtol=1e-12, atol=0)
                profile = e.sum(axis=(0, 1)) / e.sum()
                profiles[tag, step] = profile
                frac = e.sum(axis=2).max() / e.sum()
                w.writerow([tag, step / rate, frac, np.abs(delta).max(), *profile])
                if step == 2074:
                    print(tag, "layers 8-11", profile[7:11].sum(), "max column", frac)
    return profiles


def pinpoint(folder, output, data):
    point = history(folder / "point.csv")
    assert list(point) == list(range(1952, 2075))
    assert all(point[s] == data["ac"][s] for s in range(1952, 2025))
    a = np.loadtxt(folder / "trace.log", delimiter=",")
    b = np.loadtxt(folder / "point.log", delimiter=",")
    np.testing.assert_array_equal(2 * (b[:, 0] - 1953) + b[:, 1], np.arange(244))
    scales = np.loadtxt(folder / "scales.log", delimiter=",")
    near = scales[(scales[:, 0] > 1586) & (scales[:, 0] <= 2074)]
    print("scale gaps", len(near), "layers", np.unique(near[:, 5]), "sizes", np.unique(near[:, 6]))
    print("first stage of step 2025", near[(near[:, 0] == 2025) & (near[:, 1] == 0)])
    with (output / f"{stem}_spike.csv").open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["step", "time", "baseline", "four_cells", "baseline_max_mass_flux_gap",
                    "four_cells_max_mass_flux_gap"])
        for s, val in point.items():
            if s > 1952:
                w.writerow([s, s / rate, data["ac"][s], val, a[2 * (s - 976) - 1, 7],
                            b[2 * (s - 1952) - 1, 7]])
    print("four cells", point[2025], point[2074])


def map_changes(folder, output, data):
    h = history(folder / "mapped.csv")
    assert list(h) == list(range(976, 1343))
    assert all(h[s] == data["ac"][s] for s in h)
    d, i, j, k, count = np.loadtxt(folder / "mapped.faces", delimiter=",", dtype=int).T
    # A face normal to angular coordinate d is half a cell below the stored index.
    u = i - .5 * (d == 0)
    v = j - .5 * (d == 1)
    du = 2 * np.pi / (3 * 61)
    angle = np.rad2deg(np.arctan(np.hypot(np.tan(u * du), np.tan(v * du))))
    with (output / f"{stem}_faces.csv").open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["direction", "k", "distinct_faces", "face_stages", "min_angle_deg", "max_angle_deg"])
        for direction in np.unique(d):
            for layer in np.unique(k[d == direction]):
                m = (d == direction) & (k == layer)
                w.writerow([direction, layer, m.sum(), count[m].sum(), angle[m].min(), angle[m].max()])
    print("changed faces, face-stages, angles", len(d), count.sum(), angle.min(), angle.max())


def draw(data, profiles, output):
    navy, red, green, blue = "#152f49", "#b1372a", "#008072", "#336d98"
    plt.rcParams.update({"font.size": 10, "text.color": navy, "axes.labelcolor": navy,
                         "xtick.color": navy, "ytick.color": navy, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.edgecolor": "#9baaba"})
    fig = plt.figure(figsize=(11.5, 7.3), layout="constrained")
    gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 1], width_ratios=[1.08, 1])
    ax, bars, radial = fig.add_subplot(gs[0, :]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])
    fig.suptitle("61³ Mach 20 bow shock   /   P1 DG density symmetry", fontsize=16, weight="bold")
    for panel in (ax, bars, radial):
        panel.set_axisbelow(True)
        panel.grid(axis="y", color="#dee5eb", lw=.7)
    for tag, color, title in [("prev", blue, "Any compression"), ("ac", red, "Acoustic criterion")]:
        h = data[tag]
        steps = np.arange(5 * rate, 2319)
        y = 1e9 * np.array([h[s] for s in steps])
        ax.plot(steps / rate, y, lw=1.15, color=color, label=title)
        ax.scatter(steps[::61] / rate, y[::61], color=color, edgecolor="white", lw=.65, s=26, zorder=4)
    pk = peak(data["ac"])
    ax.annotate(f"Step {pk}   ·   t = {pk / rate:.3f}", (pk / rate, 1e9 * data["ac"][pk]),
                xytext=(7.15, 12.3), arrowprops=dict(arrowstyle="->", color=navy), weight="bold")
    ax.set(xlim=(5, 9.5), ylim=(0, 13.6), xlabel="Flow time", ylabel="Relative mirror RMS  (×10⁻⁹)")
    ax.legend(loc="upper left", frameon=False)
    ax.set_title("Every step, with the original quarter-time samples marked", loc="left", pad=8)
    tags = ["prev", "normalOnly", "transverseOnly", "ac"]
    values = [data[tag][2074] * 1e9 for tag in tags]
    p = bars.bar(range(4), values, color=[blue, "#6399b9", green, red], width=.66)
    bars.bar_label(p, fmt="%.2f", padding=3)
    bars.set_xticks(range(4), ["Neither", "Normal\nonly", "Transverse\nonly", "Both"])
    bars.set(ylabel="Relative mirror RMS  (×10⁻⁹)", ylim=(0, 12))
    bars.set_title("Where the acoustic criterion applies from t = 0", loc="left", pad=9)
    for tag, dx, color, label in [("prev", -.2, blue, "Any compression"), ("ac", .2, red, "Acoustic")]:
        y = profiles[tag, 2074] * 100
        radial.bar(np.arange(1, 18) + dx, y, width=.39, color=color, label=label)
    radial.set(xlim=(.4, 17.6), xticks=[1, 3, 5, 7, 9, 11, 13, 15, 17], ylim=(0, 29),
               ylabel="Share of squared difference (%)", xlabel="Radial cell from the wall")
    radial.set_title("Where the density difference occurs", loc="left", pad=9)
    radial.legend(frameon=False, fontsize=9, loc="upper left")
    fig.supxlabel("Both lower panels show t = 8.5 in the 15° nose cone.", fontsize=10, color=navy)
    fig.savefig(output / f"{stem}.png", dpi=170)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--output", type=Path, default=base)
    args = parser.parse_args()
    args.output.mkdir(exist_ok=True, parents=True)
    data = {tag: history(args.folder / f"{tag}.csv") for tag in labels}
    verify(args.folder, data)
    tabulate(data, args.output)
    flags(args.folder, args.output)
    map_changes(args.folder, args.output, data)
    pinpoint(args.folder, args.output, data)
    profiles = spatial(args.folder, args.output, data)
    draw(data, profiles, args.output)


if __name__ == "__main__":
    main()
