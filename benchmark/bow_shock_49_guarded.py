"""Compare guarded P1 corner limiting with both archived 49³ bow shock histories."""
import argparse
import csv
from pathlib import Path

import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

from bow_shock import HERE
from bow_shock_49_long import HALF, RATE, STEPS, verify_field, verify_trace

CASES = {"sqrt2": "Q > √2", "q2": "Q > 2"}
TIME = STEPS / RATE


def summarize(label, rms):
    print(label)
    for start, end in [(7, 16), (16, 32), (21.75, 22.25), (23.5, 24),
                       (26, 27), (27, 28), (28, 29), (31.75, 32)]:
        lo, hi = int(start * RATE), int(end * RATE)
        peak = lo + 1 + rms[lo + 1:hi + 1].argmax()
        print(f"  {start} < t <= {end}: {rms[peak]:.6e} at step {peak} (t={TIME[peak]:.6f})")
    # Include the change from t=16 to the first step of the extension.
    change = np.diff(rms[HALF:])
    step = HALF + 1 + change.argmax()
    late = rms[HALF + 1:]
    print("  Largest late increase", change.max(), "at step", step)
    print("  Largest late growth factor", (late / rms[HALF:-1]).max())
    print("  Late samples above 1e-9", (late > 1e-9).sum())
    print("  Late median", np.median(late), "final", late[-1])


def compare(root):
    old = np.genfromtxt(HERE / "results/bow_shock_49_long.csv", names=True, delimiter=",")
    np.testing.assert_array_equal(old["step"], STEPS)
    pairs = {}
    for key, label in CASES.items():
        original = old[f"{key}_mirror_rms"]
        path = root / key
        trace = np.genfromtxt(path / "sphere.csv", names=True, delimiter=",")
        verify_trace(trace)
        verify_field(path / "sphere.bin", trace[-1])
        guarded = trace["mirror_rms"]
        np.testing.assert_equal(guarded[0], original[0])
        print(label, "minimum mean thermal fraction", trace["min_thermal_fraction"].min())
        print("Final standoff and nose pressure", trace["standoff"][-1], trace["nose_p"][-1])
        summarize("16 bisections", original)
        summarize("Guarded", guarded)
        pairs[key] = original, guarded
    return pairs


def plot(pairs, out):
    ink, rust, teal = "#182f46", "#b4532b", "#006f75"
    fig, axes = plt.subplots(2, 1, figsize=(11, 7.3), sharex=True, sharey=True)
    fig.subplots_adjust(top=.792, bottom=.092, left=.108, right=.962, hspace=.36)
    fig.text(.049, .921, "Guarded corner limiting on the 49³ bow shock", weight="bold",
             fontsize=20, color=ink)
    fig.text(.05, .869, "Mach 20   /   P1 DG + SSPRK2   /   15° nose cone   /   Every step from t = 7",
             fontsize=11, color="#495f73")
    for ax, (key, label) in zip(axes, CASES.items(), strict=True):
        original, guarded = pairs[key]
        ax.set_yscale("log")
        ax.set_xlim(7, 32)
        ax.set_ylabel("Relative mirror RMS", color=ink)
        ax.grid(axis="y", color="#dce5ed", lw=.8)
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["bottom", "left"]].set_color("#adbecb")
        ax.tick_params(colors=ink, labelbottom=True)
        ax.axvline(16, lw=1.1, ls="--", color="#687b8e")
        ax.minorticks_off()
        ax.set_xticks(range(8, 33, 2))
        ax.set_title(f"Transverse pressure ratio  {label}", color=ink, loc="left",
                     weight="bold", pad=10)
        for values, color, name in [(original, rust, "16 bisections"),
                                    (guarded, teal, "36 bisections + guard")]:
            keep = TIME >= 7
            ax.plot(TIME[keep], values[keep], lw=1.5, label=name, color=color)
            peak = HALF + 1 + values[HALF + 1:].argmax()
            ax.plot(TIME[peak], values[peak], "o", ms=7, mec="white", color=color, clip_on=False)
    axes[0].legend(ncol=2, loc="lower right", bbox_to_anchor=(1, 1.015), frameon=False)
    axes[1].set_xlabel("Flow time", color=ink)
    fig.savefig(out / "bow_shock_49_guarded.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--output", type=Path, default=HERE / "results")
    args = parser.parse_args()
    pairs = compare(args.root)
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / "bow_shock_49_guarded.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["step", "sqrt2_mirror_rms", "q2_mirror_rms"])
        writer.writerows(zip(STEPS, pairs["sqrt2"][1], pairs["q2"][1], strict=True))
    plot(pairs, args.output)
