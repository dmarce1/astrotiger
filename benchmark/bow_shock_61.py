"""Diagnose the 61³ DG bow shock from the standalone replay described in bow_shock_61.md."""
import argparse
import csv
from pathlib import Path

import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

from bow_shock import HERE, nose_cap, radii, save_csv

N = 61
RATE = 4 * N
END = 16 * RATE


def history(root, name, start, stride):
    data = np.genfromtxt(root / f"{name}.csv", names=True, delimiter=",")
    steps = np.arange(start, END + 1, stride)
    np.testing.assert_allclose(data["time"], steps / RATE, atol=1e-13, rtol=0)
    assert (data["min_thermal_fraction"] > .001).all()
    assert np.max(np.abs(data["mass_error"])) < 1e-11
    assert np.max(np.abs(data["energy_error"])) < 1e-11
    return steps, data["mirror_rms"]


def summarize(root, out):
    runs = dict(seeded=history(root, "seeded", 0, 1),
                uniform=history(root, "uniform", 0, N),
                early=history(root, "early", 1586, N),
                late=history(root, "late", 2928, N),
                eight=history(root, "eight", 2928, N))
    baseline = runs["seeded"][1]
    for name in ("early", "late", "eight"):
        steps, rms = runs[name]
        assert rms[0] == baseline[steps[0]]
    with (HERE / "results/bow_shock_dg_history.csv").open() as f:
        old = [float(r["mirror_rms"]) for r in csv.DictReader(f)
               if r["solver"] == "new" and int(r["n"]) == N]
    np.testing.assert_allclose(baseline[::N], old, rtol=1e-9, atol=0)
    # Two stages, three face directions and two reflection axes per step.
    flags = np.loadtxt(root / "seeded.counts", delimiter=",").reshape(END, 2, 3, 2, 7)
    np.testing.assert_array_equal(flags[:, 0, 0, 0, 0], np.arange(1, END + 1))
    radial = flags[:, :, 2, :, 4].sum(axis=(1, 2)).astype(int)
    angular = flags[:, :, :2, :, 4].sum(axis=(1, 2, 3)).astype(int)
    transverse = flags[..., 5].sum(axis=(1, 2, 3)).astype(int)
    samples = {name: dict(zip(steps, values)) for name, (steps, values) in runs.items()}
    rows = []
    for step in range(0, END + 1, N):
        window = slice(max(0, step - N), step)
        rows.append(dict(step=step, time=step / RATE,
                         **{k: s.get(step, "") for k, s in samples.items()},
                         normal_radial=radial[window].sum(), normal_angular=angular[window].sum(),
                         transverse=transverse[window].sum()))
    save_csv(out / "bow_shock_61.csv", rows)
    for name, (steps, values) in runs.items():
        peak = np.argmax(values[1:]) + 1
        print(name, "peak after start", values[peak], steps[peak]/RATE, "final", values[-1])
    print("Switch mismatches", radial.sum(), angular.sum(), transverse.sum())
    # The short replays start at t=8.25. The single-stage test ends at step 2037.
    steps = np.arange(2013, 2075)
    short = {}
    for name in ("unchanged", "mid", "single", "direct"):
        trace = np.genfromtxt(root / f"{name}.csv", names=True, delimiter=",")
        stop = 2037 if name in ("direct", "single") else 2074
        np.testing.assert_allclose(trace["time"], np.arange(2013, stop+1)/RATE, atol=1e-13, rtol=0)
        values = trace["mirror_rms"]
        if name in ("unchanged", "direct"):
            np.testing.assert_array_equal(values, baseline[2013:stop+1])
        if name == "single":
            np.testing.assert_array_equal(values[:-1], baseline[2013:2037])
        assert values[0] == baseline[2013]
        short[name] = dict(zip(steps[:len(values)], values, strict=True))
    save_csv(out / "bow_shock_61_replay.csv",
             [dict(step=s, time=s/RATE, seeded=baseline[s], mid=short["mid"][s],
                   single=short["single"].get(s, "")) for s in steps])
    print("Step 2037, baseline and four-point replay", baseline[2037], short["single"][2037])
    return runs


def localize(root, final):
    rho = np.memmap(root / "seeded.bin", dtype="=f8", mode="r", shape=(N, N, N, 6))[..., 3]
    cap = nose_cap(N)
    inner = rho[:, :, :np.count_nonzero(radii(N) <= .35)]
    diff = sum((inner - np.flip(inner, axis=d))**2 for d in (0, 1))
    total = diff[cap].sum()
    np.testing.assert_allclose(np.sqrt(total / (2 * (inner[cap]**2).sum())), final, rtol=1e-10)
    layers = diff[:, :, 9:11].sum(axis=2)
    offset = abs(np.arange(N) - N//2)
    group = (offset[:, None] == 3) & (offset[None, :] == 7)
    columns = group | group.T
    assert cap[columns].all()
    print("Two layers, eight columns, intersection (%)",
          100*layers[cap].sum()/total, 100*diff[columns].sum()/total,
          100*layers[columns].sum()/total)
    # RMS over two layers and two reflection axes, in freestream density units.
    return np.sqrt(layers / 4), columns


def switches(root, out):
    # The probe logs mismatches with |Δ mass flux| > 1e-9. The direction and
    # angular offsets refer to the outer cell of each radial face.
    cap = nose_cap(N)
    with (root / "seeded.events").open() as stream:
        by_pair = {}
        records = []
        for row in csv.reader(stream):
            step, stage, d, axis, i, j, k, q = map(int, row[:8])
            if d != 2 or not cap[i+N//2, j+N//2] or step <= 12*RATE:
                continue
            a, b, u, v = map(float, row[8:12])
            assert min(a, b) <= 2 < max(a, b) and min(u, v) > 0
            assert row[14:16] == ["0", "0"]
            key = (stage, axis, i, j, k, q)
            by_pair.setdefault(key, []).append((step, a, b, float(row[16])))
            if step > END - 12:
                records.append(dict(step=step, stage=stage, axis=axis, i=i, j=j, k=k, lane=q,
                                    ratio=a, mirror_ratio=b, abs_mass_flux_difference=float(row[16])))
    assert len(by_pair) == 4
    for key, values in by_pair.items():
        step, a, b, flux = np.array(values).T
        np.testing.assert_array_equal(step, np.arange(12*RATE+1, END+1))
        assert np.all(np.diff(a > 2)) and np.all(np.diff(b > 2))
        print("Alternating pair", key, len(step), "flux range", min(flux), max(flux))
    save_csv(out / "bow_shock_61_switches.csv", records)
    return np.array(by_pair[1, 0, -7, 3, 11, 0][-12:]).T


def plot(runs, switch, mismatch, columns, out):
    mpl.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "text.color": "#152b40", "axes.labelcolor": "#23384e",
                         "xtick.color": "#384b5e", "ytick.color": "#384b5e",
                         "axes.edgecolor": "#a6b3be"})
    fig = plt.figure(figsize=(14, 7.4))
    fig.text(.06, .919, "Where the 61³ bow shock loses symmetry", fontsize=22, weight="bold")
    fig.text(.06, .858, "Mach 20   /   P1 DG + SSPRK2   /   HLLC with shock control   /   Corrected corner limiter",
             fontsize=12, color="#475f71")
    ax = fig.add_axes([.09, .398, .482, .355])
    hist = fig.add_axes([.09, .125, .482, .143])
    ax.set_title("Relative mirror RMS in the 15° cone vs. flow time", loc="left", pad=12, weight="bold")
    colors = {"seeded": "#b24221", "early": "#007676", "late": "#6645a1", "uniform": "#758496",
              "eight": "#2571ac"}
    labels = {"seeded": "Seeded", "early": "Blend from 6.5", "late": "Blend from 12",
              "uniform": "Uniform", "eight": "8 faces from 12"}
    for name, (steps, values) in runs.items():
        keep = steps >= 6*RATE
        ax.semilogy(steps[keep]/RATE, values[keep], lw=2.2 if name != "seeded" else 1.7,
                    color=colors[name], label=labels[name], ls="--" if name == "eight" else "-")
    ax.set(ylabel="Relative mirror RMS", xlim=(6, 16))
    ax.grid(axis="y", color="#dce3e9", linewidth=.8)
    ax.set_xticks(range(6, 17))
    ax.legend(frameon=False, fontsize=9.7, loc="lower left", bbox_to_anchor=(.007, .065), ncol=2)
    hist.set_title("A reflected pair over 12 steps", loc="left", weight="bold", pad=10)
    step, a, b, _ = switch
    hist.axhline(2, ls="--", lw=1.3, color="#536171")
    hist.plot(step, a, "o-", lw=1.8, ms=4, color="#b24221", label="(−7, +3)")
    hist.plot(step, b, "s-", lw=1.8, ms=4, color="#2571ac", label="(+7, +3)")
    hist.set(xlabel="Completed step", ylabel="Pressure ratio", xticks=step[1::2],
             yticks=[1.995, 2, 2.005], ylim=(1.993, 2.006))
    hist.ticklabel_format(style="plain", useOffset=False, axis="y")
    hist.legend(frameon=False, fontsize=9.7, ncol=2, loc="lower right",
                bbox_to_anchor=(1.02, 1.04), columnspacing=1, handlelength=1.6)
    panel = fig.add_axes([.648, .231, .318, .522])
    panel.set_title("Shock layers at t = 16", loc="left", weight="bold", pad=12)
    panel.set(xlabel="Angular cell offset  i", ylabel="Angular cell offset  j")
    s = slice(N//2 - 9, N//2 + 10)
    image = panel.imshow(mismatch[s, s].T, extent=(-9.5, 9.5, -9.5, 9.5), origin="lower",
                         norm=LogNorm(1e-7, 1e-2, clip=True), cmap="magma", interpolation="nearest")
    theta = np.linspace(0, 2*np.pi, 360)
    edge = np.tan(np.pi/12)
    panel.plot(np.arctan(edge*np.cos(theta))*N/(2*np.pi/3),
               np.arctan(edge*np.sin(theta))*N/(2*np.pi/3), "--", color="white", lw=1.25)
    i, j = np.where(columns)
    panel.scatter(i-N//2, j-N//2, facecolors="none", edgecolors="#74ffff", s=108, linewidth=1.3)
    panel.set(xticks=range(-8, 9, 4), yticks=range(-8, 9, 4))
    bar = fig.colorbar(image, cax=fig.add_axes([.669,.109,.276,.019]), orientation="horizontal")
    bar.set_label("Local RMS density difference  /  ρ∞")
    fig.savefig(out / "bow_shock_61.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--output", type=Path, default=HERE / "results")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    runs = summarize(args.root, args.output)
    switch = switches(args.root, args.output)
    mismatch, columns = localize(args.root, runs["seeded"][1][-1])
    plot(runs, switch, mismatch, columns, args.output)
