"""Draw from validated traces in the diagnosis directory."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from analyze import log, peak, rows

orange, blue, green = "#b84520", "#135e92", "#07756d"
fig, (a, b) = plt.subplots(1, 2, figsize=(11.4, 4.5), gridspec_kw={"width_ratios": [1.3, 1]})
fig.subplots_adjust(left=0.08, bottom=0.20, right=0.98, top=0.81, wspace=0.23)
fig.suptitle(r"Helmholtz Sedov  •  Density symmetry at $\epsilon = 10^{-2.5}$",
             fontsize=15, y=0.98, weight="bold")
for ax in (a, b):
    ax.set_yscale("log")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#dde2e7", linewidth=0.7)
    ax.tick_params(labelsize=9)
a.set_title("Largest difference per accepted step", fontsize=11, loc="left")
b.set_title("Change six reset decisions once", fontsize=11, loc="left")
for flux, color in (("hll", orange), ("hllc", blue)):
    times = [float(l.split(",")[2]) for l in log(flux) if l.startswith("cfl,")]
    y = peak(rows(flux)[6:], "rho").reshape(-1, 4).max(axis=1)
    a.plot(times, np.where(y > 0, y, np.nan), color=color, label=flux.upper(), lw=1.35)
    if flux == "hll":
        first = times[292]
a.set(xlabel="Time at start of step", ylabel="Max. absolute difference in mean density",
      xlim=(0, 0.1), ylim=(3e-17, 1))
a.axvline(first, ls=":", lw=1.2, color="#495463")
a.text(first + 0.002, 1.4e-14, "First asymmetric\nHLL reset", fontsize=9)
a.legend(loc="lower right", frameon=False)
b.axvline(1, color="#495463", lw=1.1, ls=":")
for name, color, label, mark in (("reference", orange, "HLL replay", "o"),
                                  ("paired", green, "+ 6 matching resets", "s")):
    b.plot(range(12), peak(rows(name)[6:], "rho"), color=color, lw=1.7, label=label, marker=mark, ms=4)
b.set_xticks(range(12), ["1", "2", "3", "F"] * 3)
for x, step in enumerate([293, 294, 295]):
    b.text(x * 4 + 1.5, -0.17, f"Step {step}", transform=b.get_xaxis_transform(),
           va="top", ha="center", fontsize=9)
for x in (3.5, 7.5):
    b.axvline(x, color="#d7dfe6", lw=1.0)
b.set(xlim=(-0.5, 11.5), ylim=(1e-4, 0.1))
b.legend(loc="upper left", fontsize=9, framealpha=1, edgecolor="none")
fig.text(0.08, 0.018, "The three RK stages are shown in evaluation order. F marks the final combination.",
         color="#415164", fontsize=9)
fig.savefig("symmetry.png", dpi=165)
