"""Build the vector figures from the supplied CSV files and analytical checks (Python 3 + NumPy + Matplotlib)."""
import argparse
import csv
from pathlib import Path

import matplotlib
from matplotlib.patches import Rectangle
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib import ticker
import numpy as np

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "figures"
MONOCHROME = False
GRID, FINE, COARSE, STEM = "#dce4e8", "#4cb8ae", "#e6eef3", "#8299a8"
INK, GREEN, RUST, PURPLE, GREY = "#162e44", "#00756c", "#b74724", "#615b9e", "#50677b"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8.4, "text.color": INK,
    "axes.labelcolor": INK, "axes.edgecolor": GREY, "axes.linewidth": .6,
    "xtick.color": GREY, "ytick.color": GREY, "xtick.labelsize": 7.8, "ytick.labelsize": 7.8,
    "axes.spines.top": False, "axes.spines.right": False, "axes.axisbelow": True,
    "legend.frameon": False, "legend.fontsize": 7.5, "lines.linewidth": 1.5,
    "lines.markersize": 4.1, "mathtext.fontset": "dejavusans", "pdf.fonttype": 42,
    "savefig.transparent": True, "axes.titleweight": "bold", "axes.titlesize": 9,
    "axes.titlepad": 8, "axes.titlelocation": "left"
})


def rows(name):
    with (ROOT / "data" / (name + ".csv")).open() as stream:
        return list(csv.DictReader(stream))


def values(data, col):
    return np.array([float(row[col]) for row in data])


def panels(a, b, height=2.6):
    fig, axs = plt.subplots(1, 2, figsize=(6.6, height), layout="constrained")
    for ax, title in zip(axs, [a, b]):
        ax.set_title(title)
        ax.grid(axis="y", color=GRID, linewidth=.6)
        ax.tick_params(length=3)
    return fig, axs


def save(fig, name):
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / (name + ".pdf"), metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def sod():
    fig, (a,b) = panels("a   Contact and shock at 128²", "b   Effect of restoring the contact")
    contact = rows("contact")
    x = values(contact, "x")
    entry, = rows("fronts")
    xc, xs, left, right = (float(entry[k]) for k in ("contact","shock","left","right"))
    a.step([.28,xc,xs,.39], [left,right,.125,.125], where="post", color=INK,
           lw=1.05, label="Exact", zorder=1)
    for flux, marker, color in [("hll","o",RUST),("hllc","s",GREEN)]:
        a.plot(x, values(contact,flux), color=color, marker=marker, lw=1.2, ms=3.7,
               markeredgewidth=.9, mfc="white" if flux=="hll" else color, label=flux.upper())
    a.set(xlim=(.28,.39), ylim=(.09,.53), xticks=np.arange(.28,.40,.02),
          xlabel="Position  x", ylabel="Rest density  ρ")
    a.set_xlim(.28,.39)
    a.legend(loc="upper right",borderaxespad=.3)
    data = rows("sod")
    q = np.arange(3)
    b.axhline(0, color=GREY, lw=.8)
    for col,label,color,shape in [("contact_rho_L1","Contact ρ",GREEN,"o"),
                                  ("rho_L1","Global ρ",INK,"s"),
                                  ("vx_L1","Velocity",PURPLE,"^"), ("p_L1","Pressure",RUST,"D")]:
        pair = values(data,col).reshape(-1,2)
        y = 100 * (pair[:,1] / pair[:,0] - 1)
        b.plot(q,y,marker=shape,ms=4.6,color=color,label=label, lw=1.2,
               mfc="white" if col == "p_L1" else color)
    b.set(xlim=(-.2,2.2), ylim=(-22,5), xticks=q, xticklabels=["64","128","256"],
          xlabel="Cells per axis", ylabel=r"Change in $L^1$ error (%)")
    b.legend(loc="lower center",bbox_to_anchor=(.5,.225),ncols=2, columnspacing=1,
             handlelength=1.35, handletextpad=.45)
    save(fig,"sod")


def sphere():
    fig, (a,b) = panels("a   Limiter used from initialization", "b   Switching the limiter at t = 8", 2.38)
    history, replay = rows("sphere"), rows("switch")
    for col,label,c in [("guarded_36","Guard only", RUST),("damped","With damping",GREEN)]:
        a.plot(values(history,"time"),1e9*values(history,col),color=c,label=label,
               ls="--" if MONOCHROME and col == "guarded_36" else "-")
    a.set(ylabel=r"Mirror asymmetry  ($10^{-9}$)",ylim=(0,12))
    a.legend(loc="upper right", borderaxespad=.1, handlelength=1.8 if MONOCHROME else 1.0)
    for old,new,label,c in [("guarded","guarded_to_damped","Turn on",RUST),
                            ("damped","damped_to_guarded","Turn off",GREEN)]:
        delta = values(replay,new) / values(replay,old) - 1
        b.plot(values(replay,"time"),100*delta,color=c,label=label,lw=1.1,
               ls="--" if MONOCHROME and label == "Turn on" else "-")
    b.set_ylabel("Change from continuing (%)")
    b.axhline(0,color=GREY,lw=.7,zorder=0)
    b.legend(loc="upper left", ncols=2, handlelength=1.8 if MONOCHROME else 1.2)
    lo,hi=b.get_ylim()
    b.set_ylim(lo,hi+.24*(hi-lo))
    for ax in [a,b]:
        ax.set_xlim(8,9.25)
        ax.set_xticks([8,8.25,8.5,8.75,9,9.25])
        ax.set_xlabel("Flow time")
    save(fig,"sphere")


def ensman():
    data = [row for row in rows("ensman") if row["case"] == "cooling"]
    fig, axes = panels("a   Outside the sphere", "b   Across the surface", 2.55)
    for ax, field, label in zip(axes, ("f", "Trad"),
                                (r"RMS difference in  $F/(cE_r)$", r"RMS difference in  $T_r$  (K)")):
        for pair, color, symbol in [("M1-M3", RUST, "o"), ("M2-M3", GREEN, "s")]:
            group = sorted([r for r in data if r["pair"] == pair and r["field"] == field],
                           key=lambda r: int(r["shells"]))
            assert [int(r["shells"]) for r in group] == [80, 160, 320, 640, 1280, 2560, 5120, 10240]
            ax.plot(range(8), values(group, "gap"), color=color, marker=symbol,
                    label=pair.replace("-", " – "))
            if pair == "M1-M3":
                changes = sum(values(group[1:], key) for key in
                              ("first_mesh_change", "second_mesh_change"))
                ax.plot(range(1, 8), changes, color=GREY, ls="--", lw=1.15, marker="^",
                        mfc="white", label="Sum of mesh changes")
        ax.tick_params(axis="x", labelsize=6.6, pad=3)
        ax.set(xlim=(-.22, 7.3), xticks=range(8), xticklabels=[str(80*2**i) for i in range(8)],
               xlabel="Radial shells", ylabel=label)
    axes[0].set_ylim(0, .17)
    axes[0].legend(loc="upper left", ncols=2, borderaxespad=.18, handlelength=1.3,
                   frameon=True, facecolor="white", framealpha=1, edgecolor="none",
                   columnspacing=1.3, handletextpad=.45)
    axes[1].set_yscale("log")
    axes[1].set_ylim(5, 1600)
    axes[1].set_yticks([10, 30, 100, 300, 1000], ["10", "30", "100", "300", "1000"])
    axes[1].yaxis.set_minor_locator(ticker.NullLocator())
    save(fig, "ensman")


def patches():
    leaves = rows("leaves")
    fig, axes = plt.subplots(1, 2, figsize=(6.5, 3.15), layout="constrained")
    for ax, layout, title in zip(axes, ("patch", "octree"),
                                 ("a   Clustered patches", "b   Octree blocks")):
        ax.set_title(title)
        ax.set_aspect("equal")
        area = 0
        for r in leaves:
            if r["layout"] != layout or int(r["levels"]) != 1:
                continue
            level = int(r["level"])
            width = 20 * 2**level
            x, y, z, x1, y1, z1 = [int(r[k]) / width for k in
                                   ("x0", "y0", "z0", "x1", "y1", "z1")]
            if z <= 0.5 < z1:
                ax.add_patch(Rectangle((x, y), x1-x, y1-y, edgecolor=INK,
                                       facecolor=FINE if level else COARSE, lw=.85))
                area += (x1-x)*(y1-y)
        assert abs(area-1) < 1e-12
        ticks = [0, 0.2, 0.4, 0.6, 0.8, 1]
        ax.set(xlim=(0, 1), ylim=(0, 1), xticks=ticks, yticks=ticks, xlabel="x", ylabel="y")
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_color(INK)
    save(fig, "patches")


def slope_basis():
    fig, axes = panels(r"a   Early window,  $7 < t \leq 16$", r"b   Late window,  $16 < t \leq 32$", 2.44)
    for ax, end in zip(axes, ("16", "32")):
        cases = [r for r in rows("bow") if r["end"] == end]
        x = values(cases, "n")
        old, new = values(cases, "adaptive"), values(cases, "primitive")
        ax.vlines(x, old, new, lw=1.3, color=STEM)
        ax.scatter(x, old, s=24, color=RUST, label="Conserved", zorder=3)
        ax.scatter(x, new, s=24, marker="s", color=GREEN, label="Primitive", zorder=3)
        ax.set_yscale("log")
        ax.set(xticks=x, xlim=(19, 67), xlabel="Cells per axis", ylim=(2e-15, 2e-8))
        ax.set_yticks(10.**np.arange(-14,-7,2))
        ax.yaxis.set_minor_locator(ticker.NullLocator())
    axes[0].set_ylabel(r"Peak mirror asymmetry  $\mathcal{A}$")
    axes[0].legend(loc="lower center", ncols=2, handletextpad=.1, columnspacing=1)
    save(fig, "slope_basis")


def force_peaks():
    fig, axes = panels("a   Centered sphere", "b   Displaced sphere", height=2.42)
    for ax, source in zip(axes, ("fields", "shifted")):
        records = rows("nodal_hermite_spectrum_" + source)
        for col, color, marker, label, style in [
                ("old", GREY, "o", "Earlier row", "--"),
                ("new", GREEN, "s", "Corrected row", "-")]:
            data = sorted([r for r in records if r["M"] == "32" and r["projection"] == col],
                          key=lambda r: r["method"])
            assert [r["method"] for r in data] == ["jet1", "jet2", "jet3"]
            ax.plot([1, 2, 3], 1e6 * values(data, "max_force"), color=color, marker=marker,
                    markerfacecolor="white" if col == "old" else color, lw=1.6, markersize=5,
                    linestyle=style, label=label)
        ax.set(xticks=[1, 2, 3], xlim=(.86, 3.14), xlabel="Hermite degree",
               ylim=(1.64, 3.23), yticks=[1.8, 2.2, 2.6, 3.0])
    axes[0].set_ylabel(r"Peak force error  ($10^{-6}$)")
    axes[0].legend(loc="upper left")
    save(fig, "force_peaks")


def study(name):
    with (ROOT / "studies" / (name + ".csv")).open() as stream:
        return list(csv.DictReader(stream))


def rotating_blast():
    data = study("sedov/profiles")
    fig, axes = plt.subplots(2, 3, figsize=(6.6, 3.16), sharex=True, sharey="row",
                             height_ratios=(2, 1), layout="constrained")
    for level, (ax, residual) in enumerate(axes.T, 1):
        table = [r for r in data if int(r["levels"]) == level]
        x = values(table, "radius")
        ax.set_title(f"{'abc'[level-1]}   Finest spacing 1/{16 << level}")
        ax.plot(x, values(table, "rho_fixed"), color=GREEN, label="Stationary")
        ax.plot(x, values(table, "rho_rotating"), "--", color=RUST, label="Rotating")
        ax.set_ylim(0, 2.95)
        residual.axhline(0, color=GREY, lw=.7)
        residual.plot(x, values(table, "rotating_minus_fixed"), color=PURPLE, lw=1.25)
        residual.set(xlabel="Radius", xlim=(0, .32), xticks=[0, .1, .2, .3],
                     ylim=(-.20, .20), yticks=[-.15, 0, .15])
        for panel in (ax, residual):
            panel.grid(axis="y", color=GRID, linewidth=.6)
    axes[0, 0].set_ylabel("Mean density")
    axes[1, 0].set_ylabel("Difference")
    axes[0, 0].legend(loc="upper left", handlelength=1.8, borderaxespad=.1)
    save(fig, "rotation")


def patch_speedup():
    runs = study("hpx/hpx_patches_integrated")
    layouts = [(5, "64² Sod · 5"), (448, "64² Sod · 448"), (1, "12³ Sedov · 1"),
               (7, "20³ Sedov · 7"), (76, "12³ Sedov · 76")]
    fig, axes = plt.subplots(1, 2, figsize=(6.6, 2.44), sharey=True, layout="constrained")
    for sub, ax in enumerate(axes):
        ax.set_title(("a   Synchronized", "b   Subcycled")[sub])
        ax.axvline(1, lw=.9, ls="--", color=GREY)
        for i, (key, marker, color) in enumerate([("rk", "o", GREEN), ("ader", "D", RUST)]):
            gains = []
            for count, _ in layouts:
                group = [r for r in runs if r["integrator"] == key and int(r["patches"]) == count
                         and int(r["subcycle"]) == sub]
                times = [np.median([float(r["seconds"]) for r in group if int(r["parallel"]) == mode])
                         for mode in (0, 1)]
                gains.append(times[0] / times[1])
            y = np.arange(len(layouts)) + .24 * (i - .5)
            ax.hlines(y, 1, gains, color=color, lw=1.15, alpha=.75)
            ax.plot(gains, y, marker, color=color, label=key.upper(), ms=5)
        ax.set(xlim=(.78, 3.8), xticks=[1, 1.5, 2, 2.5, 3, 3.5], ylim=(4.55, -.58),
               xlabel="Serial time / parallel time")
        ax.grid(axis="x", color=GRID, lw=.55)
    axes[0].set_yticks(range(len(layouts)), [row[1] for row in layouts])
    axes[0].legend(loc="center right", borderaxespad=.15)
    save(fig, "hpx")


def cuda_speedup():
    runs = study("cuda/speedups")
    fig, axes = panels("a   Quadro P400 · Xeon Gold 5118", "b   A100 · Xeon Platinum 8358", 2.58)
    for ax, host in zip(axes, ["MrCharlie", "Queen Bee"]):
        ax.axhline(1, ls=":", color=GREY, lw=1)
        for kernel, label, color, style in [("volume", "Resident volume", GREEN, "o-"),
                                            ("RK stage", "RK derivative with transfers", RUST, "s--")]:
            table = sorted((r for r in runs if r["host"] == host and r["variant"] == "Euler 3D HLLC"
                            and r["kernel"] == kernel), key=lambda r: int(r["side"]))
            x = values(table, "side")
            band = (dict(facecolor="0.92", edgecolor="0.5",
                         hatch="////" if kernel == "volume" else "\\\\" * 2)
                    if MONOCHROME else dict(color=color, alpha=.23))
            ax.fill_between(x, values(table, "p10_paired"), values(table, "p90_paired"),
                            lw=0, **band)
            ax.plot(x, values(table, "speedup"), style, color=color, label=label)
        ax.set_xscale("log", base=2)
        ax.set_yscale("log", base=2)
        ax.set_xticks(x, [str(int(t)) for t in x])
        ax.set_yticks([.125, .25, .5, 1, 2, 4, 8, 16, 32], ["⅛", "¼", "½", "1", "2", "4", "8", "16", "32"])
        ax.set(ylim=(.085, 64), xlabel="Cells per axis")
        ax.xaxis.set_minor_locator(ticker.NullLocator())
    axes[0].set_ylabel("CPU time / GPU time")
    axes[0].legend(loc="upper left")
    save(fig, "cuda")


def radiation_profiles():
    fig, (a, b) = panels("a   Energy near the emitting surface", "b   Expansion of the dusty shell", 2.65)
    for rank, color, style in [(1, RUST, "-"), (2, GREEN, "--"), (3, PURPLE, "-.")]:
        table = study(f"catalog/emitting_sphere_m{rank}")
        x = values(table, "r")
        if rank == 1:
            a.plot(x, values(table, "E_exact"), ":", color=INK, label="Transport", lw=1.9)
        a.plot(x, values(table, "E"), style, color=color, label=f"M{rank}")
        table = study(f"catalog/dusty_shell_m{rank}")
        r = values(table, "r")
        x, h = 4 * r / (r[0] + r[-1]), 4 / len(r)
        mass = values(table, "rho") * (x**2 + h**2 / 12)
        b.plot(x, mass / (h * mass.sum()), style, color=color, label=f"M{rank}")
    a.axvline(1, color=GREY, lw=.7, alpha=.6)
    a.set(xlim=(.6, 1.6), ylim=(0, 1.05), xlabel="Radius / emitter radius", ylabel="Radiation energy density")
    b.set(xlim=(1.4, 2.4), xlabel=r"Radius $x = r/R_0$", ylabel=r"Mass fraction per unit $x$")
    b.set_ylim(bottom=0)
    a.legend(loc="upper right")
    b.legend(loc="upper right")
    save(fig, "radiation_profiles")


def patch_sod():
    fig, axes = panels("a   Time at equal error", "b   Error at equal time", 2.6)
    colors = (GREEN, RUST, INK)
    for ax, suffix, coord, label in zip(axes, ("error", "time"), ("target", "seconds"),
                                       (r"Target $L^1$ error", "Wall time (s)")):
        ax.axhline(1, lw=.8, color=GREY, zorder=0)
        table = rows("patch_equal_" + suffix)
        for field, name, color, marker in zip(("rho_L1", "vx_L1", "p_L1"),
                                              ("Density", "Velocity", "Pressure"),
                                              colors, ("o", "s", "^")):
            records = [r for r in table if r["field"] == field]
            ax.plot(values(records, coord), 1 + values(records, "change_pct")/100,
                    marker=marker, color=color, label=name, lw=1.15, ms=3.5)
        mean = [r for r in rows("patch_ratios") if r["ratio"] != suffix]
        ax.plot(values(mean, "target"), values(mean, "geometric_mean"),
                color=PURPLE, ls="--", lw=1.7, label="Geometric mean")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.yaxis.set_minor_locator(ticker.NullLocator())
        ax.set_xlabel(label)
        ax.xaxis.set_minor_locator(ticker.NullLocator())
    axes[0].set_xticks([.004, .006, .01, .018], ["0.004", "0.006", "0.010", "0.018"])
    axes[0].set(ylim=(.82, 1.185), ylabel="HLLC / HLL")
    axes[1].set_xticks([1.1, 2, 5, 10, 20, 36], ["1.1", "2", "5", "10", "20", "36"])
    axes[1].set_ylim(.925, 1.075)
    axes[0].set_yticks([.85, .9, .95, 1., 1.05, 1.1, 1.15], ["0.85", "0.90", "0.95", "1", "1.05", "1.10", "1.15"])
    axes[1].set_yticks([.94, .97, 1., 1.03, 1.06], ["0.94", "0.97", "1", "1.03", "1.06"])
    axes[1].legend(loc="lower left", ncols=2, handlelength=1.3, columnspacing=1.3,
                   handletextpad=.4, bbox_to_anchor=(0, -.025))
    save(fig, "patch_sod")


def mms():
    fig, axs = plt.subplots(1,3,figsize=(6.65,2.6),sharey=True,layout="constrained")
    table = rows("mms")
    for a,mode,title in zip(axs, ["hydro","radiation","coupled"],
                            ["a   Euler gas",r"b   $\mathrm{M}_1$ radiation",r"c   Coupled gas and $\mathrm{M}_1$"]):
        a.set_title(title)
        a.set_yscale("log")
        a.set_xlim(-.2,2.23)
        a.set_ylim(1.e-8,2.e-2)
        a.set_xticks([0,1,2],["8","16","32"])
        a.set_yticks(10.**np.arange(-8,-1))
        a.yaxis.set_minor_locator(ticker.NullLocator())
        a.grid(axis="y",color=GRID,lw=.6)
        for s,c,marker in [(1,GREY,"o"),(2,RUST,"s"),(3,GREEN,"^"),(4,PURPLE,"D")]:
            sub = [d for d in table if d["field"]=="all" and d["mode"]==mode and int(d["order"])==s]
            assert [int(d["width"]) for d in sub] == [8,16,32]
            y = values(sub,"relative_l2")
            a.plot([0,1,2],y,marker=marker,color=c,ms=4)
            a.annotate(f"{s}",(2,y[-1]),(4,0),textcoords="offset points",va="center",
                       color=c,weight="bold",fontsize=8)
    axs[0].set_ylabel(r"Aggregate relative $L^2$ error")
    axs[1].set_xlabel("Cells per axis")
    save(fig,"mms")


def transfers():
    """Analytical responses, independent of solver logs and regression counts."""
    fig, axs = plt.subplots(1, 3, figsize=(6.65, 2.15), layout="constrained")
    for ax, title in zip(axs, ("a   WENO trace", "b   Particle mesh", "c   Dust slip")):
        ax.set_title(title)
        ax.grid(axis="y", color=GRID, lw=.6)
        ax.tick_params(length=3)

    # A jump one face to the right of the central mean. Fit both candidates
    # independently in the reference coordinates used in the paper.
    ax = axs[0]
    xi = np.linspace(-1., 1., 241)
    optimal = xi / 4 + (3 * xi**2 - 1) / 24
    right = xi / 2
    d = np.array([.75, .125, .125])
    beta = np.array([4 / 3, 0, 1])
    alpha = d * (1 + ((5 / 3) / (beta + 1 / 64))**2)
    p0 = (optimal - d[2] * right) / d[0]
    weighted = (alpha[0] * p0 + alpha[2] * right) / alpha.sum()
    assert abs(optimal[-1] - 1 / 3) < 1.e-15 and 0 < weighted[-1] < 0.001
    ax.plot(xi, optimal, color=RUST, ls="--", label="Quadratic")
    ax.plot(xi, weighted, color=GREEN, label="CWENOZ")
    ax.set(xlim=(-1, 1), ylim=(-.16, .4), xticks=[-1, 0, 1],
           xlabel=r"Cell coordinate $\xi$")
    ax.legend(loc="upper left", handlelength=1.4, borderaxespad=.1)

    ax = axs[1]
    phase = np.linspace(0., 1., 241)
    for offset, style, color in [(.25, "-", GREEN), (.5, "--", RUST)]:
        response = np.abs(1 - offset + offset * np.exp(1j * np.pi * phase))**2
        assert np.isclose(response[0], 1)
        assert np.isclose(response[-1], (1 - 2 * offset)**2)
        ax.plot(phase, response, style, color=color, label=f"f = {offset:g}")
    ax.set(xlim=(0, 1), ylim=(0, 1.05), xticks=[0, .5, 1],
           xlabel=r"Wavenumber $kh/\pi$")
    ax.legend(loc="lower left", handlelength=1.4, borderaxespad=.1)

    ax = axs[2]
    x = np.linspace(0., 5., 241)
    ax.plot(x, 1 / (1 + x), color=GREEN, label="Implicit")
    ax.plot(x, np.exp(-x), color=RUST, ls="--", label="Exact")
    ax.set(xlim=(0, 5), ylim=(0, 1.05), xticks=[0, 1, 2, 3, 4, 5],
           xlabel="Step in stopping times")
    ax.legend(loc="upper right", handlelength=1.4, borderaxespad=.1)
    save(fig, "transfers")


def gravity_cost():
    """Compare matched warm measurements, including all three force components."""
    path = ROOT / "studies" / "interfaces" / "scaling.csv"
    with path.open() as stream:
        data = [r for r in csv.DictReader(stream) if (r["nodes"], r["sites"]) == ("4", "32")]
    fig, axs = panels("a   Periodic wave", "b   Isolated sphere", 2.85)
    for ax, case in zip(axs, ("periodic", "isolated")):
        for method, name, color, marker, style in [
                ("mg", "MG", PURPLE, "s", "-."), ("fft2", "FFT2", RUST, "^", "--"),
                ("fft4", "FFT4", GREEN, "o", "-")]:
            runs = sorted((r for r in data if r["solver"] == method and r["boundary"] == case),
                          key=lambda r: int(r["n"]))
            assert [int(r["n"]) for r in runs] == [64, 128, 256]
            x = values(runs, "force_ms")
            y = values(runs, "force_l2")
            assert np.all(np.diff(x) > 0) and np.all(np.diff(y) < 0)
            ax.loglog(x, y, color=color, marker=marker, ls=style, label=name)
        ax.set(xlabel="Warm solve and force time (ms)", xlim=(1.45, 1050), ylim=(5.e-9, .007))
        ax.set_xticks([2, 10, 50, 200, 800], labels=["2", "10", "50", "200", "800"])
        ax.minorticks_off()
    axs[0].set_ylabel(r"Relative force error ($L^2$)")
    axs[1].legend(loc="lower left", handlelength=2.5)
    save(fig, "gravity_cost")


def stellar_balance():
    with (ROOT / "studies/adaptive/balanced.csv").open() as stream:
        data = list(csv.DictReader(stream))
    n = values(data, "width")
    fig, (a, b) = panels("a   Central density at $t=2$", "b   Magnetic field at $t=0$")
    a.plot(n, values(data, "discrete_ppm"), "s--", color=RUST, label="Numerical curl")
    a.plot(n, values(data, "analytic_ppm"), "o-", color=GREEN, label="Analytic curl")
    a.set(ylabel="Signed change (ppm)", ylim=(-6, .2))
    a.axhline(0, color=GREY, lw=.7)
    a.legend(loc="upper right")
    b.plot(n, values(data, "initial_div_rms") * 1.e7, "o-", color=GREEN)
    b.set(ylabel=r"RMS divergence ($10^{-7}$)", ylim=(0, 6))
    for ax in (a, b):
        ax.set(xlabel="Elements per axis", xticks=n, xlim=(6, 34))
    save(fig, "stellar_balance")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("selection", nargs="*", default=["sod","sphere","mms","ensman","patches","slope_basis","rotation","patch_sod","force_peaks",
                      "hpx","cuda","radiation_profiles","transfers","gravity_cost","stellar_balance"])
    parser.add_argument("--output", type=Path, default=OUT, help="Figure directory")
    parser.add_argument("--monochrome", action="store_true", help="Draw a print edition in gray")
    args = parser.parse_args()
    OUT = args.output
    MONOCHROME = args.monochrome
    if MONOCHROME:
        INK, GREEN, RUST, PURPLE, GREY = "0", "0.04", "0.38", "0.21", "0.30"
        GRID, FINE, COARSE, STEM = "0.86", "0.62", "0.97", "0.60"
        plt.rcParams.update({
            "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": GREY,
            "xtick.color": GREY, "ytick.color": GREY, "hatch.linewidth": .45,
        })
    for name in args.selection:
        {"stellar_balance": stellar_balance, "gravity_cost": gravity_cost, "transfers": transfers, "hpx": patch_speedup, "cuda": cuda_speedup, "radiation_profiles": radiation_profiles,
         "rotation": rotating_blast, "force_peaks": force_peaks, "patch_sod": patch_sod,
         "sod": sod, "sphere": sphere, "mms": mms, "ensman": ensman, "patches": patches, "slope_basis": slope_basis}[name]()
