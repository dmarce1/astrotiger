"""Build the vector figures from the supplied CSV files (Python 3 + NumPy + Matplotlib)."""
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
OUT.mkdir(exist_ok=True)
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
        ax.grid(axis="y", color="#dce4e8", linewidth=.6)
        ax.tick_params(length=3)
    return fig, axs


def save(fig, name):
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
        a.plot(values(history,"time"),1e9*values(history,col),color=c,label=label)
    a.set(ylabel=r"Mirror asymmetry  ($10^{-9}$)",ylim=(0,12))
    a.legend(loc="upper right", borderaxespad=.1, handlelength=1.0)
    for old,new,label,c in [("guarded","guarded_to_damped","Turn on",RUST),
                            ("damped","damped_to_guarded","Turn off",GREEN)]:
        delta = values(replay,new) / values(replay,old) - 1
        b.plot(values(replay,"time"),100*delta,color=c,label=label,lw=1.1)
    b.set_ylabel("Change from continuing (%)")
    b.axhline(0,color=GREY,lw=.7,zorder=0)
    b.legend(loc="upper left", ncols=2, handlelength=1.2)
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
                                       facecolor="#4cb8ae" if level else "#e6eef3", lw=.85))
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
        ax.vlines(x, old, new, lw=1.3, color="#8299a8")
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
    fig, axes = panels("a   Centred sphere", "b   Displaced sphere", height=2.42)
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


def rotating_blast():
    data = rows("radial")
    fig, panels = plt.subplots(2, 2, figsize=(6.6, 3.12), height_ratios=[1.8, 1],
                               sharex=True, layout="constrained")
    for level, title in enumerate(("a   One refinement level", "b   Two refinement levels")):
        ax, residual = panels[:, level]
        table = [r for r in data if int(r["levels"]) == level + 1 and r["directions"] == "262144"]
        radius = values(table, "radius")
        ax.set_title(title)
        ax.plot(radius, values(table, "rho_fixed"), color=INK, lw=1.9, label="Stationary")
        ax.plot(radius, values(table, "rho_rotating"), color=RUST, lw=1.2, ls="--", label="Rotating")
        ax.set(xlim=(0, .5), ylim=(0, 2.4))
        residual.axhline(0, color=GREY, lw=.65)
        residual.plot(radius, values(table, "rotating_minus_fixed"), color=GREEN, lw=1.2)
        residual.set(xlabel="Radius", ylim=(-.21,.21), yticks=[-.2,0,.2])
        for panel in (ax, residual):
            panel.grid(axis="y", color="#dce4e8", lw=.6)
            panel.tick_params(length=3)
    panels[0, 0].legend(loc="upper right", handlelength=2.2, frameon=True, facecolor="white", framealpha=1, edgecolor="none")
    panels[0, 0].set_ylabel("Mean density")
    panels[1, 0].set_ylabel(r"$\Delta\rho$")
    save(fig, "rotation")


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
        a.grid(axis="y",color="#dce4e8",lw=.6)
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


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("selection", nargs="*", default=["sod","sphere","mms","ensman","patches","slope_basis","rotation","patch_sod","force_peaks"])
    for name in parser.parse_args().selection:
        {"rotation": rotating_blast, "force_peaks": force_peaks, "patch_sod": patch_sod,
         "sod": sod, "sphere": sphere, "mms": mms, "ensman": ensman, "patches": patches, "slope_basis": slope_basis}[name]()
