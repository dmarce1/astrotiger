"""Build the vector figures from the supplied CSV files (Python 3 + NumPy + Matplotlib)."""
import argparse
import csv
from pathlib import Path

import matplotlib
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
            assert [int(r["shells"]) for r in group] == [80, 160, 320, 640]
            ax.plot(range(4), values(group, "gap"), color=color, marker=symbol,
                    label=pair.replace("-", " – "))
            if pair == "M1-M3":
                changes = sum(values(group[1:], key) for key in
                              ("first_mesh_change", "second_mesh_change"))
                ax.plot(range(1, 4), changes, color=GREY, ls="--", lw=1.15, marker="^",
                        mfc="white", label="Sum of mesh changes")
        ax.set(xlim=(-.18, 3.18), xticks=range(4), xticklabels=["80", "160", "320", "640"],
               xlabel="Radial shells", ylabel=label)
    axes[0].set_ylim(0, .151)
    axes[0].legend(loc="upper left", ncols=2, borderaxespad=.18, handlelength=1.3,
                   columnspacing=1.3, handletextpad=.45)
    axes[1].set_yscale("log")
    axes[1].set_ylim(7, 1600)
    axes[1].set_yticks([10, 30, 100, 300, 1000], ["10", "30", "100", "300", "1000"])
    axes[1].yaxis.set_minor_locator(ticker.NullLocator())
    save(fig, "ensman")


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
    parser.add_argument("selection", nargs="*", default=["sod","sphere","mms","ensman"])
    for name in parser.parse_args().selection:
        {"sod": sod, "sphere": sphere, "mms": mms, "ensman": ensman}[name]()
