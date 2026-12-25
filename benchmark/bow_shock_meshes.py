"""Compare the guarded and damped P1 sphere runs. See bow_shock_meshes.md."""
import argparse
from array import array
import csv
import math
import mmap
from pathlib import Path
import statistics
import struct

SIZES = (25, 37, 49, 61)
SOLVERS = ("guarded", "damped")
GAMMA = 5 / 3
MACH = 20
P1 = 1 / (GAMMA * MACH**2)
P2 = P1 + 2 * (1 - 1 / MACH**2) / (GAMMA + 1)
M2SQ = (2 + (GAMMA - 1) * MACH**2) / (2 * GAMMA * MACH**2 - (GAMMA - 1))
P0 = P2 * (1 + (GAMMA - 1) * M2SQ / 2)**(GAMMA / (GAMMA - 1))


def write(path, rows):
    with path.open("w", newline="") as f:
        out = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def history(path, n, end):
    with path.open() as f:
        data = csv.DictReader(f)
        columns = {k: array("d") for k in data.fieldnames}
        for row in data:
            for k, val in row.items():
                columns[k].append(float(val))
    times = columns["time"]
    assert len(times) == 4 * n * end + 1
    assert all(abs(t - i / (4 * n)) < 1e-13 for i, t in enumerate(times))
    assert all(all(map(math.isfinite, a)) for a in columns.values())
    assert min(columns["min_thermal_fraction"]) > .001
    for k in ("mass_error", "energy_error"):
        assert max(map(abs, columns[k])) < 1e-11
    return columns


def field(path, n):
    """Read only the two fields needed for the comparisons into memory."""
    rho, pressure = array("d"), array("d")
    with path.open("rb") as f, mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as buf:
        assert len(buf) == 48 * n**3
        for x, y, z, r, e, tracer in struct.iter_unpack("=6d", buf):
            assert 0 < tracer < math.inf and 0 < r < math.inf
            rho.append(r)
            p = (GAMMA - 1) * (e - .5 * (x*x + y*y + z*z) / r)
            assert 0 < p < math.inf
            pressure.append(p)
    return rho, pressure


def shape(n, fields, h, end):
    """Reconstruct the published angular diagnostics and pressure crossings."""
    rho, pressure = fields
    c = n // 2
    dx = 1.25 / n
    center = (c * n + c) * n
    line = pressure[center:center + n]
    last = 4 * n * end
    assert math.isclose(h["nose_p"][last], line[0], rel_tol=1e-13)

    def crossing(f):
        target = P1 + f * (P2 - P1)
        k = max(k for k, p in enumerate(line) if p >= target)
        return dx * (k + .5 + (line[k] - target) / (line[k] - line[k+1]))

    standoff = crossing(.5)
    assert abs(standoff - h["standoff"][last]) < 1e-12
    width = crossing(.1) - crossing(.9)
    k = min(range(n), key=lambda k: abs((k + .5) * dx - .12))
    r = center + k
    neighbors = sum(rho[r+d] for d in (-n*n, -n, n, n*n)) / 4
    angular = [math.tan((i - c) * 2 * math.pi / (3*n))**2 for i in range(n)]
    err = norm = rough = inner = 0.
    for i in range(n):
        for j in range(n):
            if angular[i] + angular[j] > math.tan(math.pi/12)**2:
                continue
            for k in range(n):
                if (k + .5) * dx > .35:
                    break
                x = (i * n + j) * n + k
                u = rho[x]
                norm += 2 * u*u
                err += (u - rho[x + (n-1-2*i)*n*n])**2 + (u - rho[x + (n-1-2*j)*n])**2
                if (k + .5) * dx <= .14:
                    inner += 2 * u*u
                    rough += (rho[x-n] - 2*u + rho[x+n])**2 + (rho[x-n*n] - 2*u + rho[x+n*n])**2
    assert math.isclose(math.sqrt(err/norm), h["mirror_rms"][last], rel_tol=1e-12)
    return dict(standoff_R=standoff, width_cells=width/dx, width_R=width, nose_p=line[0],
                nose_error_pct=100*(line[0]/P0 - 1), roughness=math.sqrt(rough/inner)/4,
                axis_excess_pct=100*(rho[r]/neighbors - 1), min_rho=min(rho), min_p=min(pressure))


def distances(a, n, b, m):
    """Relative L1 differences of piecewise constant fields on the common spherical sector."""
    # Overlay the two partitions in integer units of 1/(nm) to avoid thin
    # spurious intervals at shared faces. Map each slab to its two cell indices.
    cuts = sorted(set(range(0, n*m + 1, m)) | set(range(0, n*m + 1, n)))
    cells = [(x // m, x // n) for x in cuts[:-1]]
    radius3 = [(1 + 1.25*x/(n*m))**3 for x in cuts]
    layers = [(i, j, (b3-a3)/3) for (i, j), a3, b3 in zip(cells, radius3, radius3[1:])]
    edges = [math.tan(math.pi/3 * (2*x/(n*m) - 1)) for x in cuts]

    def area(x, y):
        return math.atan2(x*y, math.sqrt(1 + x*x + y*y))

    ra, pa = a
    rb, pb = b
    dr = dp = sr = sp = omega = 0.
    for (i, u), x0, x1 in zip(cells, edges, edges[1:]):
        for (j, v), y0, y1 in zip(cells, edges, edges[1:]):
            solid = area(x1, y1) - area(x1, y0) - area(x0, y1) + area(x0, y0)
            assert solid > 0
            omega += solid
            ia, ib = (i*n+j)*n, (u*m+v)*m
            for k, l, shell in layers:
                w = solid * shell
                r, p = rb[ib+l], pb[ib+l]
                dr += w * abs(ra[ia+k] - r)
                dp += w * abs(pa[ia+k] - p)
                sr += w * r
                sp += w * p
    assert math.isclose(omega, 4*math.atan2(3, math.sqrt(7)), rel_tol=1e-12)
    return dict(rho_rel_L1=dr/sr, p_rel_L1=dp/sp)


def windows(n, end, h):
    left = 4*n*{16: 7, 32: 16, 40: 32}[end]
    right = 4*n*end
    rms = h["mirror_rms"]
    steps = range(left+1, right+1)
    peak = max(steps, key=rms.__getitem__)
    standoff = h["standoff"][right-16*n:right+1]
    return dict(peak=rms[peak], peak_step=peak, peak_time=peak/(4*n),
                median=statistics.median(rms[left+1:right+1]), endpoint=rms[right],
                largest_rise=max(rms[k]-rms[k-1] for k in steps),
                max_ratio=max(rms[k]/rms[k-1] for k in steps),
                standoff_range_last4=max(standoff)-min(standoff),
                mass=max(map(abs, h["mass_error"][:right+1])),
                energy=max(map(abs, h["energy_error"][:right+1])),
                min_thermal=min(h["min_thermal_fraction"][:right+1]),
                rescaled_pct=100*h["rescaled"][right]/(2*right*n**3))


def convergence(work, sizes=SIZES):
    rows, norms, samples = [], [], []
    for end in (16, 32):
        previous = {}
        for n in sizes:
            current, rms = {}, {}
            for solver in SOLVERS:
                name = work / "data" / f"{solver}_{n}"
                h = history(name.with_suffix(".csv"), n, 32)
                if end == 16:
                    rms[solver] = h["mirror_rms"]
                path = name.with_name(name.name + ("_16.bin" if end == 16 else ".bin"))
                current[solver] = field(path, n)
                rows.append(dict(n=n, solver=solver, end=end, **windows(n, end, h),
                                 **shape(n, current[solver], h, end)))
                if previous:
                    delta = distances(previous[solver], prev_n, current[solver], n)
                    norms.append(dict(end=end, first=solver, n=prev_n, second=solver, m=n, **delta))
            norms.append(dict(end=end, first="guarded", n=n, second="damped", m=n,
                              **distances(current["guarded"], n, current["damped"], n)))
            if end == 16:
                samples.extend(traces(n, rms["guarded"], rms["damped"]))
            previous, prev_n = current, n
    return rows, norms, samples


def traces(n, a, b):
    """Keep the quarter-time history and the extrema of both windows."""
    assert a[0] == b[0]
    sample = set(range(0, len(a), n))
    for left, right in ((7, 16), (16, 32)):
        steps = range(4*n*left+1, 4*n*right+1)
        for rms in (a, b):
            sample.add(max(steps, key=rms.__getitem__))
            k = max(steps, key=lambda i: rms[i]-rms[i-1])
            sample.update((k-1, k))
    for i in sorted(sample):
        yield dict(n=n, step=i, time=i/(4*n), guarded=a[i], damped=b[i])


def waves(work, solvers=SOLVERS):
    rows = []
    for solver in solvers:
        for mode in ("wave", "limited", "uniform"):
            previous = None
            for n in ((11,) if mode == "uniform" else SIZES):
                name = f"{solver}_{mode}" + ("" if mode == "uniform" else f"_{n}")
                prefix = work / "smooth" / name
                h = history(prefix.with_suffix(".csv"), n, .25)
                data = dict(s.split("=") for s in prefix.with_suffix(".log").read_text().split())
                assert int(data["n"]) == n and float(data["t"]) == .25
                error = float(data["density_L1"])
                order = "" if previous is None else math.log(previous/error)/math.log(n/prev_n)
                rows.append(dict(solver=solver, mode=mode, n=n, density_L1=error,
                                 order=order, Linf=float(data["Linf"]), rescaled=int(h["rescaled"][-1])))
                previous, prev_n = error, n
    return rows


def second_seed(work):
    rows = []
    for n in SIZES:
        for solver in SOLVERS:
            a = history(work / "second" / f"{solver}_{n}.csv", n, 16)
            with (work / "data" / f"{solver}_{n}.csv").open() as f:
                assert a["mirror_rms"][0] != float(next(csv.DictReader(f))["mirror_rms"])
            rows.append(dict(n=n, solver=solver, initial=a["mirror_rms"][0],
                             **windows(n, 16, a)))
        assert rows[-1]["initial"] == rows[-2]["initial"]
    return rows


def extension(work):
    """Verify the original overlap and retain every step around and beyond t=32."""
    n = 49
    rms = {}
    for solver in SOLVERS:
        name = f"{solver}_{n}.csv"
        old = history(work / "data" / name, n, 32)
        new = history(work / "extension" / name, n, 40)
        for key, series in old.items():
            # The boundary-flux reduction order can vary between OpenMP runs.
            if key not in ("mass_error", "energy_error"):
                assert series == new[key][:len(series)]
        rms[solver] = new["mirror_rms"]
    return [dict(step=k, time=k/(4*n), guarded=rms["guarded"][k], damped=rms["damped"][k])
            for k in range(31*4*n, 40*4*n+1)]


def plot(out):
    """Regenerate the summary directly from the archived CSVs."""
    import matplotlib as mpl
    mpl.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    def read(suffix):
        with (out / f"bow_shock_meshes{suffix}.csv").open() as f:
            return list(csv.DictReader(f))

    navy, gray, teal, blue, rust = "#173447", "#516774", "#007568", "#365d93", "#b34825"
    mpl.rcParams.update({"text.color": navy, "font.size": 10, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.spines.left": False,
                         "axes.edgecolor": "#afc0c6", "xtick.color": gray, "ytick.color": navy,
                         "xtick.major.size": 0, "ytick.major.size": 0, "axes.axisbelow": True})
    fig, (peaks, fields) = plt.subplots(1, 2, figsize=(12, 5), gridspec_kw={"width_ratios": [1.35, 1]})
    fig.subplots_adjust(left=.073, right=.965, top=.71, bottom=.17, wspace=.28)
    fig.text(.025, .92, "Mach 20 bow shock on four meshes", fontsize=17, weight="bold")
    fig.text(.026, .86, "P1 DG    /    Guarded corner limiting with and without extra slope damping"
             "    /    MrCharlie", color=gray)
    peaks.set_title("Peak mirror RMS   ·   damped / guarded", loc="left", weight="bold", pad=26)
    peaks.set_xscale("log")
    peaks.axvline(1, color=navy, lw=1.2, zorder=1)
    peaks.grid(axis="x", color="#dce4e8")
    runs = read("")
    mx = 1
    for j, (rows, end, legend, marker, color) in enumerate([
            (runs, 16, "Early", "o", blue), (read("_seed"), 16, "Early, seed 12346", "s", rust),
            (runs, 32, "Late", "D", teal)]):
        data = {(int(r["n"]), r["solver"]): float(r["peak"]) for r in rows if int(r.get("end", 16)) == end}
        x = [data[n, "damped"]/data[n, "guarded"] for n in SIZES]
        y = [3-i + .21*(1-j) for i in range(4)]
        mx = max(mx, max(x), 1/min(x))
        peaks.hlines(y, 1, x, color=color, lw=1.5)
        peaks.scatter(x, y, label=legend, marker=marker, s=42, color=color, zorder=3)
    ticks = [1]
    for tick in (2, 5, 10, 20, 50, 100, 200, 500):
        ticks = [1/tick] + ticks + [tick]
        if tick > mx * 1.05:
            break
    peaks.set_xticks(ticks, [f"{t:g}×" for t in ticks])
    peaks.minorticks_off()
    peaks.set_xlim(ticks[0]*.95, ticks[-1]*1.05)
    peaks.set_yticks(range(3, -1, -1), [f"{n}³" for n in SIZES], fontsize=11)
    peaks.set_ylim(-.5, 3.5)
    peaks.legend(loc="lower left", bbox_to_anchor=(-.03, 1), ncol=3, frameon=False,
                 borderpad=0, fontsize=9.5, handletextpad=.2, columnspacing=1.25)
    fields.set_title("3D field difference on successive grids", loc="left", weight="bold", pad=26)
    fields.grid(axis="y", color="#dce4e8")
    norms = read("_l1")
    height = 117 * max(float(r[k]) for r in norms if r["end"] == "32"
                       for k in ("p_rel_L1", "rho_rel_L1"))
    for key, color in (("p_rel_L1", blue), ("rho_rel_L1", teal)):
        for solver in SOLVERS:
            y = [100*float(r[key]) for r in norms if r["end"] == "32" and r["first"] == r["second"] == solver]
            if solver == "guarded":
                fields.plot(range(3), y, "o-", lw=1.75, color=color, markersize=10, mfc="white", mew=1.7)
            else:
                fields.plot(range(3), y, "o", color=color, markersize=5)
                for i, val in enumerate(y):
                    fields.text(i, val+.05*height, f"{val:.2f}%", ha="center", color=color, fontsize=9.5)
    fields.set_xlim(-.25, 2.25)
    fields.set_ylim(0, height)
    fields.yaxis.set_major_formatter(mpl.ticker.PercentFormatter(100, decimals=0))
    fields.set_xticks(range(3), [f"{n}³ → {m}³" for n, m in zip(SIZES, SIZES[1:])])
    handles = [Line2D([], [], color=c, lw=2, label=s) for c, s in ((blue, "Pressure"), (teal, "Density"))]
    fields.legend(handles=handles, loc="lower left", bbox_to_anchor=(-.02, 1), ncol=2,
                  borderpad=0, frameon=False, fontsize=9.5)
    fig.text(.073, .067, "← Better symmetry", color=teal, weight="bold")
    fig.text(.516, .067, "Worse symmetry →", color=rust, weight="bold", ha="right")
    fig.text(.608, .067, "Rings show guarded values. Dots show damped values.", color=gray, fontsize=9)
    fig.text(.073, .016, "Early  7 < t ≤ 16     •     Late  16 < t ≤ 32     •     Seed 12345 unless marked",
             fontsize=9, color=gray)
    fig.text(.608, .016, "Volume-weighted relative L¹ at t = 32", fontsize=9, color=gray)
    fig.savefig(out / "bow_shock_meshes.png", dpi=160)
    plt.close(fig)

    if (out / "bow_shock_meshes_49.csv").exists():
        data = read("_49")
        fig, ax = plt.subplots(figsize=(10, 3.35))
        fig.subplots_adjust(left=.087, right=.967, bottom=.19, top=.82)
        fig.text(.025, .91, "49³ bow shock beyond the original stop time", weight="bold", fontsize=14)
        t = [float(r["time"]) for r in data]
        ax.axvline(32, color=gray, lw=1, ls="--")
        ax.grid(axis="y", which="major", lw=.7, color="#dce4e8")
        for solver, color in zip(SOLVERS, (blue, rust)):
            ax.semilogy(t, [float(r[solver]) for r in data], color=color, lw=2, label=solver.title())
        ax.set_xlim(31, 40)
        ax.set_xlabel("Flow time", labelpad=4)
        ax.set_ylabel("Relative mirror RMS")
        ax.minorticks_off()
        fig.legend(loc="upper right", ncol=2, frameon=False, bbox_to_anchor=(.982, 1.01))
        fig.savefig(out / "bow_shock_meshes_49.png", dpi=160)
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path, nargs="?")
    parser.add_argument("--plot-only", action="store_true")
    parser.add_argument("--extension", action="store_true", help="Also compare the runs to t=40 on 49³")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.plot_only:
        plot(args.output)
        return
    if not args.work:
        parser.error("supply the run directory or use --plot-only")
    args.output.mkdir(exist_ok=True, parents=True)
    base = "bow_shock_meshes"
    rows, norms, samples = convergence(args.work)
    for suffix, table in [("", rows), ("_l1", norms), ("_history", samples),
                          ("_waves", waves(args.work)), ("_seed", second_seed(args.work))]:
        write(args.output / f"{base}{suffix}.csv", table)
    if args.extension:
        write(args.output / f"{base}_49.csv", extension(args.work))


if __name__ == "__main__":
    main()
