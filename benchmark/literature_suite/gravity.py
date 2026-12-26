"""AstroTiger gravity comparisons G01 through G08.

reduce(data, run=None) creates a compact gravity.npz in each case directory.
It only needs NumPy. Copy these archives with their parent directory names.
plot(data, out, run=None) uses the archives or extracts directly from CSV.
Pass a problem name to either function to process one run.
"""

from itertools import islice
from pathlib import Path
import re

import numpy as np


_GROUPS = (
    ("binary_potential",),
    ("maclaurin_spheroid",),
    ("gravity_prism",),
    ("jeans_stable", "jeans_unstable"),
    ("gravitating_slab",),
    ("evrard",),
    ("cloud_freefall",),
    ("synchronized_binary",),
)
_NAMES = tuple(name for group in _GROUPS for name in group)
_STATIC = {
    "binary_potential": (
        ("_single", "Single sphere", "x"),
        ("", "Aligned pair", "x"),
        ("_oblique", "Oblique pair", "oblique"),
    ),
    "maclaurin_spheroid": (("", "Equatorial", "x"), ("", "Polar", "z")),
    "gravity_prism": (
        ("_cube", "Cube", "x"),
        ("", "Centred prism", "x"),
        ("_translated", "Offset prism", "x"),
    ),
}


def _sources(data, run):
    root = Path(data)
    if run is None and root.name in _NAMES and (root / "run.log").is_file():
        run = root.name
    names = _NAMES if run is None else (str(run),)
    for name in names:
        if name not in _NAMES:
            raise ValueError(f"Unknown gravity problem {name}")
        directory = root / name
        archive = directory / "gravity.npz"
        if not directory.is_dir():
            directory = root
            archive = root / ("gravity.npz" if root.name == name else f"{name}.gravity.npz")
        if archive.is_file() or (directory / f"{name}.csv").is_file():
            yield name, directory, archive
        elif run is not None:
            raise FileNotFoundError(f"No gravity data for {name} in {root}")


def _metrics(log, case=None):
    """Keep the reported full-volume diagnostics separate from line samples."""
    if case is not None:
        log = "\n".join(line for line in log.splitlines()
                        if f"case={case}" in line.split())
    return {key: float(value) for key, value in re.findall(
        r"\b([A-Za-z_]\w*)=([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\b", log)}


def _table(path, indices=None, columns=None):
    """Read only requested samples, in native (i, j, k) order, with k fastest."""
    with path.open("rb") as stream:
        header = stream.readline().decode("ascii").strip().split(",")
        labels = header if columns is None else columns
        use = [header.index(key) for key in labels]

        def selected():
            start = 0
            for row in indices:
                row = int(row)
                record = next(islice(stream, row - start, None), None)
                if record is None:
                    raise ValueError(f"Truncated {path} before sample {row}")
                yield record
                start = row + 1

        rows = stream if indices is None else selected()
        return np.loadtxt(rows, delimiter=",", dtype=[(key, "f8") for key in labels],
                          usecols=use, ndmin=1)


def _indices(n, direction):
    i, mid = np.arange(n, dtype=np.int64), n // 2
    if direction == "z":
        return (mid * n + mid) * n + i
    if direction == "oblique":
        # y = z, choosing the nearest cell to x = y/2. Both reference and
        # mesh fields are sampled at the same actual off-axis cell centres.
        return ((n // 4 + i // 2) * n + i) * n + i
    return (i * n + mid) * n + mid


def _extract(directory, name):
    logpath = directory / "run.log"
    if not logpath.exists():
        logpath = directory / f"{name}.log"
    with logpath.open(errors="replace") as stream:
        log = "\n".join(line.strip() for line in stream if "=" in line)
    n = int(_metrics(log)["width"])
    result = {"log": np.array(log)}
    path = directory / f"{name}.csv"
    if name in _STATIC:
        for index, (suffix, _, direction) in enumerate(_STATIC[name]):
            result[f"cut{index}"] = _table(directory / f"{name}{suffix}.csv",
                                             _indices(n, direction))
        return result

    result["history"] = _table(directory / f"{name}_history.csv")
    if name == "synchronized_binary":
        rho = _table(path, range(n // 2, n ** 3, n), ["rho"])
        result["plane"] = rho["rho"].reshape(n, n).T
    elif name == "evrard":
        result["radial"] = _table(directory / "evrard_radial.csv")
    else:
        result["cut"] = _table(path, _indices(n, "x"))
    return result


def reduce(data, run=None):
    """Store line samples, histories and one density plane. Source CSVs are kept."""
    paths = []
    for name, directory, archive in _sources(data, run):
        if (directory / f"{name}.csv").is_file():
            fields = _extract(directory, name)
            temporary = archive.with_suffix(".tmp.npz")
            np.savez_compressed(temporary, **fields)
            temporary.replace(archive)
        paths.append(archive)
    return paths


def _load(directory, name, archive):
    if archive.is_file():
        with np.load(archive, allow_pickle=False) as source:
            fields = dict(source)
    else:
        fields = _extract(directory, name)
    fields["log"] = fields["log"].item()
    fields["meta"] = _metrics(fields["log"])
    return fields


_INK = "#182e48"
_BLUE = "#1660a1"
_ORANGE = "#c44d19"
_GREEN = "#007f70"
_VIOLET = "#865095"
_GRAY = "#64768a"


def _figure(plt, title, subtitle, rows=2, cols=2, height=5.45, top=0.79):
    fig, axes = plt.subplots(rows, cols, squeeze=False, figsize=(7.5, height))
    fig.subplots_adjust(left=.111, right=.978, top=top, bottom=.10,
                        wspace=.36 if cols == 3 else .32, hspace=.55)
    fig.text(.045, .97, title, va="top", fontsize=14, weight="bold", color=_INK)
    fig.text(.045, .97 - .31 / height, subtitle, va="top", fontsize=8.5, color=_GRAY)
    for ax in axes.flat:
        ax.set_axisbelow(True)
        ax.grid(True, color="#e0e7ef", linewidth=.55)
        for side in ("right", "top"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color("#bac7d6")
        ax.tick_params(labelsize=7.2, colors=_INK, length=2.5)
        for axis in (ax.xaxis, ax.yaxis):
            axis.label.set_color(_INK)
            axis.label.set_fontsize(8.4)
            axis.get_offset_text().set_fontsize(7)
        ax.margins(x=.035, y=.09)
    return fig, axes


def _grid(meta):
    return f"{int(meta['width'])}³ cells   ·   order {int(meta['order'])}"


def _time(case):
    return case["history"]["time"][-1]


def _title(ax, text):
    ax.set_title(text, color=_INK, weight="semibold", fontsize=9.2, pad=6)


def _legend(ax, **options):
    ax.legend(fontsize=7.2, frameon=True, facecolor="white", framealpha=.9,
              edgecolor="none", borderpad=.28, handlelength=1.8, **options)


def _pair(ax, x, values, exact, reference="Analytic", measured="AstroTiger"):
    ax.plot(x, exact, color=_ORANGE, lw=1.65, label=reference)
    ax.plot(x, values, color=_BLUE, lw=.9, ls="--", marker="o",
            markevery=max(1, len(x) // 17), ms=2.8, mfc="white", mew=.8,
            label=measured)


def _pair_key(fig, ax, y):
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper right", bbox_to_anchor=(.982, y),
               borderaxespad=0, ncol=2, fontsize=7.7, handlelength=2.3,
               columnspacing=1.4, frameon=False)


def _line(ax, x, y, label, color, **options):
    ax.plot(x, y, color=color, label=label, linewidth=1.45, **options)


def _static(plt, name, case):
    meta, variants = case["meta"], _STATIC[name]
    title, note = {
        "binary_potential": ("G01   Unequal uniform spheres",
                             "Near-axis cuts along each centre line"),
        "maclaurin_spheroid": ("G02   Maclaurin spheroid",
                               "Eccentricity 0.9   ·   cuts nearest the axes"),
        "gravity_prism": ("G03   Uniform rectangular prism",
                          "Cuts parallel to x at y = z = half a cell"),
    }[name]
    fig, axes = _figure(plt, title, f"{_grid(meta)}   ·   {note}", 3, len(variants),
                        height=6.55, top=.81)
    fig.subplots_adjust(hspace=.35, bottom=.085)
    for col, (suffix, label, direction) in enumerate(variants):
        data = case[f"cut{col}"]
        exact = _metrics(case["log"], name + suffix)
        if name == "maclaurin_spheroid":
            error = exact[label.lower() + "_g_relative_l2"]
        else:
            error = exact["g_relative_l2"]
        unit = {"x": (1, 0, 0), "z": (0, 0, 1), "oblique": (1 / 3, 2 / 3, 2 / 3)}[direction]
        position = sum(c * data[d] for c, d in zip(unit, "xyz"))
        accel = sum(c * data["g" + d] for c, d in zip(unit, "xyz"))
        ref = sum(c * data["g" + d + "_exact"] for c, d in zip(unit, "xyz"))
        diff = np.sqrt(sum((data["g" + d] - data["g" + d + "_exact"]) ** 2 for d in "xyz"))
        peak = np.sqrt(sum(data["g" + d + "_exact"] ** 2 for d in "xyz")).max()
        top, middle, bottom = axes[:, col]
        _title(top, label)
        top.text(.5, 1.21, f"Relative L²(g)   {error:.2e}", ha="center",
                 transform=top.transAxes, color=_GRAY, fontsize=7.4)
        _pair(top, position, data["phi"], data["phi_exact"])
        _pair(middle, position, accel, ref)
        bottom.plot(position, 100 * diff / peak, color=_GREEN, lw=1.3)
        if np.all(diff > 0):
            bottom.set_yscale("log")
        for ax in (top, middle):
            ax.tick_params(labelbottom=False)
        bottom.set_xlabel("Position along cut")
    axes[0, 0].set_ylabel("Potential Φ")
    axes[1, 0].set_ylabel(r"Acceleration $g_\parallel$")
    axes[2, 0].set_ylabel(r"$|\Delta \mathbf{g}|$ / peak $|\mathbf{g}|$ (%)")
    _pair_key(fig, axes[0, 0], .975)
    return fig


def _phase_cut(case, slab=False):
    data = case["cut"]
    length = 6 * np.pi if slab else 3.
    phase = (data["x"] + 2 * data["y"] + 2 * data["z"]) / length
    phase %= 1.
    order = np.argsort(phase)
    return phase[order], data[order]


def _jeans(plt, cases):
    fig, axes = _figure(plt, "G04   Jeans waves",
                        "Near-axis samples ordered by wave phase   ·   unit background density",
                        cols=len(cases), height=5.55, top=.765)
    fig.subplots_adjust(hspace=.22)
    for col, (name, case) in enumerate(cases.items()):
        phase, data = _phase_cut(case)
        stable = name == "jeans_stable"
        upper, lower = axes[:, col]
        meta = case["meta"]
        if stable:
            summary = f"Phase error {meta['phase_error']:.3g} rad"
        else:
            summary = f"Growth {meta['growth_rate']:.4f} vs. {meta['growth_exact']:.4f}"
        title = "Stable" if stable else "Unstable"
        _title(upper, f"{title}   ·   {int(meta['width'])}³   ·   t = {_time(case):.5g}")
        upper.text(.5, 1.19, f"{summary}   ·   A/Aref = {meta['amplitude_ratio']:.4f}",
                   ha="center", transform=upper.transAxes, color=_GRAY, fontsize=7.5)
        _pair(upper, phase, 1.e6 * (data["rho"] - 1), 1.e6 * (data["rho_ref"] - 1),
              "Linear solution")
        velocity = (data["vx"] + 2 * data["vy"] + 2 * data["vz"]) / 3
        reference = (data["mx_ref"] + 2 * data["my_ref"] + 2 * data["mz_ref"]) / (3 * data["rho_ref"])
        _pair(lower, phase, 1.e6 * velocity, 1.e6 * reference, "Linear solution")
        upper.tick_params(labelbottom=False)
        for ax in (upper, lower):
            ax.set_xlim(0, 1)
        lower.set_xlabel("Spatial phase (cycles)")
    axes[0, 0].set_ylabel(r"$10^6\,(\rho-1)$")
    axes[1, 0].set_ylabel(r"$10^6\,v_\parallel$")
    _pair_key(fig, axes[0, 0], .975)
    return fig


def _slab(plt, case):
    phase, data = _phase_cut(case, slab=True)
    meta = case["meta"]
    fig, axes = _figure(plt, "G05   Translating gravitating slab",
                        f"{_grid(meta)}   ·   t = {_time(case):.5g}   ·   "
                        f"Mean |Δρ| = {meta['density_l1']:.3g}   ·   "
                        f"Mean |Δv| = {meta['velocity_l1']:.3g}")
    a, b, c, d = axes.flat
    _pair(a, phase, data["rho"], data["rho_ref"])
    # Since the exact velocity is uniform, its kinetic energy is linear in rho.
    pref = (2 / 3) * (data["E_ref"] - .5 * data["rho_ref"])
    _pair(b, phase, data["p"], pref)
    _title(a, "Density")
    _title(b, "Pressure")
    _title(c, "Density error")
    _title(d, "Velocity error")
    c.plot(phase, data["rho"] - data["rho_ref"], color=_GREEN, lw=1.5)
    _line(d, phase, data["vx"] - .8, r"$v_x - 0.8$", _BLUE)
    _line(d, phase, data["vy"] - .6, r"$v_y - 0.6$", _ORANGE, ls="--")
    _line(d, phase, data["vz"], r"$v_z$", _VIOLET, ls=":")
    _legend(d, ncol=3, columnspacing=.8, loc="best")
    for ax in axes.flat:
        ax.set_xlim(0, 1)
        ax.set_xlabel("Spatial phase (cycles)")
    _pair_key(fig, a, .975)
    return fig


def _evrard(plt, case):
    radial, history, meta = case["radial"], case["history"], case["meta"]
    nref = int(meta["reference_cells"])
    subtitle = (f"{_grid(meta)}   ·   t = {_time(case):.5g}   ·   "
                f"Shading spans {nref//2} and {nref} radial cells")
    fig, axes = _figure(plt, "G06   Evrard collapse", subtitle)
    r = radial["r"]
    for ax, name, caption in zip(axes.flat, ("rho", "v_r", "entropy"),
                                 ("Density", "Radial velocity", r"Entropy proxy  $p/\rho^{5/3}$")):
        fine, coarse = radial[name + "_ref"], radial[name + "_coarse"]
        ax.fill_between(r, fine, coarse, color=_ORANGE, alpha=.24, lw=0)
        _pair(ax, r, radial[name], fine, f"1D, {nref} cells", "3D shells")
        if name != "v_r":
            ax.set_yscale("log")
        ax.set_xlabel("Radius")
        _title(ax, caption)
    ax = axes[1, 1]
    _title(ax, "Energy history")
    t = history["time"]
    total = history["thermal"] + history["kinetic"] + history["binding"]
    for key, color in zip(("kinetic", "thermal", "binding"), (_BLUE, _ORANGE, _GREEN)):
        _line(ax, t, history[key], key.title(), color)
    _line(ax, t, total, "Total", _INK, ls="--")
    ax.set_xlabel("Time")
    _legend(ax, loc="best", ncol=2, columnspacing=1.)
    _pair_key(fig, axes[0, 0], .975)
    return fig


def _freefall(time):
    """Invert the pressureless solution t = (theta + sin(2 theta)/2) / sqrt(2)."""
    lo = np.zeros_like(time)
    hi = lo + np.pi / 2
    for _ in range(55):
        mid = .5 * (hi + lo)
        early = (mid + .5 * np.sin(2 * mid)) < np.sqrt(2.) * time
        lo, hi = np.where(early, mid, lo), np.where(early, hi, mid)
    theta = .5 * (hi + lo)
    radius = np.cos(theta) ** 2
    return 3 / (4 * np.pi * radius ** 3), radius, -np.sqrt(2.) * np.tan(theta)


def _cloud(plt, case):
    history, data, meta = case["history"], case["cut"], case["meta"]
    time = history["time"]
    exact, radius, speed = _freefall(time)
    relative = 100 * (history["rho_center"] / exact - 1)
    subtitle = (f"{_grid(meta)}   ·   t = {time[-1]:.5g}   ·   "
                f"Final central error {relative[-1]:+.3g}%   ·   "
                f"Energy repair {meta['energy_repair']:.2%}")
    fig, axes = _figure(plt, "G07   Cold cloud in free fall", subtitle)
    a, b, c, d = axes.flat
    _title(a, "Central density")
    _title(b, "Central density error (%)")
    _title(c, "Final density")
    _title(d, "Final velocity along x")
    _pair(a, time, history["rho_center"], exact, "Pressureless")
    b.plot(time, relative, color=_GREEN, lw=1.5)
    for ax in (a, b):
        ax.set_xlabel("Time")
    x = data["x"]
    # The cut passes through y = z = dx/2. Restrict the analytic prediction
    # to material inside the evolving pressureless surface.
    extent = np.sqrt(max(0., radius[-1] ** 2 - data["y"][0] ** 2 - data["z"][0] ** 2))
    inner = np.array([-extent, extent])
    for ax, field, prediction in ((c, "rho", np.full(2, exact[-1])),
                                  (d, "vx", speed[-1] * inner / radius[-1])):
        ax.plot(inner, prediction, color=_ORANGE, lw=1.65)
        ax.plot(x, data[field], color=_BLUE, lw=.9, ls="--", marker="o",
                markevery=max(1, len(x) // 20), mfc="white", ms=2.8, mew=.8)
        for edge in inner:
            ax.axvline(edge, color=_GRAY, ls=":", lw=.8)
        ax.set_xlabel("x at y = z = half a cell")
    c.set_yscale("log")
    _pair_key(fig, a, .975)
    return fig


def _binary(plt, case):
    h, meta = case["history"], case["meta"]
    time = h["time"]
    mode = "Driven" if np.any(h["dJ_drive"]) else "Unforced control"
    subtitle = (f"{_grid(meta)}   ·   {mode}   ·   {time[-1]:.5g} initial orbits   ·   "
                f"Initial location of L1 at x = {meta['L1']:.4g}")
    fig, axes = _figure(plt, "G08   Synchronized polytropic binary", subtitle,
                        rows=3, height=7.65, top=.87)
    grid = axes[0, 0].get_gridspec()
    grid.set_height_ratios((1.6, 1, 1))
    for ax in axes[0, :]:
        ax.remove()
    fig.subplots_adjust(bottom=.075, hspace=.56)
    plane = fig.add_subplot(grid[0, :])
    image = plane.imshow(np.log10(case["plane"]), origin="lower", cmap="magma",
                         extent=(-1.25, 1.25, -1.25, 1.25), interpolation="nearest")
    plane.set_ylim(-.525, .525)
    plane.axvline(meta["L1"], color="white", lw=.9, ls="--")
    plane.tick_params(labelsize=7.2, length=2.5, colors=_INK)
    plane.set_xlabel("x", fontsize=8.4, color=_INK)
    plane.set_ylabel("y", fontsize=8.4, color=_INK)
    _title(plane, "Final density at z = half a cell   ·   initial L1 plane dashed")
    bar = fig.colorbar(image, ax=plane, pad=.025, fraction=.045, aspect=22)
    bar.set_label(r"$\log_{10}\rho$", fontsize=8.4)
    bar.ax.tick_params(labelsize=7.2)

    a, b, c, d = axes[1:, :].flat
    _title(a, "Change in separation (%)")
    a.plot(time, 100 * (h["separation"] / h["separation"][0] - 1), color=_BLUE, lw=1.5)
    _title(b, "Change in spin (%)")
    for key, label, color in (("spin_a", "Accretor", _BLUE), ("spin_d", "Donor", _ORANGE)):
        _line(b, time, 100 * (h[key] / h[key][0] - 1), label, color)
    _legend(b)
    _title(c, "Mass budget")
    _line(c, time, h["donor_mass"][0] - h["donor_mass"], "Donor loss", _BLUE)
    _line(c, time, h["mass_out"], "Escaped", _ORANGE, ls="--")
    _legend(c)
    _title(d, "Angular momentum (% of initial)")
    scale = 100 / h["J_total"][0]
    _line(d, time, scale * h["J_defect"], "Budget error", _VIOLET)
    _line(d, time, scale * (h["J_orb"] - h["J_orb"][0]), "Orbit change", _GREEN, ls="--")
    if np.any(h["dJ_drive"]):
        _line(d, time, scale * h["dJ_drive"], "Driving", _ORANGE, ls=":")
    _legend(d)
    for ax in (a, b, c, d):
        ax.set_xlabel("Time (initial orbits)")
    return fig


def plot(data, out, run=None):
    """Render existing datasets. A single Jeans run produces a one-column G04."""
    import matplotlib.pyplot as plt

    sources = {name: (directory, archive) for name, directory, archive in _sources(data, run)}
    paths = []
    for number, group in enumerate(_GROUPS, 1):
        cases = {name: _load(sources[name][0], name, sources[name][1])
                 for name in group if name in sources}
        if not cases:
            continue
        name, case = next(iter(cases.items()))
        if name in _STATIC:
            fig = _static(plt, name, case)
        elif number == 4:
            fig = _jeans(plt, cases)
        else:
            fig = (_slab, _evrard, _cloud, _binary)[number - 5](plt, case)
        path = Path(out) / f"G{number:02d}.png"
        try:
            for ax in fig.axes:
                if ax.get_xscale() == "linear" and ax.get_xlabel():
                    ax.locator_params(axis="x", nbins=5)
            fig.savefig(path, dpi=165, bbox_inches="tight")
        finally:
            plt.close(fig)
        paths.append(path)
    return paths
