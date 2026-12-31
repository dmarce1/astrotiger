"""Analytic comparisons for the movie review.

The four-order run stores E alone on k = nz//2. Older profiles are archived
volume-study samples. Never infer a field from a rendered or color-scaled frame.
"""

import sys
import csv
import importlib.util
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from tools import physical_constants as pc


_BEAMS = "https://arxiv.org/pdf/1403.6126#page=10"
_SHADOW = "https://arxiv.org/pdf/1403.6126#page=14"
_SPHERE = "https://arxiv.org/pdf/1701.07027#page=7"
_POINT = "https://arxiv.org/pdf/2205.15783#page=10"
_ORDERS = ("M1", "M2", "M3")


def _chart(title, description, source, xlabel, x, exact, curves,
           reference="Transport", ylabel="Radiation energy density E"):
    x = np.asarray(x, dtype=float)
    if x.ndim != 1 or len(x) < 2 or not np.isfinite(x).all() or not (np.diff(x) > 0).all():
        raise ValueError(f"Invalid comparison coordinates for {title}")
    series = []
    for label, data in [(reference, exact), *curves]:
        values = np.asarray(data, dtype=float)
        if values.shape != x.shape or not np.isfinite(values).all() or (values < 0).any():
            raise ValueError(f"Invalid comparison data for {title} ({label})")
        series.append({"label": label, "y": values.tolist()})
    return dict(title=title, description=description, source=source, xlabel=xlabel,
                ylabel=ylabel, x=x.tolist(), series=series)


def _cuts(work, case, width, height, final_step, end, cut):
    """Read only final planes certified by the movie driver.

    A floating-point remainder can add a final step. Require the recorded
    time, dimensions and budget-completion marker before admitting a curve.
    """
    folder = work / case
    curves = []
    for order in range(1, 5):
        stem = f"{case}_m{order}"
        if not (folder / (stem + ".done")).is_file():
            continue
        for step in (final_step + 1, final_step):
            path = folder / f"{stem}.{step}.xy.bin"
            if not path.is_file():
                continue
            if path.stat().st_size != 8 + 4 * width * height:
                raise ValueError(f"Incorrect radiation frame size in {path}")
            with path.open("rb") as stream:
                time, = np.fromfile(stream, "<f8", count=1)
                plane = np.fromfile(stream, "<f4").reshape(height, width)
            if not np.isclose(time, end, rtol=0, atol=1.e-12):
                continue
            curves.append((f"M{order}", cut(plane).copy()))
            break
    return curves


def _current(work, ref):
    panels = {}
    curves = _cuts(work, "crossing_beams_3d", 64, 256, 1440, 6., lambda a: a[32])
    if curves:
        x = (np.arange(64) + .5) / 64
        yz = np.full_like(x, 32.5 / 64)
        exact = ref._crossing(x, yz, yz, 1 / 64, 6., False)[0]
        panels["crossing_beams_3d_m1_m4"] = _chart(
            "After the first crossing",
            "At t = 6 the cut passes through y = z = 0.5078125. The ray calculation "
            "averages both square beams over each cell. The gap between the peaks "
            "should be dark. M2 through M4 can carry both directions and may overlap.",
            _BEAMS, "Transverse position x", x, exact, curves, "Ray average")

    curves = _cuts(work, "double_shadow_3d", 60, 36, 270, 1.2, lambda a: a[:, -1])
    if curves:
        y = (np.arange(36) + .5) / 60 - .3
        x, z = np.full_like(y, .5 - .5 / 60), np.full_like(y, .5 / 60)
        angle = np.deg2rad(14)
        rule = np.polynomial.legendre.leggauss(128)
        exact = sum(ref._transmission(x, y, z, np.cos(angle), sign * np.sin(angle), 1.2, rule)
                    for sign in (-1, 1))
        text = ("At t = 1.2 this cut follows the last column of cells at x ≈ 0.492, z ≈ 0.0083. "
                "Each ray loses light along its own path through the cloud. The reference "
                "sums their transmitted energies at cell centers. The models give cell averages.")
        for suffix, count in (("_m1_m4", 4), ("", 3)):
            selected = [(label, ycut) for label, ycut in curves if int(label[1:]) <= count]
            if selected:
                note = "" if suffix else " The numerical curves come from later runs on the same 60 × 36 × 36 grid."
                panels["double_shadow_3d" + suffix] = _chart(
                    "Two shadows at the far wall", text + note, _SHADOW, "Transverse position y",
                    y, exact, selected, "Ray attenuation")

    curves = _cuts(work, "emitting_sphere_3d", 48, 48, 225, 5., lambda a: a[24, 24:])
    if curves:
        x = (np.arange(24) + .5) * 4 / 48
        radius = np.sqrt(x*x + 2 * (2 / 48)**2)
        pending = "" if len(curves) == 4 else " Only completed runs are shown."
        panels["emitting_sphere_3d_m1_m4"] = _chart(
            "Light beyond the emitting surface",
            "At t = 5 the transport solution has reached steady state everywhere in the box. "
            "The cut follows +x at y = z = 1/24. The reference samples a unit sphere with opacity 8 "
            "at cell centers. The models average over cells and approximate the surface on a grid."
            + pending, _SPHERE, "Radius in sphere radii", radius, ref._sphere(radius, 8.)[0],
            curves, "Steady transport")
    return panels


def _archived(benchmark, ref):
    panels = {}
    figures = benchmark / "volume_figures"
    p2 = figures / "p2"
    with (figures / "noh_wall.csv").open(newline="") as stream:
        study = [r for r in csv.DictReader(stream) if r["problem"] == "noh_wall_3d"
                 and float(r["t"]) == .6]
    panels["noh_wall_3d"] = _chart(
        "How much heat builds up at the wall?",
        "The dashed steps in the film include the inlet pressure of 10⁻⁶. At t = 0.6 "
        "the shock is at x ≈ 0.20000075. Behind it the gas is at rest with density ≈ 4 "
        "and pressure ≈ 1.3333. Numerical wall heating raises the specific internal "
        "energy in the first cell. This separate resolution study uses 16³, 32³ "
        "and 64³ grids. The movie uses 48³.",
        _WALL, "Cells per side", [float(r["nx"]) for r in study],
        [float(r["e_post"]) for r in study], [("Wall cell", [float(r["e_wall"]) for r in study])],
        "Jump conditions", "Specific internal energy")
    with (figures / "refinement.csv").open(newline="", encoding="utf-8") as stream:
        rows = [r for r in csv.DictReader(stream) if r["problem"] == "crossing_beams"
                and float(r["time"]) == 6 and int(r["width"]) <= 32]
    widths = [int(r["width"]) for r in rows]
    if not widths or widths[-1] != 32:
        raise ValueError("Missing original beam grid in the refinement study")
    panels["crossing_beams_3d"] = _chart(
        "How much light enters the dark gap?",
        "The final point is the movie’s 32-cell width. At t = 6 the ray solution gives "
        "zero light in the box where x runs from 0.4 to 0.6 and y and z run from 0.45 to 0.55. "
        "The archived study weights each cell by its overlap with this box.",
        _BEAMS, "Cells across x", widths, np.zeros(len(widths)),
        [(k, [r["dark_E_" + k] for r in rows]) for k in _ORDERS], "Rays", "Mean energy density E")

    x = (np.arange(64) + .5) / 64
    # Same continuum triangles as volume_dg_plots.beam_profiles, sampled
    # at x cell centers. The archived cuts average y and z over [0.45,0.55].
    exact = sum(np.maximum(0., 1 - np.abs(x - center) / .1) for center in (.25, .75))
    curves = []
    for method, filename, movie in (
            ("FV", "fv_beam_profiles.csv", "crossing_beams_fine_3d"),
            ("P2", "beam_profiles.csv", "crossing_beams_p2")):
        table = np.genfromtxt(p2 / filename, names=True, delimiter=",")
        data = table[table["width"] == 64]
        if len(data) != len(x) or not np.allclose(data["x"], x, rtol=0, atol=1.e-13):
            raise ValueError(f"Inconsistent beam profile in {filename}")
        curves.extend((f"{method} {k}", data[k]) for k in _ORDERS)
        panels[movie] = _chart(
            "The gap between the outgoing beams",
            "These archived profiles average over 0.45 to 0.55 in both y and z at t = 6. "
            "The exact ray profile has two triangular peaks. They are sampled here at the "
            "x cell centers. The movie itself shows one z slice.",
            _BEAMS, "Transverse position x", x, exact, curves, "Rays")

    table = np.genfromtxt(p2 / "sphere_profiles.csv", names=True, delimiter=",")
    table = table[table["width"] == 24]
    x = (np.arange(12) + .5) * 4 / 24
    radius = np.sqrt(x*x + 2 * (2 / 24)**2)
    if len(table) != len(x) or not all(np.allclose(table[k], expected, rtol=0, atol=1.e-13)
                                      for k, expected in (("x", x), ("y", 2/24), ("z", 2/24),
                                                          ("r", radius))):
        raise ValueError("Inconsistent emitting sphere archive coordinates")
    exact = ref._sphere(radius, 8.)[0]
    if not np.allclose(table["transport"], exact, rtol=1.e-11, atol=1.e-13):
        raise ValueError("Unexpected steady sphere reference")
    curves = []
    for method, key, movie in (("FV", "FV", "emitting_sphere_3d"),
                               ("P2", "DG", "emitting_sphere_p2")):
        curves.extend((f"{method} {k}", table[f"{key}_{k}"]) for k in _ORDERS)
        panels[movie] = _chart(
            "Across the surface of the sphere",
            "The archived cut at t = 5 runs along +x at y = z = 1/12. The steady transport "
            "solution uses opacity 8 inside a sphere of radius 1. The reference samples cell "
            "centers. The simulations give cell averages on a 24³ grid.",
            _SPHERE, "Radius in sphere radii", radius, exact, curves, "Steady transport")
    return panels


def comparisons(work: Path, benchmark: Path) -> dict:
    """Return native JSON values, with the reference first in each plot."""
    source = benchmark / "volume_radiation_reference.py"
    spec = importlib.util.spec_from_file_location("volume_radiation_reference", source)
    ref = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ref)
    panels = _archived(benchmark, ref)
    panels.update(_current(work, ref))
    panels.update(_noh(work))
    premieres = work.parent / "premieres"
    panels["dusty_shell_3d_m1"] = _dust(premieres)
    panels["double_mach"] = _mach(premieres)
    if (premieres/"fold.bin").is_file():
        panels["dark_matter_wave"] = _fold(premieres)
    for movie, n in (("point_source_3d", 24), ("point_source_3d_m1_m4", 48)):
        panels[movie] = dict(
            title="How much light travels without scattering?",
            description="For an ideal point flash at t = 1, about 36.8% of the energy lies "
            "on the expanding front at radius 1. Scattered light fills the interior. "
            f"The {n}³ run starts the flash in eight cells. Comparing enclosed energy "
            "requires the full volume, while the movie records a single slice.",
            source=_POINT)
    return panels


_NOH = "https://www.sciencedirect.com/science/article/pii/002199918790074X"
_WALL = "https://deepblue.lib.umich.edu/bitstream/2027.42/93987/1/zaidedan_1.pdf#page=37"
_DUST = "https://arxiv.org/pdf/1306.0010#page=25"
_MACH = "https://arxiv.org/pdf/1210.3544#page=15"


def _cold_cells(n, dim, time):
    """Apply the solver's four-point Gauss rule in each coordinate.

    The row starts at the corner or at the positive side of the cube center.
    See cornerNoh and average in literature_hydro.hpp and sphericalNoh and
    volumeAverage in volume_hydro.hpp.
    """
    cells = np.arange(n if dim == 2 else n//2)
    radius = np.sqrt((cells + .5)**2 + .25*(dim - 1)) / n
    nodes, weights = np.polynomial.legendre.leggauss(4)
    nodes = (1 + nodes) / 2
    weights = weights / 2
    density = np.zeros_like(radius)
    for index in np.ndindex((4,)*dim):
        r = np.sqrt((cells + nodes[index[0]])**2 + sum(nodes[i]**2 for i in index[1:])) / n
        mean_weight = np.prod([weights[i] for i in index])
        density += mean_weight * np.where(r < time/3, 4**dim, (1 + time/r)**(dim-1))
    return radius, density


def _noh(work):
    spherical = ("In the cold limit the shock expands at one third of the inflow speed. "
                 "At t = 0.6 its radius is 0.2 and the stopped gas has 64 times its initial "
                 "density. The simulation starts with a small pressure of 10⁻⁶.")
    corner = ("The cold solution puts the quarter-circle at radius 0.8 at t = 2.4. "
              "Gas behind it reaches 16 times its initial density. The run starts at "
              "pressure 10⁻⁶.")
    panels = {
        "noh_3d": dict(title="Where should the shock be?", description=spherical, source=_NOH),
    }
    for name, movie, n, dim, end, text, cut in (
            ("noh_3d", "noh_3d_64", 64, 3, .6, spherical,
             "The cut follows +x at y = z = 0.5078125."),
            ("noh_corner", "noh_corner", 144, 2, 2.4, corner,
             "The cut follows the first row of cells along the bottom wall.")):
        title = "Density across the outward shock"
        panels[movie] = dict(title=title, description=text, source=_NOH)
        folder = work / name if (work / name / (name + ".done")).is_file() else work / "planes"
        path = max(folder.glob(name + ".*.xy.bin"), default=None,
                   key=lambda p: int(p.name.split(".")[1]))
        if path is None:
            continue
        if path.stat().st_size != 8 + 4*n*n:
            raise ValueError(f"Unexpected Noh frame size in {path}")
        offset = n//2 if dim == 3 else 0
        with path.open("rb") as stream:
            t, = np.fromfile(stream, "<f8", count=1)
            if not np.isclose(t, end, rtol=0, atol=1.e-12):
                continue
            stream.seek(8 + 4*(offset*n + offset))
            values = np.fromfile(stream, "<f4", count=n-offset)
        radius, cold = _cold_cells(n, dim, t)
        panels[movie] = _chart(
            title, f"{text} {cut} The reference averages the cold solution over cells "
            "by quadrature, which approximates the jump in cells crossed by the shock.",
            _NOH, "Distance from " + ("center" if dim == 3 else "corner"), radius,
            cold, [("Simulation", values)], "Cold limit", "Gas density")
    return panels


def shell_radius(time):
    """Ideal thin-shell R/R₀ for scalar or array time in units R₀/(2 km/s).

    Integrate thin_speed_at_r in src/literature_radiation.cpp from rest at R₀.
    With u = sqrt(R/R₀ - 1), the integral is u sqrt(1+u²) + asinh(u).
    Use the physical light speed in the force law. The reduced light speed
    applies only to the numerical evolution.
    """
    t = np.asarray(time, dtype=float)
    if not np.isfinite(t).all() or (t < 0).any():
        raise ValueError("Expected a finite nonnegative shell time")
    # CGS values from src/constants.cpp and src/literature_initial.hpp.
    r0 = 5 * pc.PARSEC
    scale = 2.e42 * 20 / (4*np.pi * r0 * pc.SPEED_OF_LIGHT)
    target = np.sqrt(2*scale) * t / 2.e5
    # Both initial estimates bound the root from above. The derivative
    # stays above or equal to two, including at the initial frame.
    u = np.minimum(target/2, np.sqrt(target))
    for _ in range(6):
        s = np.hypot(1., u)
        u = u - (u*s + np.arcsinh(u) - target) / (2*s)
    radius = 1 + u*u
    return float(radius) if t.ndim == 0 else radius


def _dust(folder):
    title = "How fast does the shell expand?"
    text = ("This approximation treats the gas as a thin shell starting at rest at R₀ = 5 parsecs. Light pushes it outward "
            "with a force that falls as the inverse square of distance. The simulation tracks "
            "the mass-weighted radius of gas above the density floor across the cube. "
            "It includes shell thickness, gas pressure and changes in the radiation field.")
    paths = sorted(folder.glob("dusty_shell_3d_m1.*.bin"), key=lambda p: int(p.name.split(".")[1]))
    times, radii = [], []
    for path in paths:
        if path.stat().st_size != 24 + 2*64*64*4:
            raise ValueError(f"Unexpected shell frame size in {path}")
        t, r, error = np.fromfile(path, "<f8", count=3)
        if not (np.isfinite([t, r, error]).all() and r > 0 and 0 <= error < 1.e-8):
            raise ValueError(f"Invalid shell header in {path}")
        times.append(t)
        radii.append(r)
    if len(times) < 3 or times[0] != 0 or abs(times[-1] - .125) > 1.e-10:
        return dict(title=title, description=text, source=_DUST)
    return _chart(title, text, _DUST, "Time in sound crossings of R₀", times,
                  shell_radius(times), [("M1 simulation", radii)], "Thin shell", "Mean radius / R₀")


def _fold(folder):
    """Nearest material-layer spacing while the ordering is still single valued."""
    from fold import _series

    width, n, rows, first = _series(folder)
    # At fixed a=1 and 4 pi G rho_mean = 1, the zero-mean displacement
    # from a uniform sheet obeys u''=u. Each layer starts at rest. Take
    # the difference at q=±1/(2n), rather than a derivative at q=0.
    amplitude = .05*np.sinc(1./n)
    crossing = np.arccosh(1./amplitude)
    times = rows["time"]
    stop = min(first, np.searchsorted(times, crossing))
    gaps = n*rows["gap"][:stop]
    if not np.isclose(gaps[0], 1.-amplitude, rtol=0, atol=1.e-11):
        raise ValueError("Unexpected initial spacing in fold.bin")
    return _chart(
        "When do the first layers cross?",
        f"The cold sheets start at rest. Before crossing, each displacement grows as cosh(t). "
        f"The closest pair among {n} layers should meet at t ≈ {crossing:.4f}. The {width}³ gravity "
        f"mesh resolves the first reversal between t = {times[first-1]:.2f} and {times[first]:.2f}. "
        "The plot stops at the last shared sample before either crossing. A value of one "
        "means one unperturbed layer spacing.",
        "https://arxiv.org/pdf/0812.4249#page=10", "Time", times[:stop],
        1.-amplitude*np.cosh(times[:stop]), [("Particles", gaps)], "Cold sheets", "Minimum spacing × N")


def _mach(folder):
    title = "How sharp is the incoming shock?"
    text = ("The undisturbed front follows x = 1/6 + (y + 20t)/√3. This predicts the "
            "incoming shock high above the wall. The reflected shocks and jet require "
            "the full numerical solution.")
    # Integrate the prescribed planar jump exactly over a single coarse row,
    # as in cutFraction and machState in include/literature_hydro.hpp.
    n, j, first, stop = 120, 108, 342, 378
    columns = np.arange(first, stop)
    slope = 1/np.sqrt(3.)
    front = 1/6 + ((j+1)/n + 20*.2)*slope
    cut = front*n - columns
    u = np.maximum(0., np.minimum(cut, 1 + slope - cut))
    area = np.where(u < slope, .5*u*u/slope, u - .5*slope)
    fraction = np.where(cut <= .5*(1 + slope), area, 1 - area)
    density = 1.4 + (8 - 1.4)*fraction
    curves = []
    for factor in (1, 2):
        width = factor*n
        path = folder / f"mach{width}.bin"
        if not path.is_file():
            return dict(title=title, description=text, source=_MACH)
        # wavefronts.cpp saves 145 records, three doubles then x-fastest density.
        size = 24 + 4*(4*width)*width
        if path.stat().st_size != 145*size:
            raise ValueError(f"Unexpected Mach movie size in {path}")
        with path.open("rb") as stream:
            stream.seek(144*size)
            t, dm, de = np.fromfile(stream, "<f8", count=3)
            if not (abs(t-.2) < 1.e-12 and abs(dm) < 1.e-8 and abs(de) < 1.e-7):
                raise ValueError(f"Invalid final Mach frame in {path}")
            rows = []
            for row in range(j*factor, (j+1)*factor):
                stream.seek(144*size + 24 + 4*(4*width*row + first*factor))
                rows.append(np.fromfile(stream, "<f4", count=(stop-first)*factor))
        means = np.asarray(rows).reshape(factor, stop-first, factor).mean(axis=(0, 2), dtype=float)
        curves.append((f"{4*width} × {width}", means))
    return _chart(
        title, text + " At t = 0.2 the strip spans y = 0.900 to 0.9083. Each point "
        "averages the same area in all three curves, covering four fine cells per coarse cell.",
        _MACH, "Horizontal position x", (columns+.5)/n, density, curves, "Incident shock", "Gas density")
