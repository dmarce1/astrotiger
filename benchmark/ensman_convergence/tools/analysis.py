"""Compare cell averages on a common shell partition without smoothing across the surface."""

import sys
import csv
import os
from pathlib import Path
import re
from itertools import combinations
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from tools import physical_constants as pc

ROOT = Path(os.environ.get("STUDY", Path(__file__).resolve().parents[1]))
RUNS = Path(os.environ.get("RESULTS", ROOT / "runs"))
MODELS = [1, 2, 3]
PAIRS = list(combinations(MODELS, 2))
CASES = ["heating", "cooling"]
END = {"heating": 160000, "cooling": 980000}
LEVELS = {
    "standard": [40, 80, 160, 320],
    "fixed": [80, 160, 320, 640, 1280, 2560, 5120, 10240],
    "half": [160],
    "hll": [80, 160, 320, 640, 1280, 2560, 5120, 10240],
}
C = pc.SPEED_OF_LIGHT
WINDOWS = {
    "inside": (0, 30),
    "surface": (30, 34),
    "outside": (34, 40),
    "outer_material": (30, 32),
    "exterior": (32, 40),
    "all": (0, 40),
}
FIELDS = ["Trad", "Tgas", "f", "p", "E", "F", "L"]
UNITS = {
    "Trad": "K",
    "Tgas": "K",
    "f": "1",
    "p": "1",
    "E": "erg/cm^3",
    "F": "erg/cm^2/s",
    "L": "1e38 erg/s",
}


def save(name, rows):
    with (ROOT / name).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def dv(n):
    return np.diff(np.arange(n + 1, dtype=float) ** 3)


def read(case, m, n, mode, directory=RUNS):
    name = f"ensman_{case}_m{m}"
    folder = directory / f"{case}_m{m}_{n}_{mode}"
    log = (folder / "console.log").read_text()
    assert f"problem={name} " in log
    d = dict(re.findall(r"([\w]+)=([^\s]+)", log))
    assert int(d["width"]) == n and int(d["order"]) == 1 and float(d["final_time"]) == END[case]
    assert 0 <= float(d["energy_residual"]) < 1.0e-8
    cfl = 0.125 if mode == "half" else 0.25
    if mode != "standard":
        assert d["mode"] == mode and float(d["cfl"]) == cfl
    assert int(d["steps"]) == int(np.ceil(END[case] * C * n / (2.5e14 * cfl)))
    if mode in ("fixed", "half"):
        faces = (4 * n // 5 - 1) * int(d["steps"]) if 2975 / n > 1 else 0
        assert int(d["thickFaces"]) == faces and 0 <= int(d["fallbacks"]) <= faces
    if "cache_hits" in d:
        hits = int(d["cache_hits"])
        assert hits + int(d["cache_solves"]) == n * int(d["steps"])
        assert int(d["comparisons"]) == hits // 32749 > 0
        assert 0 <= float(d["max_error"]) < 2e-12
    a = np.genfromtxt(folder / (name + ".csv"), names=True, delimiter=",")
    assert len(a) == n and all(np.all(np.isfinite(a[k])) for k in a.dtype.names)
    np.testing.assert_allclose(a["r"], (np.arange(n) + 0.5) * 2.5e14 / n, rtol=2e-15)
    assert np.min(a["Tgas"]) > 0 and np.min(a["E"]) > 0 and np.min(a["Trad"]) > 0
    h = a["F"] / a["E"] / C
    p = a["P"] / a["E"]
    assert np.max(abs(h)) <= 1 + 1.0e-12 and np.all((h * h <= p + 1.0e-12) & (p <= 1 + 1.0e-12))
    if m == 3:
        q = a["Q"] / a["E"]
        for s in [-1, 1]:
            assert min((1 + s * h) * (p + s * q) - (h + s * p) ** 2) > -1.0e-10
    np.testing.assert_allclose(float(d["outer_flux_factor"]), h[-1], rtol=1e-8)
    return a, d


def restrict(a, n):
    # All windows and the density jump lie exactly on faces of this partition.
    k = len(a) // n
    assert n * k == len(a)
    w = dv(len(a)).reshape(n, k)

    def average(field):
        return np.sum(w * a[field].reshape(n, k), axis=1) / w.sum(axis=1)

    E, F, P, G, rho = [average(f) for f in ("E", "F", "P", "gas_energy", "rho")]
    ar = a["E"][0] / a["Trad"][0] ** 4
    cv = a["gas_energy"][0] / a["rho"][0] / a["Tgas"][0]
    radius = (np.arange(n) + 0.5) * 2.5e14 / n
    return dict(
        r=radius / 1e14,
        Trad=(E / ar) ** 0.25,
        Tgas=G / (cv * rho),
        f=F / C / E,
        p=P / E,
        E=E,
        F=F,
        L=4 * np.pi * radius**2 * F / 1.0e38,
    )


def rms(y, window):
    n = len(y)
    lo, hi = WINDOWS[window]
    assert n % 40 == 0
    region = slice(lo * n // 40, hi * n // 40)
    return np.sqrt(np.average(y[region] ** 2, weights=dv(n)[region]))


def dif(a, b, field, w):
    return rms(a[field] - b[field], w)


def dataset():
    raw, diagnostics = {}, []
    for case in CASES:
        for mode, ns in LEVELS.items():
            for n in ns:
                for m in [1] if mode == "hll" else MODELS:
                    a, d = read(case, m, n, mode)
                    raw[case, mode, m, n] = a
                    w = dv(n) * (4 * np.pi / 3) * (2.5e14 / n) ** 3
                    e0 = a["E_initial"]
                    g0 = a["gas_energy"] * a["Tgas_initial"] / a["Tgas"]
                    delta = np.dot(w, (a["E"] - e0) + (a["gas_energy"] - g0))
                    escaped = (1e38 * END[case] if case == "heating" else 0) - delta
                    assert escaped > 0
                    diagnostics.append(
                        dict(
                            case=case,
                            series=mode,
                            model=m,
                            shells=n,
                            steps=d["steps"],
                            seconds=END[case],
                            optical_depth=2975 / n,
                            energy_residual=d["energy_residual"],
                            outer_flux_factor=d["outer_flux_factor"],
                            outer_Trad_K=a["Trad"][-1],
                            escaped_erg=escaped,
                            thick_faces=d.get("thickFaces", "") if mode != "hll" else "",
                            cache_hits=d.get("cache_hits", ""),
                            direct_solves=d.get("cache_solves", ""),
                            sampled_comparisons=d.get("comparisons", ""),
                            worst_normalized_error=d.get("max_error", ""),
                            fallbacks=d.get("fallbacks", "") if mode != "hll" else "",
                        )
                    )
                    if m > 1:
                        r = raw[case, mode, 1, n]
                        for k in ("r", "rho", "E_initial", "F_initial", "Tgas_initial"):
                            np.testing.assert_allclose(a[k], r[k], rtol=1e-13)
    # The two source definitions coincide exactly on the original 80-shell geometry.
    for case in CASES:
        for m in MODELS:
            base = raw[case, "standard", m, 80]
            other = raw[case, "hll" if m == 1 else "fixed", m, 80]
            for name in base.dtype.names:
                delta = np.max(abs(base[name] - other[name]))
                scale = np.max(abs(base[name]))
                assert delta <= 2e-9 * scale, (case, m, name, delta, scale)
    save("runs.csv", diagnostics)
    if any(r["cache_hits"] for r in diagnostics):
        audit = []
        for m in [2, 3]:
            for case, n in [("heating", 1280), ("cooling", 160)]:
                direct = raw[case, "fixed", m, n]
                approx, info = read(case, m, n, "fixed", RUNS.parent / "checks")
                assert "cache_hits" in info
                for key in ("r", "rho", "E_initial", "F_initial", "Tgas_initial"):
                    np.testing.assert_allclose(approx[key], direct[key], rtol=1e-13, atol=0)
                diff = {k: abs(approx[k] - direct[k]) for k in direct.dtype.names}
                assert max(diff["Trad"]) < 1.0e-5 and max(diff["Tgas"]) < 1.0e-5
                assert max(diff["E"] / direct["E"]) < 1.0e-8
                audit.append(
                    dict(
                        case=case,
                        model=m,
                        shells=n,
                        sampled_comparisons=info["comparisons"],
                        worst_normalized_error=info["max_error"],
                        max_Trad_K=max(diff["Trad"]),
                        max_Tgas_K=max(diff["Tgas"]),
                        max_relative_energy=max(diff["E"] / direct["E"]),
                        max_flux_over_cE=max(diff["F"] / C / direct["E"]),
                        max_pressure_over_E=max(diff["P"] / direct["E"]),
                        max_third_over_E=max(diff["Q"] / direct["E"]) if m == 3 else "",
                    )
                )
        save("cache_validation.csv", audit)
    return raw


def metrics(raw):
    rows, checks, samples = [], [], []
    for case in CASES:
        for mode in ["standard", "fixed"]:
            levels = LEVELS[mode]
            data = {
                (m, n): restrict(raw[case, mode, m, n], levels[0]) for n in levels for m in MODELS
            }
            for ix, n in enumerate(levels):
                for m in MODELS:
                    v = data[m, n]
                    i = levels[0] * 4 // 5
                    samples.append(
                        dict(
                            case=case,
                            series=mode,
                            shells=n,
                            model=m,
                            common_shells=levels[0],
                            r_1e14cm=v["r"][i - (2 if mode == "fixed" else 1)],
                            Trad_K=v["Trad"][i - (2 if mode == "fixed" else 1)],
                            exterior_Trad_K=v["Trad"][-1],
                            exterior_f=v["f"][-1],
                        )
                    )
                for field in FIELDS:
                    for region in WINDOWS:

                        def dist(x, y):
                            return dif(x, y, field, region)

                        for i, j in PAIRS:
                            a, b = data[i, n], data[j, n]
                            gap = dist(a, b)
                            s1 = s2 = shift = ""
                            if ix:
                                p = levels[ix - 1]
                                s1 = dist(a, data[i, p])
                                s2 = dist(b, data[j, p])
                                shift = rms(
                                    (a[field] - b[field]) - (data[i, p][field] - data[j, p][field]),
                                    region,
                                )
                            rows.append(
                                dict(
                                    case=case,
                                    series=mode,
                                    shells=n,
                                    common_shells=levels[0],
                                    region=region,
                                    field=field,
                                    units=UNITS[field],
                                    pair=f"M{i}-M{j}",
                                    gap=gap,
                                    first_mesh_change=s1,
                                    second_mesh_change=s2,
                                    change_of_difference=shift,
                                )
                            )
        for mode in ["hll", "half", "standard"]:
            for n in sorted(set(LEVELS[mode]) & set(LEVELS["fixed"])):
                for m in [1] if mode == "hll" else MODELS:
                    other = "hll" if m == 1 and mode == "standard" else "fixed"
                    for field in FIELDS:
                        for region in WINDOWS:
                            val = dif(
                                restrict(raw[case, mode, m, n], 80),
                                restrict(raw[case, other, m, n], 80),
                                field,
                                region,
                            )
                            checks.append(
                                dict(
                                    case=case,
                                    model=m,
                                    shells=n,
                                    change={
                                        "standard": "emitter",
                                        "half": "timestep",
                                        "hll": "flux",
                                    }[mode],
                                    field=field,
                                    region=region,
                                    units=UNITS[field],
                                    rms=val,
                                )
                            )
    # RMS distance between successive solutions and its empirical log-two slope.
    # Report the observed slope even when negative, without extrapolating.
    refinement = []
    for case in CASES:
        for mode in ("standard", "fixed"):
            levels = LEVELS[mode]
            for m in MODELS:
                a = [restrict(raw[case, mode, m, n], levels[0]) for n in levels]
                for field in FIELDS:
                    for region in WINDOWS:
                        prev = None
                        for j, n in enumerate(levels[1:], 1):
                            delta = dif(a[j], a[j - 1], field, region)
                            slope = np.log2(prev / delta) if prev and delta else ""
                            refinement.append(
                                dict(
                                    case=case,
                                    series=mode,
                                    model=m,
                                    field=field,
                                    units=UNITS[field],
                                    region=region,
                                    shells=n,
                                    previous=levels[j - 1],
                                    common_shells=levels[0],
                                    rms_change=delta,
                                    observed_slope=slope,
                                )
                            )
                            prev = delta
    save("refinement.csv", refinement)
    save("comparison.csv", rows)
    save("controls.csv", checks)
    save("shells.csv", samples)
    return rows, checks


def m1_pressure(f):
    return (5 - 2 * np.sqrt(4 - 3 * f * f)) / 3


def m2_third(f, p, points=64):
    """Compute Q/E on supplied lower moments using the gray entropy ansatz."""
    mu, w = np.polynomial.legendre.leggauss(points)
    w *= 0.5
    basis = np.column_stack([np.ones_like(mu), mu, mu**2])
    ans = []
    for h, k in zip(f, p):
        u = np.array([1.0, h, k])
        a = np.array([1.0, 0.0, 0.0])
        for _ in range(65):
            z = basis @ a
            mass = w / z**4
            residual = basis.T @ mass - u
            norm = np.max(abs(residual))
            if norm < 2e-13:
                break
            gram = basis.T @ ((4 * mass / z)[:, None] * basis)
            step = np.linalg.solve(gram, residual)
            for _ in range(40):
                trial = basis @ (a + step)
                if min(trial) > 0 and np.max(abs(basis.T @ (w / trial**4) - u)) < norm:
                    a += step
                    break
                step *= 0.5
            else:
                raise ArithmeticError("M2 line search failed")
        else:
            raise ArithmeticError("M2 residual failed to converge")
        ans.append((mu**3) @ mass)
    return np.array(ans)


def constitutive(raw):
    # Apply each lower closure to the *same native cell* as its higher-order
    # counterpart. Restrict differences only after forming the local closures.
    rows = []
    for case in CASES:
        for n in LEVELS["fixed"]:
            one, two, three = [raw[case, "fixed", m, n] for m in MODELS]

            def f(a):
                return a["F"] / C / a["E"]

            def p(a):
                return a["P"] / a["E"]

            np.testing.assert_allclose(m1_pressure(f(one)), p(one), atol=2e-13, rtol=0)
            q = three["Q"] / three["E"]
            q2 = m2_third(f(three), p(three))
            if n == 80:
                ref = three["E_initial"]
                h = three["F_initial"] / C / ref
                np.testing.assert_allclose(
                    m2_third(h, m1_pressure(h)), three["Q_initial"] / ref, atol=2e-12, rtol=2e-12
                )
            for label, actual, predicted in [
                ("M1 pressure on M2", p(two), m1_pressure(f(two))),
                ("M1 pressure on M3", p(three), m1_pressure(f(three))),
                ("M2 third moment on M3", q, q2),
            ]:
                for window in WINDOWS:
                    gap = rms(actual - predicted, window)
                    rows.append(
                        dict(
                            case=case,
                            shells=n,
                            test=label,
                            region=window,
                            rms_dimensionless=gap,
                            percent_of_rms=100 * gap / rms(actual, window),
                        )
                    )
    save("closure.csv", rows)
    return rows


def surface_metrics(raw):
    """Compare native neighbors and nested, equal-volume radial bins on either side."""
    rows = []
    changes = []
    for case in CASES:
        for m in MODELS:
            for partition in (None, 80, 1280):
                previous = None
                for n in LEVELS["fixed"]:
                    if partition and n < partition:
                        continue
                    a = raw[case, "fixed", m, n]
                    cells = partition or n
                    u = restrict(a, cells)
                    interface = cells * 4 // 5
                    dr = 2.5e14 / cells
                    assert np.isclose(u["r"][interface] * 1e14 - dr / 2, 2e14, rtol=1e-14)
                    assert a["rho"][n * 4 // 5 - 1] > 1.0e9 * a["rho"][n * 4 // 5]
                    for field in ["Trad", "Tgas"]:
                        inside, outside = u[field][interface - 1 : interface + 1]
                        rows.append(
                            dict(
                                case=case,
                                model=m,
                                shells=n,
                                field=field,
                                partition=partition or "native",
                                optical_depth=2975 / n,
                                bin_cm=dr,
                                inner_K=inside,
                                outer_K=outside,
                                jump_K=inside - outside,
                                inner_change_K=inside - previous[field][interface - 1]
                                if previous
                                else "",
                                outer_change_K=outside - previous[field][interface]
                                if previous
                                else "",
                            )
                        )
                    previous = u if partition else None
            # Comparing N and N/2 on the latter's shells retains the entire
            # resolved layer. Both runs are integrated over identical volumes.
            for n in LEVELS["fixed"][1:]:
                n0 = n // 2
                u = restrict(raw[case, "fixed", m, n], n0)
                v = restrict(raw[case, "fixed", m, n0], n0)
                lo, hi = WINDOWS["surface"]
                window = slice(lo * n0 // 40, hi * n0 // 40)
                for field in ["Trad", "Tgas"]:
                    delta = (u[field] - v[field])[window]
                    scale = v[field][window]
                    weights = dv(n0)[window]
                    peak = np.argmax(abs(delta))
                    changes.append(
                        dict(
                            case=case,
                            model=m,
                            field=field,
                            shells=n,
                            previous=n0,
                            optical_depth=2975 / n,
                            rms_K=dif(u, v, field, "surface"),
                            relative_rms_percent=100
                            * dif(u, v, field, "surface")
                            / rms(v[field], "surface"),
                            l1_K=np.average(abs(delta), weights=weights),
                            peak_K=abs(delta[peak]),
                            peak_r_cm=u["r"][window][peak] * 1e14,
                            max_relative_percent=100 * np.max(abs(delta / scale)),
                        )
                    )
    save("surface.csv", rows)
    save("surface_refinement.csv", changes)
    return rows, changes
