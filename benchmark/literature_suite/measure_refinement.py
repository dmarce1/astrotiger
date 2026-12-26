"""Measure same-model refinement and cross-model differences on matched meshes."""
import argparse
import csv
import itertools
import json
from pathlib import Path
import re

import numpy as np

from line_reference import reference
from refine import PROBLEMS
from run import args_for

MODELS = ("M1", "M2", "M3")
CONTROL = "M1_GLF"


def write_table(path, rows):
    fields = dict.fromkeys(k for row in rows for k in row)
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def volumes(n):
    i = np.arange(n, dtype=float)
    return i * (i + 1) + 1 / 3


def restrict(fine):
    """Average a 2N solution onto N. The only 1D fields here are spherical."""
    if fine.ndim == 1:
        v = volumes(len(fine))
        return (v * fine).reshape(-1, 2).sum(1) / v.reshape(-1, 2).sum(1)
    ny, nx = fine.shape
    return fine.reshape(ny // 2, 2, nx // 2, 2).mean(axis=(1, 3))


def norm(a):
    if a.ndim == 1:
        return np.dot(volumes(len(a)), np.abs(a))
    return np.abs(a).sum()


def read_run(root, case, n, model):
    base, _, _, end = PROBLEMS[case]
    problem = base + "_" + model[:2].lower()
    path = root / str(n) / problem
    info = json.loads((path / "result.json").read_text())
    log = (path / "run.log").read_text()
    stats = dict(re.findall(r"(\w+)=([^\s]+)", log))
    if not (info["argv"][1:] == args_for(case, problem, n) and
            info["success"] and info["status"] == 0 and info["case"] == case and
            info["problem"] == stats["problem"] == problem and
            info["width"] == int(stats["width"]) == n and float(stats["final_time"]) == end and
            int(stats["order"]) == 1 and int(stats["steps"]) > 0 and
            0 <= float(stats["energy_residual"]) < 1e-8 and
            abs(float(stats.get("c_over_chat", 1)) - (174.297941 if case == "R09" else 1)) < 1e-6):
        raise ValueError(f"Unexpected run parameters or budget in {path}")
    row = dict(case=case, N=n, model=model, time=end, steps=int(stats["steps"]),
               residual=float(stats["energy_residual"]), revision=info["revision"],
               sha256=info["sha256"], job=info["job"], seconds=round(info["seconds"], 3))
    # Read only energy on the large planes, plus coordinates for a mesh check.
    names = ("r", "E", "F_over_c", "rho", "v", "Trad") if case == "R09" else ("x", "y", "E")
    with (path / (problem + ".csv")).open() as f:
        columns = f.readline().strip().split(",")
        arrays = np.loadtxt(f, delimiter=",", usecols=[columns.index(k) for k in names], unpack=True)
    if not np.isfinite(arrays).all():
        raise ValueError(f"Non-finite field in {path}")
    u = dict(zip(names, arrays))
    if u["E"].min() < 0 or not u["E"].sum() > 0:
        raise ValueError(path)
    if case == "R09":
        r = u["r"]
        if len(r) != n or not np.allclose(r / r[0], 1 + 2 * np.arange(n), rtol=1e-13, atol=0):
            raise ValueError(f"Bad radial grid in {path}")
        u["r"] = 4 * r / (r[0] + r[-1])
    else:
        count = n if case == "R05" else 4 * n
        h, start = (4 / n, -2) if case == "R05" else (1 / n, 0)
        for key in names:
            u[key] = u[key].reshape(count, n)
        x = start + h * (np.arange(n) + .5)
        y = start + h * (np.arange(count) + .5)
        if not (np.allclose(u["x"], x[None, :], rtol=0, atol=1e-14) and
                np.allclose(u["y"], y[:, None], rtol=0, atol=1e-14)):
            raise ValueError(f"Bad plane in {path}")
        u["x"], u["y"] = x, y
        if not np.isclose(u["E"].sum() * h**2, float(stats["energy"]), rtol=1e-9, atol=0):
            raise ValueError(f"Inconsistent energy in {path}")
    return row, u, stats


def overlap(centers, width, left, right):
    return np.maximum(0, np.minimum(centers + width / 2, right) -
                      np.maximum(centers - width / 2, left))


def beam(row, u, stats):
    n = row["N"]
    x, y, e = u["x"], u["y"], u["E"]
    # The entire sampled rectangle lies between both exact beams.
    band = overlap(y, 1 / n, .45, .55)
    cut = (band @ e) / band.sum()
    dark = overlap(x, 1 / n, .4, .6)
    row.update(ray_L1=float(stats["ray_L1"]), exit_flux=float(stats["outgoing_flux"]),
               dark_E=(cut @ dark) / dark.sum(), underflow=float(stats.get("underflow_energy", 0)))
    return dict(x=x, E=cut)


def llf_r2(h):
    # Update the unbounded-grid sums J = integral x.F and M = integral r² E
    # for a four-cell impulse, using the LLF transport and implicit scattering.
    t, j, m = 0., 0., .5 * h**2
    while t < 1:
        dt = min(.425 * h, 1 - t)
        m += 2 * dt * (j + h)
        j = (j + 2 * dt / 3) / (1 + dt)
        t += dt
    return m


def line(row, u, stats, exact):
    n = row["N"]
    h = 4 / n
    x, y, e = u["x"], u["y"], u["E"]
    r2 = x[None, :]**2 + y[:, None]**2
    area = h**2
    edges = np.arange(n + 1) * h
    index = np.sqrt(r2).ravel() / h
    ring = np.floor(index).astype(int)
    energy = np.bincount(ring, e.ravel(), minlength=n) * area
    enclosed = np.cumsum(energy)
    # The initial square spans [-h,h] in each direction. Measure the
    # front using the same centre convention as the solver.
    outside = e[r2 > 1].sum() * area
    if abs(outside - float(stats["outside_front"])) > 1e-7:
        raise ValueError("Front integral disagrees with solver")
    row.update(outside=outside, escaped=1 - energy.sum(), inside_half=e[r2 < .25].sum() * area,
               mean_r2=(r2 * e).sum() * area, llf_r2=llf_r2(h),
               cdf_L1=h * np.abs(enclosed - exact).sum())
    return dict(radius=edges[1:], enclosed=enclosed, dEdr=energy / h)


def shell(row, u, stats):
    n = row["N"]
    dm = volumes(n) * u["rho"]
    if not np.all(dm > 0) or not np.all(u["E"] > 0):
        raise ValueError("Nonpositive gas density or radiation energy")
    dm /= dm.sum()
    r = u["r"]
    radius, speed = np.dot(dm, r), np.dot(dm, u["v"]) / 1e5
    if not (abs(radius - float(stats["r_over_r0"])) < 1e-7 and
            abs(speed - float(stats["mean_speed"]) / 1e5) < 1e-6):
        raise ValueError("Shell mean disagrees with solver")
    row.update(radius=radius, speed=speed, width=np.sqrt(np.dot(dm, (r - radius)**2)),
               thin_speed=float(stats["thin_speed_at_r"]) / 1e5,
               mass_added=float(stats["atmosphere_mass_fraction"]),
               heat_added=float(stats["atmosphere_energy_fraction"]))
    return dict(r=r, mass=dm * n / 4, speed=u["v"] / 1e5,
                E=u["E"], Trad=u["Trad"], reduced=u["F_over_c"] / u["E"])


def differences(case, n, field, native, previous):
    """Measure the gap on this grid and how its signed field changed."""
    scale = {k: norm(v) for k, v in native.items()}
    if previous:
        coarse = {k: restrict(v) for k, v in native.items()}
        for k in native:
            if not np.isclose(norm(coarse[k]) * (8 if case == "R09" else 4),
                              scale[k], rtol=1e-12, atol=0):
                raise ValueError(f"Nonconservative restriction {case}/{n}/{k}")
            yield dict(case=case, N=n, field=field, model=k,
                       self_L1=norm(coarse[k] - previous[k]) / norm(coarse[k]))
    for i, j in itertools.combinations(native, 2):
        row = dict(case=case, N=n, field=field, model=i, other=j,
                   gap=norm(native[i] - native[j]) / scale[i])
        row["gap_over_m1"] = row["gap"] * scale[i] / scale["M1"]
        if previous:
            old, new = previous[i] - previous[j], coarse[i] - coarse[j]
            ref = norm(coarse[i])
            row.update(projected_gap=norm(new) / ref, gap_change=norm(new - old) / ref,
                       sum_change=(norm(previous[i] - coarse[i]) +
                                   norm(previous[j] - coarse[j])) / ref)
        yield row


def measure(data, output, control=None, limit=None):
    output.mkdir(parents=True, exist_ok=True)
    runs, pairs, changes, profiles, maps = [], [], [], {}, {}
    for case in sorted(PROBLEMS):
        base, levels, _, _ = PROBLEMS[case]
        ns = [n for n in levels if limit is None or n <= limit]
        prev, revisions = {}, {}
        modes = MODELS + ((CONTROL,) if case == "R09" and control else ())
        for n in ns:
            fields = {"E": {}}
            if case == "R09":
                fields["rho"] = {}
            if case == "R05":
                profiles[f"R05_{n}_exact"] = reference(np.arange(1, n + 1) * (4 / n))
            print("Measuring", base, n, flush=True)
            for model in modes:
                source = control if model == CONTROL else data
                row, u, log = read_run(source, case, n, model)
                tag = f"{case}_{n}_{model}"
                identity = row["revision"], row["sha256"]
                if revisions.setdefault(model, identity) != identity:
                    raise ValueError(f"Changed solver during refinement for {tag}")
                if case == "R05":
                    cut = line(row, u, log, profiles[f"R05_{n}_exact"])
                else:
                    cut = (beam if case == "R03" else shell)(row, u, log)
                for name, v in cut.items():
                    if not np.isfinite(v).all():
                        raise ValueError(f"Nonfinite {tag} {name}")
                    profiles[tag + "_" + name] = v
                if case != "R09" and n == ns[-1]:
                    # M3 and M2 can coincide exactly on the beam plane.
                    if model != "M3" or not np.array_equal(u["E"], fields["E"]["M2"]):
                        maps[case + "_" + model] = u["E"].astype("f4")
                for field in fields:
                    fields[field][model] = u[field]
                runs.append(row)
            for field, values in fields.items():
                for row in differences(case, n, field, values, prev.get(field)):
                    (pairs if "other" in row else changes).append(row)
            prev = fields
    write_table(output / "runs.csv", runs)
    write_table(output / "self.csv", changes)
    write_table(output / "pairs.csv", pairs)
    np.savez_compressed(output / "profiles.npz", **profiles)
    np.savez_compressed(output / "maps.npz", **maps)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("output", type=Path)
    cmd.add_argument("--control", type=Path, help="M1 shell runs with unit-speed flux")
    cmd.add_argument("--limit", type=int, help="Maximum width, for previewing completed levels")
    args = cmd.parse_args()
    measure(args.data, args.output, args.control, args.limit)
