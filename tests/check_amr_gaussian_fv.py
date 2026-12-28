"""Check adaptive P1 and M1 pulses against independent FV updates and a P1 series."""

import argparse
import csv
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile


WIDTH = 64
SIGMA = 0.05
AREA = SIGMA * math.sqrt(2 * math.pi)
MEAN = 1.e-4 + AREA


def check(ok, message):
    if not ok:
        raise RuntimeError(message)


def average(x, h):
    # Direct integral, independent of the driver's Fourier initialization.
    # Center before adding the half width. Near x=1/2, rounding the two
    # global endpoints first can lose 3e-14 of a 1/288 cell's width.
    center = x - 0.5
    scale = SIGMA * math.sqrt(2)
    left = math.erf((center - h / 2) / scale)
    right = math.erf((center + h / 2) / scale)
    return 1.e-4 + AREA * (right - left) / (2 * h)


def telegraph(x, h, t):
    # Integrate each P1 mode at the endpoints, without Clenshaw summation.
    e, f = [MEAN], []
    for m in range(1, 41):
        k = 2 * math.pi * m
        w = math.sqrt(k * k / 3 - 2.5**2)
        a = 2 * AREA * math.exp(-0.5 * (k * SIGMA)**2 - 2.5 * t) / (k * h)
        left, right = k * (x - 0.5 - h / 2), k * (x - 0.5 + h / 2)
        s = math.sin(w * t) / w
        e.append(a * (math.cos(w * t) + 2.5 * s) * (math.sin(right) - math.sin(left)))
        f.append(a * k / 3 * s * (math.cos(left) - math.cos(right)))
    return math.fsum(e), math.fsum(f)


def first_step(rows, dt):
    # For initial F=0 the M1 HLL bounds are +/-1/sqrt(3). All faces are thin.
    u = [average(r["x"], r["dx"]) for r in rows]
    for i, row in enumerate(rows):
        a, b, c = u[i - 1], u[i], u[(i + 1) % len(u)]
        scale = dt / row["dx"]
        e = b + scale * (a - 2 * b + c) / (2 * math.sqrt(3))
        f = scale * (a - c) / (6 * (1 + 5 * dt))
        check(abs(row["E"] - e) < 2.e-14 and abs(row["F"] - f) < 2.e-14,
              f"Incorrect HLL update or scattering at {row['x']}")


def p1_steps(rows, t):
    # The first step from zero flux alone cannot distinguish P1 from M1.
    # Upwind E +/- sqrt(3) F separately, then damp F at fixed E.
    speed = 1 / math.sqrt(3)
    u = [(average(r["x"], r["dx"]), 0.) for r in rows]
    dt = 0.4 * min(r["dx"] for r in rows)
    check(dt < t <= 2 * dt, "Expected exactly two synchronized P1 steps")
    for step in (dt, t - dt):
        plus = [e + f / speed for e, f in u]
        minus = [e - f / speed for e, f in u]
        for i, row in enumerate(rows):
            c = speed * step / row["dx"]
            right = (1 - c) * plus[i] + c * plus[i - 1]
            left = (1 - c) * minus[i] + c * minus[(i + 1) % len(rows)]
            u[i] = (right + left) / 2, speed * (right - left) / (2 * (1 + 5 * step))
    for row, (e, f) in zip(rows, u):
        check(abs(row["E"] - e) < 2.e-14 and abs(row["F"] - f) < 2.e-14,
              f"Incorrect P1 transport or scattering at {row['x']}")


def inspect(path, t, report, work, p1):
    with path.open() as stream:
        rows = sorted(({k: float(v) for k, v in r.items()} for r in csv.DictReader(stream)),
                      key=lambda r: r["x"])
    check(len(rows) == int(work["cells"]), "Missing pulse cells")
    levels = {r["level"] for r in rows}
    check(0 in levels and 1 in levels and max(levels) == int(work["finest_level"]),
          f"Expected mixed pulse levels, got {levels}")
    edge = 0.
    for r in rows:
        h, x = r["dx"], r["x"]
        check(h == 1 / (WIDTH * 2**r["level"]) and x == edge + h / 2, "Invalid leaf tiling")
        edge += h
        limit = r["E"] / math.sqrt(3) if p1 else r["E"]
        check(math.isfinite(r["E"]) and r["E"] > 0 and abs(r["F"]) <= limit, "Invalid moments")
        e, f = telegraph(x, h, t)
        check(abs(r["E_telegraph"] - e) < 2.e-14 and abs(r["F_telegraph"] - f) < 2.e-14,
              f"Incorrect telegraph average at {x}")
    check(edge == 1., "Incomplete periodic domain")
    for field, key in (("E", "energy"), ("F", "flux")):
        total = math.fsum(r["dx"] * r[field] for r in rows)
        norm = math.sqrt(math.fsum(r["dx"] * (r[field] - r[field + "_telegraph"])**2
                                   for r in rows))
        check(abs(float(report[key]) - total) < 2.e-14, key)
        check(math.isclose(float(report["telegraph_l2_" + field]), norm, rel_tol=1.e-10,
                           abs_tol=1.e-16), field + " norm")
    check(abs(float(report["energy"]) - MEAN) < 2.e-14, "Energy changed")
    if work["stepping"] == "synchronized":
        check(int(report["steps"]) == (2 if p1 else 1), "Unexpected step count")
        check(abs(float(report["flux"])) < 2.e-14, "Flux balance")
        if p1:
            p1_steps(rows, t)
        else:
            first_step(rows, t)
    else:
        check(int(work["fine_steps"]) > int(report["steps"]) > 1, "No subcycling")
        check(int(work["layout_changes"]) > 0, "No regrid")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--one", default="", help="optional one-locality HPX launcher")
    parser.add_argument("--launcher", help="optional two-locality HPX launcher")
    parser.add_argument("--three", help="optional three-locality HPX launcher")
    cases = ("gaussian_pulse", "gaussian_pulse_m1")
    parser.add_argument("--case", choices=cases, help="default checks both closures")
    args = parser.parse_args()
    launch = {1: args.one, 2: args.launcher, 3: args.three}

    def run(root, case, name, subcycle, ratio=1, sites=1):
        folder = root / case / name
        folder.mkdir(parents=True)
        p1 = case == "gaussian_pulse"
        t = 0.05 if subcycle else (0.005 if p1 else 0.001)
        cmd = shlex.split(launch[sites]) + [
            str(args.driver.resolve()), "--hpx:threads=1", "--hpx:use-process-mask",
            f"--run.problem={case}", f"--grid.cellsPerAxis={WIDTH}",
            f"--run.finalTime={t * ratio}", f"--radiation.clightRsla={ratio}",
            "--output.enabled=true", "--amr.layout=octree", "--amr.blockSize=2",
            f"--amr.levels={2 if subcycle else 1}", "--amr.ratio=2", "--amr.threshold=0.08",
            f"--amr.subcycle={str(subcycle).lower()}", f"--amr.regridInterval={int(subcycle)}"]
        if sites > 1:
            cmd += [f"--hpx:localities={sites}", "--hpx:ini=hpx.parcel.mpi.enable=1", "--amr.distributed=true"]
        env = dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0", OMP_NUM_THREADS="1")
        result = subprocess.run(cmd, cwd=folder, env=env, text=True, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, timeout=60)
        check(result.returncode == 0, result.stdout)

        def fields(prefix):
            line = next((s for s in result.stdout.splitlines() if s.startswith(prefix)), None)
            check(line, result.stdout)
            print(case, name, line, flush=True)
            return dict(item.split("=", 1) for item in line.split() if "=" in item)

        work, report = fields("amr dimensions=1 "), fields("steps=")
        check(work["stepping"] == ("subcycle" if subcycle else "synchronized"), "Wrong stepping")
        if sites > 1:
            traffic = fields(f"localities={sites} ")
            for key in ("halo_bytes", "halo_buffers", "transfer_bytes", "transfer_buffers"):
                check(int(traffic[key]) > 0, "No " + key)
        profile = folder / f"{case}.csv"
        inspect(profile, t, report, work, p1)
        return work, report, profile.read_bytes()

    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        for case in ([args.case] if args.case else cases):
            run(root, case, "sync", False)
            reference = run(root, case, "subcycle", True)
            check(run(root, case, "rsla", True, 2) == reference, "Reduced-time mismatch")
            for sites in (2, 3):
                if launch[sites]:
                    owned = run(root, case, f"owners{sites}", True, 2, sites)
                    check(owned == reference, f"HPX owner mismatch on {sites} localities")
        print("Gaussian FV checks passed")


if __name__ == "__main__":
    main()
