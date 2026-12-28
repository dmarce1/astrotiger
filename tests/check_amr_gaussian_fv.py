"""Check the adaptive M1 pulse against an independent first step and P1 series."""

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
    def primitive(y):
        return math.erf((y - 0.5) / (SIGMA * math.sqrt(2)))
    return 1.e-4 + AREA * (primitive(x + h / 2) - primitive(x - h / 2)) / (2 * h)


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


def inspect(path, t, report, work):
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
        check(math.isfinite(r["E"]) and r["E"] > 0 and abs(r["F"]) <= r["E"], "M1 cone")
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
        check(int(report["steps"]) == 1 and abs(float(report["flux"])) < 2.e-14, "Flux balance")
        first_step(rows, t)
    else:
        check(int(work["fine_steps"]) > int(report["steps"]) > 1, "No subcycling")
        check(int(work["layout_changes"]) > 0, "No regrid")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--one", default="", help="optional one-locality HPX launcher")
    parser.add_argument("--launcher", help="optional two-locality HPX launcher")
    args = parser.parse_args()

    def run(root, name, subcycle, ratio=1, distributed=False):
        folder = root / name
        folder.mkdir()
        t = 0.05 if subcycle else 0.001
        cmd = shlex.split(args.launcher if distributed else args.one) + [
            str(args.driver.resolve()), "--hpx:threads=1", "--hpx:use-process-mask",
            "--run.problem=gaussian_pulse_m1", f"--grid.cellsPerAxis={WIDTH}",
            f"--run.finalTime={t * ratio}", f"--radiation.clightRsla={ratio}",
            "--output.enabled=true", "--amr.layout=octree", "--amr.blockSize=2",
            f"--amr.levels={2 if subcycle else 1}", "--amr.ratio=2", "--amr.threshold=0.08",
            f"--amr.subcycle={str(subcycle).lower()}", f"--amr.regridInterval={int(subcycle)}"]
        if distributed:
            cmd += ["--hpx:localities=2", "--hpx:ini=hpx.parcel.mpi.enable=1", "--amr.distributed=true"]
        env = dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0", OMP_NUM_THREADS="1")
        result = subprocess.run(cmd, cwd=folder, env=env, text=True, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, timeout=60)
        check(result.returncode == 0, result.stdout)

        def fields(prefix):
            line = next((s for s in result.stdout.splitlines() if s.startswith(prefix)), None)
            check(line, result.stdout)
            print(name, line, flush=True)
            return dict(item.split("=", 1) for item in line.split() if "=" in item)

        work, report = fields("amr dimensions=1 "), fields("steps=")
        check(work["stepping"] == ("subcycle" if subcycle else "synchronized"), "Wrong stepping")
        if distributed:
            traffic = fields("localities=2 ")
            for key in ("halo_bytes", "halo_buffers", "transfer_bytes", "transfer_buffers"):
                check(int(traffic[key]) > 0, "No " + key)
        profile = folder / "gaussian_pulse_m1.csv"
        inspect(profile, t, report, work)
        return work, report, profile.read_bytes()

    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        run(root, "first", False)
        reference = run(root, "subcycle", True)
        check(run(root, "rsla", True, 2) == reference, "Reduced-time mismatch")
        if args.launcher:
            check(run(root, "owners", True, 2, True) == reference, "HPX owner mismatch")
        print("Gaussian FV checks passed")


if __name__ == "__main__":
    main()
