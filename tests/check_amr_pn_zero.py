"""Check stationary slab FV owners with analytic cell averages and an independent heat solve."""

import argparse
import csv
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile

from check_amr_gaussian_fv import MEAN, average, check, telegraph


CASES = ("gaussian_pulse_p0", "gaussian_pulse_m0", "radiation_p0", "radiation_m0")
END = .023
RATIO = 2.


def coupled_cell(x, h, finest_dx):
    # Integrate the initial cosine using its antiderivative. Use the local
    # budget to eliminate gas energy and bisect in radiation energy.
    wave = math.sin(math.tau * (x + h / 2)) - math.sin(math.tau * (x - h / 2))
    e = 1.e-4 * (1 + .25 * wave / (math.tau * h))
    budget = .01 + RATIO * e
    t, steps = 0., 0
    while t < END:
        dt = min(END - t, .6 * finest_dx * RATIO)
        k = 10 * dt / RATIO
        lo, hi = 0., budget / RATIO
        for _ in range(64):
            mid = (lo + hi) / 2
            blackbody = 1.e-4 * ((budget - RATIO * mid) / .01)**4
            if mid - e > k * (blackbody - mid):
                hi = mid
            else:
                lo = mid
        e = (lo + hi) / 2
        t += dt
        steps += 1
    return e, budget - RATIO * e, steps


def inspect(path, coupled, report, work, width, ratio):
    with path.open() as stream:
        rows = sorted(({k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)),
                      key=lambda row: row["x"])
    check(len(rows) == int(work["cells"]) and {r["level"] for r in rows} == {0, 1},
          "Expected mixed leaves")
    finest_dx = 1 / (width * ratio)
    edge = 0.
    worst = 0.
    for r in rows:
        x, h, e = r["x"], r["dx"], r["E"]
        check(h == 1 / (width * ratio**r["level"]) and abs(x - h / 2 - edge) < 1.e-14, "Gap or overlap")
        edge = x + h / 2
        check(math.isfinite(e) and e > 0 and r["F"] == 0 and r["Pxx"] == e / 3, "Wrong isotropic moments")
        if coupled:
            ref, gas, steps = coupled_cell(x, h, finest_dx)
            check(r["gas_momentum"] == 0 and abs(r["gas_energy"] - gas) < 2.e-15, "Gas exchange")
            check(int(report["steps"]) == steps and steps > 1, "Exchange schedule")
        else:
            ref = average(x, h)
            a, b = telegraph(x, h, END / RATIO)
            check(abs(a - r["E_telegraph"]) < 2.e-14 and abs(b - r["F_telegraph"]) < 2.e-14,
                  "Incorrect reduced-time comparison")
        worst = max(worst, abs(e - ref))
    check(abs(edge - 1) < 1.e-14, "Incomplete unit slab")
    check(worst < (2.e-16 if coupled else 2.e-14), f"Maximum energy error {worst}")
    if coupled:
        gas = [r["gas_energy"] for r in rows]
        check(min(gas) < .01 - 1.e-7 and max(gas) > .01 + 1.e-7, "Heat exchange inactive")
        check(float(report["momentum"]) == 0 and float(report["radiation.clightRsla"]) == RATIO,
              "Coupled diagnostics")
        total = math.fsum(r["dx"] * (r["gas_energy"] + RATIO * r["E"]) for r in rows)
    else:
        check(int(report["steps"]) == 1 and float(report["flux"]) == 0, "Stationary clock or flux")
        for field in ("E", "F"):
            norm = math.sqrt(math.fsum(r["dx"] * (r[field] - r[field + "_telegraph"])**2 for r in rows))
            check(math.isclose(float(report["telegraph_l2_" + field]), norm, rel_tol=1.e-10), field)
        total = math.fsum(r["dx"] * r["E"] for r in rows)
    check(abs(total - (.01 + RATIO * 1.e-4 if coupled else MEAN)) < 2.e-14 and
          abs(total - float(report["energy"])) < 2.e-14, "Integrated budget")
    return worst


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--one", default="")
    parser.add_argument("--launcher", required=True, help="two-locality HPX launcher")
    parser.add_argument("--three", help="optional three-locality HPX launcher")
    parser.add_argument("--case", choices=CASES)
    parser.add_argument("--work", type=Path, help="save logs and profiles in a new directory")
    args = parser.parse_args()
    launch = {1: args.one, 2: args.launcher, 3: args.three}
    env = dict(os.environ, APEX_DISABLE="1", OMP_NUM_THREADS="1", OCTOII_CUDA="0")

    def run(root, name, sites, layout, output):
        folder = root / name / layout / (str(sites) if output else "silent")
        folder.mkdir(parents=True)
        coupled = name.startswith("radiation_")
        width, ratio, threshold = ((64, 2, .085 if coupled else .08) if layout == "octree"
                                   else (96, 3, .061))
        cmd = shlex.split(launch[sites]) + [
            str(args.driver.resolve()), "--hpx:threads=1", "--hpx:use-process-mask",
            f"--run.problem={name}", f"--grid.cellsPerAxis={width}", f"--run.finalTime={END}",
            f"--radiation.clightRsla={RATIO}", f"--output.enabled={str(output).lower()}",
            f"--amr.layout={layout}", f"--amr.ratio={ratio}", "--amr.levels=1",
            f"--amr.threshold={threshold}", "--amr.subcycle=false", "--amr.regridInterval=0"]
        if layout == "octree":
            cmd.append("--amr.blockSize=2")
        if sites > 1:
            cmd += [f"--hpx:localities={sites}", "--hpx:ini=hpx.parcel.mpi.enable=1", "--amr.distributed=true"]
        result = subprocess.run(cmd, cwd=folder, env=env, text=True, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, timeout=60)
        (folder / "run.log").write_text(result.stdout)
        check(result.returncode == 0 and "angular_degree=0" in result.stdout, result.stdout)

        def fields(prefix):
            line = next((s for s in result.stdout.splitlines() if s.startswith(prefix)), None)
            check(line, result.stdout)
            return dict(item.split("=", 1) for item in line.split() if "=" in item)

        work, report = fields("amr dimensions=1 "), fields("steps=")
        cells = int(work["cells"])
        check(work["layout"] == layout and work["finest_level"] == "1" and
              work["layout_changes"] == "0" and work["stepping"] == "synchronized", work)
        check(int(work["cell_updates"]) == (cells * int(report["steps"]) if coupled else 0), work)
        path = folder / (name + ".csv")
        check(output == path.exists(), "Wrong output mode")
        error = inspect(path, coupled, report, work, width, ratio) if output else None
        size = 0
        if sites > 1:
            traffic = fields(f"localities={sites} ")
            remote, size = int(traffic["remote_cells"]), int(traffic["transfer_bytes"])
            check(0 < remote < cells and size > 0 and int(traffic["transfer_buffers"]) == 2 * (sites - 1),
                  traffic)
            check(traffic["halo_bytes"] == traffic["halo_buffers"] == "0", "Monopole halo traffic")
            if layout == "octree":
                # Request and reply scalars, owned 16-bit triples, then
                # two or three values per leaf (one or three per silent patch).
                patches = remote // 2
                values = (2 if coupled else 3) * remote if output else (1 if coupled else 3) * patches
                check(size == 26 * (sites - 1) + 6 * patches + 8 * values, traffic)
            print(name, layout, "profile" if output else "silent", traffic, "max_error", error, flush=True)
        return (work, report), path.read_bytes() if output else None, size

    def suite(root):
        previous = {}
        for name in ([args.case] if args.case else CASES):
            for layout in ("octree", "patch"):
                reference, profile, _ = run(root, name, 1, layout, True)
                key = (name.startswith("radiation_"), layout)
                check(previous.setdefault(key, (reference, profile)) == (reference, profile), "P0/M0 differ")
                for sites in (2, 3):
                    if not launch[sites]:
                        continue
                    report, data, size = run(root, name, sites, layout, True)
                    check(report == reference and data == profile, f"{name} owner mismatch")
                    if sites == 2:
                        quiet, _, reduced = run(root, name, sites, layout, False)
                        check(quiet == reference and reduced < size, "Silent results or payload")
            print("PASS", name, "stationary mixed owners", flush=True)

    if args.work:
        args.work.mkdir()
        suite(args.work)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            suite(Path(tmp))


if __name__ == "__main__":
    main()
