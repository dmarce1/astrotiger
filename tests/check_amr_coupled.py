#!/usr/bin/env python3
"""Check the displaced DG gas and M1 pilot, including changed-owner continuations.

--serial-only checks the original CSV oracle, never distributed support.
The integrated suite requires two and three HPX launchers and all three
test executables. No launch string is evaluated by a shell.
"""

import argparse
import csv
from dataclasses import dataclass
import itertools
import json
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile


PROBLEM = "radiation_hydro_3d"
COLUMNS = {"gas": "rho,mx,my,mz,Eg,tau", "radiation": "Hx,Hy,Hz,Er"}
CLOCKS = ("steps", "radiation_cycles", "hydro_cells", "radiation_cells",
          "hydro_patches", "radiation_patches", "hydro_regrids", "radiation_regrids")


@dataclass(frozen=True)
class Case:
    gas: int
    light: int
    method: str
    subcycle: bool
    threshold: float
    stop: float
    counts: tuple


# Six base cells and two-cell blocks avoid the common z split of the two
# eight-cell meshes. In the third run gas refines before radiation coarsens.
CASES = {
    "gas": Case(1, 0, "rk", False, .1, .2, (4, 8, 552, 216, 69, 27, 0, 0)),
    "light": Case(0, 1, "ader", True, .1, .2, (2, 6, 216, 552, 27, 69, 0, 0)),
    "both": Case(1, 1, "rk", True, .17, .36, (4, 11, 552, 216, 69, 27, 1, 1)),
}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def options(case, resident, restart=None, reject=False):
    result = [
        f"--run.problem={PROBLEM}", "--grid.cellsPerAxis=6", "--grid.order=3",
        "--amr.layout=octree", "--amr.blockSize=2", "--amr.ratio=2",
        f"--amr.levels={case.gas}", f"--amr.radiationLevels={case.light}",
        f"--amr.threshold={case.threshold}", "--amr.radiationThreshold=0.1",
        "--amr.regridInterval=1", f"--amr.subcycle={str(case.subcycle).lower()}",
        f"--hydro.integrator={case.method}", f"--run.finalTime={case.stop}",
        f"--amr.distributed={str(resident).lower()}", "--output.enabled=true",
        "--output.interval=0", "--checkpoint.interval=1"]
    if restart:
        result.append(f"--checkpoint.restart={restart}")
    if reject:
        result.append("--radiation.clightRsla=2")
    return result


def fields(line):
    record = {}
    for item in line.split():
        if "=" in item:
            key, value = item.split("=", 1)
            check(key not in record, f"duplicate field {key}")
            record[key] = value
    return record


def single(log, prefix):
    found = [line for line in log.splitlines() if line.startswith(prefix)]
    check(len(found) == 1, f"expected one {prefix} record")
    return fields(found[0])


def summary(log, case):
    config = single(log, "problem=")
    check(config["problem"] == PROBLEM and config["integrator"] == case.method and
          config["order"] == "3" and config["width"] == "6", "unexpected method or grid")
    row = single(log, "steps=")
    check(tuple(int(row[k]) for k in CLOCKS) == case.counts and
          float(row["time"]) == case.stop, "wrong trajectory or uniform fallback")
    for key, bound in (("mass_error", 2.e-10), ("energy_error", 2.e-12),
                       ("momentum_error", 2.e-12)):
        check(0 <= float(row[key]) <= bound, f"conservation failure {key}")
    return row


def traffic(log, case, sites):
    row = single(log, f"case={PROBLEM} ")
    check(int(row["localities"]) == sites, "wrong locality count")
    for mesh in ("gas", "light"):
        check(int(row[mesh + "_owners"]) == sites, f"dummy {mesh} owner")
        updates = int(row[f"remote_{mesh}_updates"])
        check(updates >= sites - 1 if sites > 1 else updates == 0, f"no {mesh} work or wrong site")
        count = int(row[f"remote_{mesh}_finer"])
        expected = sites > 1 and getattr(case, mesh)
        check(count > 0 if expected else count == 0, f"wrong {mesh} coarse/fine overlap")
    for key in ("exchange_bytes", "exchange_packets"):
        check(int(row[key]) > 0 if sites > 1 else int(row[key]) == 0, f"invalid {key}")
    return row


def csv_path(directory, mesh):
    return directory / f"{PROBLEM}_{mesh}.csv"


def read_layout(path, mesh, cells):
    # Compact coverage mask. Output point order is checked separately by
    # comparison against the full-precision serial CSVs.
    mask = bytearray(12**3)
    with path.open(newline="") as stream:
        rows = csv.reader(stream)
        header = ["x", "y", "z", "dx", "level", "patch", *COLUMNS[mesh].split(",")]
        check(next(rows, []) == header, f"{mesh} columns")
        count = 0
        for row in rows:
            check(len(row) == len(header) and count < cells, f"{mesh} cell count")
            x, y, z, dx, level, patch, *values = map(float, row)
            check(level in (0, 1) and patch == count // 8 and all(map(math.isfinite, values)),
                  f"invalid {mesh} leaf")
            check(values[-1] > 0 and (mesh != "gas" or min(values[0], values[4]) > 0),
                  f"nonpositive {mesh} state")
            h = 2 - int(level)
            check(dx == h / 12, f"{mesh} spacing")
            starts = []
            for pos in (x, y, z):
                start = round(12 * pos - h / 2)
                check(0 <= start <= 12 - h and start % h == 0 and
                      pos == (start // h + .5) * dx, f"off-grid {mesh} cell")
                starts.append(range(start, start + h))
            for i, j, k in itertools.product(*starts):
                index = (i * 12 + j) * 12 + k
                check(not mask[index], f"duplicate {mesh} cell")
                mask[index] = h
            count += 1
    check(count == cells and 0 not in mask, f"missing {mesh} cells")
    return mask


def compare_csv(oracle, directory, mesh):
    a, b = (csv_path(root, mesh) for root in (oracle, directory))
    with a.open("rb") as left, b.open("rb") as right:
        for line, (x, y) in enumerate(itertools.zip_longest(left, right), 1):
            check(x == y, f"{directory.name} {mesh} CSV mismatch at line {line}")


def verify_serial(directory, case):
    gas = read_layout(csv_path(directory, "gas"), "gas", case.counts[2])
    light = read_layout(csv_path(directory, "radiation"), "radiation", case.counts[3])
    for layout, cells in ((gas, case.counts[2]), (light, case.counts[3])):
        check(2 in layout and (1 in layout) == (cells > 216), "uniform fallback")
    check(not list(directory.glob("*.chk.h5")), "serial unexpectedly wrote checkpoints")


def trajectory(case, lines):
    steps, cycles, gas, light, _, _, gas_changes, light_changes = case.counts
    check(len(lines) == steps, "incomplete trajectory")
    last_time, last_cycles = 0., 0
    previous = (0, 0)
    for step, line in enumerate(lines, 1):
        row = fields(line)
        check(int(row["cycle"]) == step and int(row["pending_regrid"]) == (step == steps),
              "wrong cycle or pending regrid")
        now, count = float(row["time"]), int(row["radiation_cycles"])
        check(last_time < now <= case.stop and last_cycles < count <= cycles,
              "non-increasing time or light clock")
        last_time, last_cycles = now, count
        check((int(row["max_level"]), int(row["radiation_max_level"]),
               int(row["ader"]), int(row["subcycle"]), float(row["amr_threshold"]),
               float(row["radiation_threshold"])) ==
              (case.gas, case.light, case.method == "ader", case.subcycle, case.threshold, .1),
              "incorrect persisted configuration")
        changes = int(row["hydro_regrids"]), int(row["radiation_regrids"])
        check(all(0 <= curr - prev <= 1 for curr, prev in zip(changes, previous)),
              "wrong regrid clock")
        previous = changes
        fine_gas = bool(case.gas)
        fine_light = bool(case.light and not changes[1])
        check((int(row["hydro_cells"]), int(row["radiation_cells"])) ==
              (552 if fine_gas else 216, 552 if fine_light else 216),
              "wrong occupied hierarchy")
        # These bounds are in units of one finest-cell volume. When both
        # sides refine, their two refined regions intersect in 64 voxels.
        expected = (320, 320) if fine_gas and fine_light else (384 * fine_gas, 384 * fine_light)
        check((int(row["gas_finer"]), int(row["light_finer"])) == expected,
              "missing or misplaced coarse/fine overlap")
        if gas_changes:
            check(changes[0] == 1 and (step != 1 or changes[1] == 0),
                  "missing independent adaptation")
    check((last_time, last_cycles, *previous) == (case.stop, cycles, gas_changes, light_changes),
          "terminal checkpoint disagrees with summary")


def checkpoints(directory, case, start):
    paths = [directory / f"{PROBLEM}.{step}.chk.h5" for step in range(start, case.counts[0] + 1)]
    check(set(directory.glob("*.chk.h5")) == set(paths) and not list(directory.glob("*.tmp")),
          f"missing, partial or extra checkpoint in {directory}")
    return paths


def reject_restart(directory, code, log):
    check(code != 0 and "Incompatible clight_rsla in " in log and
          not any(s.startswith(("steps=", f"case={PROBLEM} ")) for s in log.splitlines()),
          "bad restart did not fail cleanly")
    check(not any(p.name != "run.log" for p in directory.iterdir()), "partial publication")


def source_result(log):
    # check_amr_coupling exercises an unphysical last cell, verifies every
    # gas mode and moment after the global veto, repairs it and retries.
    reports = [fields(line) for line in log.splitlines() if line.startswith("owner=")]
    for owner in (0, 1):
        matches = [r for r in reports if int(r["owner"]) == owner and r["widths"] == "8/8"
                   and r["levels"] == "1" and r["r"] == "2"]
        check(len(matches) == 1 and int(matches[0]["errors"]) == 0 and
              int(matches[0]["blocks"]) > 0 and float(matches[0]["drift"]) <= 3.e-13,
              "missing or failed source rollback test")


def run(args, root):
    launch = {1: args.one, 2: args.launcher, 3: args.three}
    env = dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0", OMP_NUM_THREADS="1")

    def execute(directory, command, reject=False):
        directory.mkdir()
        with (directory / "run.log").open("w") as log:
            result = subprocess.run(command, cwd=directory, env=env, stdout=log,
                                    stderr=subprocess.STDOUT, timeout=args.timeout)
        log = (directory / "run.log").read_text()
        if reject:
            reject_restart(directory, result.returncode, log)
        elif result.returncode:
            raise RuntimeError(f"{directory} failed\n{log[-2000:]}")
        return log

    def command(sites, program):
        return [*shlex.split(launch[sites]), str(program), "--hpx:threads=1",
                "--hpx:use-process-mask", "--hpx:ini=hpx.parcel.mpi.enable=1",
                f"--hpx:localities={sites}"]

    if not args.serial_only:
        source_result(execute(root / "rollback", command(2, args.source)))
    for name in args.case or CASES:
        case = CASES[name]
        folder = root / name
        folder.mkdir()
        serial = folder / "serial"
        log = execute(serial, command(1, args.driver) + options(case, False))
        reference = summary(log, case)
        check(f"case={PROBLEM} " not in log, "serial oracle routed through resident driver")
        verify_serial(serial, case)
        print(json.dumps({"case": name, "serial": reference}), flush=True)
        if args.serial_only:
            continue

        def resident(label, sites, restart=None):
            destination = folder / label
            log = execute(destination, command(sites, args.driver) + options(case, True, restart))
            row = summary(log, case)
            work = traffic(log, case, sites)
            for mesh in COLUMNS:
                compare_csv(serial, destination, mesh)
            paths = checkpoints(destination, case, 2 if restart else 1)
            print(json.dumps({"case": name, "run": label, "summary": row,
                              "traffic": work}), flush=True)
            return paths

        one = resident("one", 1)
        inspection = subprocess.check_output([args.inspect, *one], env=env, timeout=30, text=True)
        (folder / "trajectory.log").write_text(inspection)
        trajectory(case, inspection.splitlines())

        def compare(paths):
            for expected, actual in zip(one[-len(paths):], paths, strict=True):
                subprocess.run([args.compare, expected, actual], check=True, env=env,
                               stdout=subprocess.DEVNULL, timeout=30)

        two = resident("two", 2)
        compare(two)
        checkpoint = two[0]
        execute(folder / "bad_restart", command(2, args.driver) +
                options(case, True, checkpoint, reject=True), reject=True)
        for sites in (1, 3):
            compare(resident(f"two_to_{sites}", sites, checkpoint))
        if name == "both":
            # Stop at the exact first accepted time. The terminal file still
            # has the old gas layout. Continuation must apply its due regrid
            # once, before advancing, to reproduce the uninterrupted run.
            first = fields(inspection.splitlines()[0])
            early = Case(1, 1, case.method, True, case.threshold, float(first["time"]),
                         (1, int(first["radiation_cycles"]), 496, 552, 62, 69, 0, 0))
            dest = folder / "terminal"
            log = execute(dest, command(2, args.driver) + options(early, True))
            summary(log, early)
            traffic(log, early, 2)
            verify_terminal = checkpoints(dest, early, 1)[0]
            terminal = fields(subprocess.check_output([args.inspect, verify_terminal],
                                                       env=env, timeout=30, text=True))
            check(terminal["pending_regrid"] == "1" and terminal["hydro_cells"] == "496"
                  and terminal["hydro_regrids"] == "0" and terminal["time"] == first["time"],
                  "terminal checkpoint lost the pending regrid")
            compare(resident("terminal_to_3", 3, verify_terminal))
        # The restart input must survive both successful and failed reads.
        subprocess.run([args.compare, one[0], checkpoint], check=True, env=env,
                       stdout=subprocess.DEVNULL, timeout=30)
        print(json.dumps({"case": name, "passed": True, "steps": len(one),
                          "restarts": [1, 3], "rejection": "clight_rsla"}), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--case", action="append", choices=CASES)
    parser.add_argument("--serial-only", action="store_true")
    parser.add_argument("--work", type=Path, help="retain logs and checkpoints in a new directory")
    parser.add_argument("--timeout", type=int, default=180)
    parser.add_argument("--one", default="")
    parser.add_argument("--launcher", help="two-locality HPX launcher")
    parser.add_argument("--three", help="three-locality HPX launcher")
    parser.add_argument("--inspect", type=Path, help="inspect_amr_coupled")
    parser.add_argument("--compare", type=Path, help="compare_patch_fields")
    parser.add_argument("--source", type=Path, help="check_amr_coupling")
    args = parser.parse_args()
    if not args.serial_only and not all((args.launcher, args.three, args.inspect,
                                         args.compare, args.source)):
        parser.error("need --launcher, --three, --inspect, --compare and --source")
    for key in ("driver", "source", "inspect", "compare"):
        path = getattr(args, key)
        if path:
            setattr(args, key, path.resolve(strict=True))
    if args.work:
        args.work.mkdir()
        run(args, args.work.resolve())
    else:
        with tempfile.TemporaryDirectory(prefix="amr_coupled_") as tmp:
            run(args, Path(tmp))


if __name__ == "__main__":
    main()
