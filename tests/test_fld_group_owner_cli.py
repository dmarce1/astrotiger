"""Exercise both 1→3→2→1 and 1→2→3→1 adaptive four-band FLD CLI restart chains."""
import argparse
import csv
import hashlib
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
import tempfile

from check_fld_owners import command, profile, require


TARGET = 5.e-10
FORWARD = (1, 3, 2, 1)
REVERSE = (1, 2, 3, 1)
FIELDS = ("radiation", "heat", "g0", "g1", "g2", "g3")
# Every interior cut is an accepted step. Only the last step clips to finalTime.
CORNER = ((3, .1875), (6, .28125), (7, .296875), (9, .3203125))
GAUSSIAN = ((1, .0625), (2, .125), (3, .1875), (4, .19))


def checkpoint(folder, step):
    return folder / f"radiation_fld.{step}.chk.h5"


def digest(path):
    with path.open("rb") as stream:
        h = hashlib.sha256()
        for block in iter(lambda: stream.read(65536), b""):
            h.update(block)
        return h.digest()


def compare(chain, control, name):
    require(chain.keys() == control.keys(), (name, "different leaf geometry"))
    relative = [0.] * len(FIELDS)
    absolute = 0.
    for pos, values in control.items():
        for i, (u, v) in enumerate(zip(chain[pos], values)):
            diff = abs(u - v)
            require(diff <= TARGET * v, (name, pos, FIELDS[i], u, v))
            absolute = max(absolute, diff)
            if v:
                relative[i] = max(relative[i], diff / v)
    print(name, "cells", len(chain), "max_abs", absolute, "max_rel", max(relative), flush=True)
    return [len(chain), absolute, *relative]


def invoke(folder, cmd, sites, **extra):
    env = dict(os.environ, APEX_DISABLE="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               OCTOII_TEST_SITES=str(sites), OCTOII_CUDA="0", CUDA_VISIBLE_DEVICES="", **extra)
    (folder / "command.txt").write_text(shlex.join(map(str, cmd)) + "\n")
    with (folder / "run.log").open("w") as log:
        result = subprocess.run(cmd, cwd=folder, env=env, stdout=log, stderr=subprocess.STDOUT,
                                timeout=75)
    return result.returncode, (folder / "run.log").read_text()


def scenario(args, root, boundary, corner, order, controls, diagnostics, comparisons):
    launch = {1: [], 2: args.launcher, 3: args.three}
    route = "→".join(map(str, order))
    prefix = "reverse_" if order == REVERSE else ""
    case = "corner" if corner else "gaussian"
    cuts = CORNER if corner else GAUSSIAN
    interval = 3 if corner else 2
    seed = root / f"{boundary}.h5" if corner else None
    options = {"run.problem": "radiation_fld", "run.mode": boundary, "grid.cellsPerAxis": 8,
               "amr.distributed": "true", "amr.regridInterval": interval,
               "amr.levels": 2 if corner else 1, "amr.layout": "octree" if corner else "patch",
               "amr.threshold": .4 if corner else .15, "radiation.groupEdges": "1,3,6",
               "radiation.absorption": "10,10,0,3", "radiation.scattering": "0,5,30,12",
               "radiation.clightRsla": 1 if corner else 2, "radiation.fldPointwiseTarget": TARGET,
               "output.enabled": "true"}
    if corner:
        options["amr.blockSize"] = 2

    def run(stage, sites, previous, start, cut, block=False, failure=None):
        stop, end = cut
        name = f"{prefix}{case}_{boundary}_{stage}{stop}_{sites}"
        folder = root / name
        folder.mkdir()
        save = stage != "full"
        flags = {**options, "run.finalTime": end, "checkpoint.interval": int(save)}
        if previous:
            flags["checkpoint.restart"] = previous
        cmd = command(args.driver, sites, launch[sites]) + [f"--{k}={v}" for k, v in flags.items()]
        path = checkpoint(folder, stop)
        output = folder / "radiation_fld.csv"
        if block:
            # Force rename to fail *after* streaming and closing the final file.
            path.mkdir()
            marker = path / "keep"
            marker.write_text("occupied")
        code, log = invoke(folder, cmd, sites)
        require(not list(folder.glob("*.tmp")), (name, "leaked staging file", log))
        if failure:
            require(code > 0 and f"Multigroup FLD checkpoint: {failure}" in log
                    and {p.name for p in folder.iterdir()} == {"command.txt", "run.log"}, (name, code, log))
            return
        if block:
            require(code > 0 and "rename" in log and path.name in log and not output.exists()
                    and marker.read_text() == "occupied", (name, code, log))
            prior = checkpoint(folder, stop - 1)
            require(prior.is_file(), (name, "missing prior checkpoint"))
            return prior
        require(code == 0 and path.is_file() == save, (name, code, log))
        r = dict(re.findall(r"(\w+)=([^\s]+)", log))
        cells = profile(output, 4)
        require(any(heat != .01 for _, heat, *_ in cells.values()), (name, "no material response"))
        regrids = stop // interval - start // interval
        require(r["fld_backend"] == "resident_multigroup" and r["fld_boundary"] == boundary and
                int(r["radiation_groups"]) == 4 and int(r["localities"]) == sites and
                int(r["start_step"]) == start and int(r["steps"]) == stop and
                int(r["regrids"]) == regrids and int(r["cells"]) == len(cells) and
                int(r["layout_changes"]) == (stop // interval if corner else 0), (name, r))
        require(0 <= float(r["residual"]) <= 1.e-11 and 0 <= float(r["energy_error"]) <= 1.e-10
                and float(r["pointwise_target"]) == TARGET and 0 < float(r["pointwise_estimate"]) <= TARGET
                and 0 < float(r["min_solver_tolerance"]) <= 1.e-11 and float(r["peak_contrast"]) > 1
                and 0 < int(r["io_peak_rows"]) <= 256 and 0 < int(r["io_peak_values"]) <= 1280, (name, r))
        for key in ("remote_updates", "remote_solves", "halo_bytes", "transfer_bytes", "io_bytes"):
            require((int(r[key]) > 0) == (sites > 1), (name, key, r))
        if corner and sites > 1 and regrids:
            require(int(r["migration_bytes"]) > 0, (name, r))
        if stage == "chain":
            # The CLI commits a due regrid before writing. Thus all solves
            # in a leg use its incoming mesh, even when the output is finer.
            n = (8 << min(start // interval, 2)) if corner else 16
            contrast = float(r["peak_contrast"])
            budget = min(1.e-11, TARGET / (n * math.sqrt(n)) / contrast)
            require(math.isclose(float(r["min_solver_tolerance"]), budget, rel_tol=1.e-15),
                    (name, "measured contrast budget", budget, r))
            if corner:
                require(contrast > 128., (name, "missing hot corner contrast", r))
            print(name, "changes", r["layout_changes"], "contrast", contrast, "tolerance",
                  r["min_solver_tolerance"], "energy_error", r["energy_error"], flush=True)
        diagnostics.append({"case": case, "boundary": boundary, "stage": stage,
                            "route": route if save else "", **r})
        return (path if save else output), cells

    def check_rejection(sites, source, cut, control, fault, message):
        # Both mutations use normal HDF5 writes. Require the specific
        # history or material rejection, not a generic read error.
        staging = root / f"{prefix}{fault}_{boundary}"
        staging.mkdir()
        damaged = staging / "copy.h5"
        original = digest(source)
        code, log = invoke(staging, command(args.fixture, 1, []), 1,
                           OCTOII_GROUP_CHAIN=fault, OCTOII_GROUP_SOURCE=str(source))
        require(code == 0, (source, log))
        modified = digest(damaged)
        require(modified != original, (source, "checkpoint copy was not changed"))
        run(f"{fault}_invalid", sites, damaged, 6, cut, failure=message)
        require(digest(source) == original and digest(damaged) == modified, "rejection changed input")
        path, recovered = run(f"{fault}_retry", sites, source, 6, cut)
        require(digest(source) == original and recovered == control, (source, "restart retry diverged"))
        print(case, boundary, route, "rejected", fault, "recovered 6 to 7 exactly", flush=True)
        return path

    previous = seed
    start = 0
    for sites, cut in zip(order, cuts):
        path, chain = run("chain", sites, previous, start, cut)
        stop = cut[0]
        if corner and start == 6:
            # Read the preceding leg's checkpoint on the new site count.
            # Resume the final one-site leg from the successful retry.
            check_rejection(sites, previous, cut, chain, "history", "invalid FLD run history")
            path = check_rejection(sites, previous, cut, chain, "damage",
                                   "invalid material energy or pressure")
        if corner and stop in (6, 9):
            prior = run("blocked", sites, previous, start, cut, block=True)
            before = digest(prior)
            _, recovered = run("retry", sites, prior, stop - 1, cut)
            require(before == digest(prior) and recovered == chain, (prior, "retry diverged"))
            print(case, boundary, route, "recovered", stop - 1, "to", stop, "exactly", flush=True)
            del recovered
        previous, start = path, stop
        if cut != cuts[-1]:
            del chain
    for sites in (1, 2, 3):
        if sites in controls:
            control = profile(controls[sites], 4)
        else:
            controls[sites], control = run("full", sites, seed, 0, cuts[-1])
        differences = compare(chain, control, (case, boundary, route, sites))
        comparisons.writerow([case, boundary, route, sites, *differences])
        del control


def verify(args, root):
    # This single-locality fixture writes step zero only. Every time step,
    # including all uninterrupted controls, runs inside the production CLI.
    code, log = invoke(root, command(args.fixture, 1, []), 1, OCTOII_GROUP_CHAIN="cli")
    require(code == 0, log)
    diagnostics = []
    with (root / "comparison.csv").open("w", newline="") as stream:
        comparisons = csv.writer(stream)
        comparisons.writerow(["case", "boundary", "route", "continuous_sites", "leaves", "max_abs",
                              *(f"max_rel_{field}" for field in FIELDS)])
        for boundary in ("periodic", "reflecting"):
            for corner in (True, False):
                # Reuse the same three uninterrupted runs for both orders.
                # Keep only their CSV paths between comparisons.
                controls = {}
                for order in (FORWARD, REVERSE):
                    scenario(args, root, boundary, corner, order, controls, diagnostics, comparisons)
    with (root / "diagnostics.csv").open("w", newline="") as stream:
        keys = list(dict.fromkeys(k for row in diagnostics for k in row))
        table = csv.DictWriter(stream, keys)
        table.writeheader()
        table.writerows(diagnostics)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("fixture", type=Path)
    parser.add_argument("--launcher", type=shlex.split, required=True)
    parser.add_argument("--three", type=shlex.split, required=True)
    parser.add_argument("--work", type=Path)
    arguments = parser.parse_args()
    arguments.driver = arguments.driver.resolve()
    arguments.fixture = arguments.fixture.resolve()
    if arguments.work:
        arguments.work.mkdir()
        verify(arguments, arguments.work.resolve())
    else:
        with tempfile.TemporaryDirectory(dir=Path.cwd()) as tmp:
            verify(arguments, Path(tmp))
