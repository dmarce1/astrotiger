"""Verify coupled CLI defaults, config precedence and pre-dispatch rejections."""

import argparse
import configparser
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile


NAME = "radiation_hydro_3d"
BASE = [f"--run.problem={NAME}", "--grid.cellsPerAxis=4", "--run.finalTime=0.001"]
DISTRIBUTED = "--amr.distributed=true"
LOCALITY_ERROR = "Distributed AMR requires a patch problem and at least two HPX localities"


def invoke(driver, args, directory, *, reject=None):
    command = [str(driver), "--hpx:threads=1", "--hpx:use-process-mask", *args]
    proc = subprocess.run(command, cwd=directory, capture_output=True, text=True, timeout=45,
                          env=dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0", OMP_NUM_THREADS="1"))
    log = proc.stdout + proc.stderr
    if reject is not None:
        if (proc.returncode != 1 or reject not in log or
                any(line.startswith(("problem=", "case=", "steps=")) for line in log.splitlines()) or
                any(directory.iterdir())):
            raise RuntimeError(f"expected pre-dispatch rejection {reject!r} for {args}\n{log}")
    elif proc.returncode:
        raise RuntimeError(f"failed {args}\n{log}")
    return proc.stdout


def check_rejections(driver, resident):
    cases = [
        ("--run.mode=newtonian", "Independent AMR requires"),
        ("--run.mode=srhd", "Independent AMR requires"),
        ("--hydro.eos=helmholtz", "Independent AMR requires"),
        ("--hydro.species=1", "hydro.species is unavailable"),
        ("--grid.boxLength=2", "Independent AMR requires"),
        ("--grid.omega.z=1", "Nonzero grid.omega"),
        ("--grid.scale.rate=1", "grid.scale requires"),
        ("--gravity.selfGravity=true", "AMR gravity requires"),
        ("--grid.order=2", "grid.order=3"),
        ("--radiation.clightRsla=0.5", "must be finite and at least 1"),
        ("--radiation.groupEdges=1", "Frequency groups require"),
        ("--amr.radiationLevels=-1", "Invalid radiation AMR"),
        ("--amr.radiationThreshold=0", "Invalid radiation AMR"),
        ("--amr.radiationCellsPerAxis=0", "Invalid radiation AMR"),
        ("--amr.subcycle=true", "requires --amr.levels"),
        ("--output.interval=1", "--output.interval requires"),
        ("--checkpoint.interval=-1", "--checkpoint.interval must be nonnegative"),
    ]
    controls = [(BASE + [flag], msg) for flag, msg in cases]
    controls += [
        (BASE + ["--checkpoint.restart=absent.h5"], "Checkpoint restart is unavailable"),
        (["--run.problem=sod", "--amr.radiationLevels=0"], "Independent radiation AMR requires"),
        (["--run.problem=sod", DISTRIBUTED, "--amr.levels=1"], LOCALITY_ERROR),
        (["--run.problem=noh-wall", DISTRIBUTED, "--amr.levels=1", "--amr.subcycle=false"],
         LOCALITY_ERROR),
        (["--run.problem=noh_corner", "--amr.levels=1"], "noh_corner AMR requires --amr.subcycle=false"),
    ]
    controls.append((BASE + ["--checkpoint.interval=1"], "radiation_hydro_3d does not support --checkpoint.interval"))
    if resident:
        controls += [(BASE + [DISTRIBUTED, flag], msg) for flag, msg in cases]
        for extra, message in [
                (["--amr.radiationCellsPerAxis=12"], "power of the AMR ratio"),
                (["--amr.radiationLevels=14"], "Invalid coupled AMR"),
                (["--amr.levels=14"], "Invalid coupled AMR"),
                (["--amr.layout=octree", "--amr.blockSize=3"], "Invalid coupled AMR"),
                (["--amr.partition=morton"], "amr.partition=level"),
                (["--amr.batchCycles=1"], "amr.batchCycles=0"),
                (["--hydro.gamma=1.4"], "gamma=5/3")]:
            controls.append((BASE + [DISTRIBUTED, *extra], message))
    else:
        controls.append((BASE + [DISTRIBUTED, "--amr.levels=1"], LOCALITY_ERROR))
    for args, reason in controls:
        with tempfile.TemporaryDirectory() as tmp:
            invoke(driver, args, Path(tmp), reject=reason)
    print(f"{len(controls)} pre-dispatch rejections passed", flush=True)


def output(driver, args, resident, ini="", *, write=True):
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        if ini:
            (directory / "case.ini").write_text(ini)
            args = [*args, "--run.configFile=case.ini"]
        flags = ["--output.enabled=true", "--checkpoint.interval=0"] if write else [
            "--output.enabled=false", "--checkpoint.interval=0"]
        text = invoke(driver, [*args, *flags], directory)
        summary = [line for line in text.splitlines() if line.startswith("steps=")]
        counters = [line for line in text.splitlines() if line.startswith(f"case={NAME} ")]
        if (len(summary) != 1 or len(counters) != int(resident) or
                (resident and "localities=1" not in counters[0].split())):
            raise RuntimeError(f"wrong path for {args}\n{text}")
        fields = dict(pair.split("=", 1) for pair in summary[0].split())
        if int(fields["steps"]) < 1 or int(fields["radiation_cycles"]) < 1:
            raise RuntimeError(f"missing evolution diagnostics for {args}\n{text}")
        if not write:
            files = sorted(path.name for path in directory.iterdir())
            if files:
                raise RuntimeError(f"output.enabled=false created {files} for {args}")
            return summary[0], []
        hashes = []
        for suffix, cells in [("gas", "hydro_cells"), ("radiation", "radiation_cells")]:
            file = directory / f"{NAME}_{suffix}.csv"
            with file.open("rb") as stream:
                digest = hashlib.sha256()
                rows = 0
                for line in stream:
                    digest.update(line)
                    rows += 1
            if rows <= 1 or rows != int(fields[cells]) + 1:
                raise RuntimeError(f"wrong {suffix} leaf count for {args}")
            hashes.append(digest.digest())
        if list(directory.glob("*.h5")):
            raise RuntimeError("checkpoint.interval=0 wrote a checkpoint")
        return summary[0], hashes


def compare_settings(driver, resident):
    results = []
    for name, levels, light, method, reconstruction in [
            ("gas finer", 1, 0, "rk", "modal"),
            ("light finer", 0, 1, "ader", "modal"),
            ("both", 1, 1, "rk", "weno")]:
        flags = [DISTRIBUTED] if resident else []
        implicit = [*BASE, *flags, f"--amr.levels={levels}", "--amr.threshold=0.02"]
        if light != levels:
            implicit.append(f"--amr.radiationLevels={light}")
        if method != "rk":
            implicit.append(f"--hydro.integrator={method}")
        if reconstruction != "modal":
            implicit.append(f"--hydro.reconstruction={reconstruction}")
        reference = output(driver, implicit, resident)
        # Deliberately conflict with cellsPerAxis in the INI file.
        ini = f"""[run]
problem=radiation-hydro-3d
finalTime=0.001
[grid]
cellsPerAxis=8
order=3
boxLength=1
[hydro]
integrator={method}
reconstruction={reconstruction}
eos=ideal
[amr]
layout=patch
levels={levels}
ratio=2
threshold=0.02
radiationCellsPerAxis=4
radiationLevels={light}
radiationThreshold=0.02
subcycle=true
[radiation]
clightRsla=1
[output]
interval=0
"""
        configured = output(driver, [*flags, "--grid.cellsPerAxis=4"], resident, ini)
        config = configparser.ConfigParser()
        config.optionxform = str
        config.read_string(ini)
        config["grid"]["cellsPerAxis"] = "4"
        explicit = [f"--{group}.{key}={value}" for group in config.sections()
                    for key, value in config.items(group)]
        if configured != reference or output(driver, [*flags, *explicit], resident) != reference:
            raise RuntimeError(f"{name} settings changed the summary or leaf fields")
        quiet, _ = output(driver, implicit, resident, write=False)
        if quiet != reference[0]:
            raise RuntimeError(f"{name} diagnostics changed with output disabled")
        results.append(reference)
        mode = "resident" if resident else "serial"
        print(f"{mode} {name} settings matched, no files with output disabled", quiet, flush=True)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--resident", action="store_true", help="require verified C1 integration")
    args = parser.parse_args()
    driver = args.driver.resolve()
    with tempfile.TemporaryDirectory() as tmp:
        data = json.loads(invoke(driver, ["--run.catalog"], Path(tmp)))
    row, = [r for r in data["problems"] if r["name"] == NAME]
    layouts = ["patch", "octree"] if args.resident else []
    if (row["distributed_amr_layouts"] != layouts or row["distributed_amr"] is not args.resident
            or row["modes"] or row["default_order"] != 3):
        raise RuntimeError(f"inconsistent catalog entry {row}")
    check_rejections(driver, args.resident)
    serial = compare_settings(driver, False)
    if args.resident and compare_settings(driver, True) != serial:
        raise RuntimeError("resident summaries or leaf fields differ from the serial reference")


if __name__ == "__main__":
    main()
