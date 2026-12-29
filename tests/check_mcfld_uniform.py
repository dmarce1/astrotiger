"""Compare public uniform MCFLD runs with the one-locality CPU reference."""
import argparse
import csv
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
import tempfile


def require(ok, detail):
    if not ok:
        raise AssertionError(detail)


def execute(command, options, directory, failure=None, device="0"):
    directory.mkdir()
    output = directory / "mcfld.csv"
    if failure:
        output.write_bytes(b"previous profile\n")
    proc = subprocess.run([*command, "--hpx:use-process-mask", "--run.problem=mcfld",
                           "--grid.cellsPerAxis=4", "--output.enabled=true", *options],
                          env=dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA=device),
                          cwd=directory, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, errors="replace")
    if failure:
        require(proc.returncode and failure in proc.stdout and
                output.read_bytes() == b"previous profile\n", (options, proc.stdout[-2000:]))
        print("rejected", failure)
        return
    reports = re.findall(r"\bmcfld mode=[^\n]+", proc.stdout)
    require(proc.returncode == 0 and len(reports) == 1, (options, proc.stdout[-2000:]))
    print(reports[0])
    stats = dict(re.findall(r"(\w+)=([^\s]+)", reports[0]))
    require(stats["backend"] == "cpu" and float(stats["linear_residual"]) <= 2.e-11 and
            abs(float(stats["relative_energy_error"])) <= 1.e-8, stats)
    with output.open(newline="") as stream:
        rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)]
    require(len(rows) == int(stats["leaves"]) and (len(rows) == 64 or int(stats["level"]) > 0)
            and all(0 <= row["diffusion_fraction"] <= 1 and
            row["radiation_energy"] >= 0 and row["temperature"] > 0 for row in rows), rows[:1])
    return stats, rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("driver", type=Path)
    parser.add_argument("--launcher", required=True, type=shlex.split)
    args = parser.parse_args()
    driver = str(args.driver.resolve())
    serial = [driver, "--hpx:threads=1"]
    if any(Path(s).name == "hpxrun.py" for s in args.launcher):
        parallel = [*args.launcher, "-l", "2", "-t", "1", "--", driver]
    else:
        parallel = [*args.launcher, driver, "--hpx:localities=2", "--hpx:threads=1",
                    "--hpx:ini=hpx.parcel.mpi.enable=1"]
    parallel.append("--amr.distributed=true")
    cases = [
        ("diffusion", "diffusion", "domain", False, False),
        ("interface", "hybrid", "level", True, True),
        ("sphere", "hybrid", "morton", True, False),
        ("streaming", "imc", "domain", False, False),
    ]
    with tempfile.TemporaryDirectory(prefix="mcfld_uniform_") as path:
        root = Path(path)
        for mode, transport, partition, cuts, hydro in cases:
            options = [f"--run.mode={mode}", f"--mcfld.transport={transport}",
                       f"--mcfld.subcellInterface={str(cuts).lower()}",
                       f"--mcfld.hydro={str(hydro).lower()}", f"--amr.partition={partition}",
                       "--mcfld.packetsPerCell=8", "--mcfld.seed=42",
                       "--run.finalTime=.005" if mode == "sphere" else "--run.finalTime=.04"]
            a, control = execute(serial, options, root / (mode + "_control"))
            b, result = execute(parallel, options, root / mode)
            require(a["sites"] == "1" and b["sites"] == b["active_sites"] == "2", b)
            for key in ("steps", "packets", "diffusion_cells", "radiation_steps"):
                require(a[key] == b[key], (key, a, b))
            for key in ("mc_to_diffusion", "diffusion_to_mc", "injected", "escaped"):
                require(math.isclose(float(a[key]), float(b[key]), rel_tol=3.e-10,
                                     abs_tol=1.e-13), (key, a, b))
            for before, after in zip(control, result):
                for key, value in before.items():
                    require(math.isclose(value, after[key], rel_tol=3.e-10, abs_tol=1.e-13),
                            (mode, key, value, after[key]))
            if mode in ("diffusion", "interface"):
                require(int(b["ghost_values"]) >= int(b["ghost_reads"]) > 0, b)
            if mode in ("interface", "streaming"):
                require(int(b["migrations"]) > 0, b)
        for k, (options, reason) in enumerate([
                (["--mcfld.cuda=true"], "Distributed uniform MCFLD requires CPU"),
                (["--amr.levels=1", "--mcfld.subcellInterface=true", "--mcfld.cuda=true"],
                 "requires CPU transport"),
                (["--amr.subcycle=true"], "amr.subcycle requires"),
                (["--checkpoint.restart=absent"], "Cannot open MCFLD checkpoint"),
                (["--amr.batchCycles=2"], "MCFLD synchronizes")]):
            execute(parallel, options, root / f"invalid{k}", reason)
        execute(parallel, [], root / "forced", "Distributed uniform MCFLD requires CPU", "1")
        execute(parallel, [], root / "invalid_env", "OCTOII_CUDA must be", "invalid")
        execute(serial, ["--amr.distributed=true"], root / "one", "at least two HPX localities")


if __name__ == "__main__":
    main()
