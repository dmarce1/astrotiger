#!/usr/bin/env python3
"""Check the linked two-locality gravity driver and checkpoint solver identity."""

import argparse
import math
from pathlib import Path
import re
import shlex
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--launcher", default="mpiexec -n 2")
    args = parser.parse_args()
    common = [*shlex.split(args.launcher), str(args.driver.resolve(strict=True)),
              "--hpx:threads=1", "--hpx:use-process-mask", "--hpx:localities=2",
              "--hpx:ini=hpx.parcel.mpi.enable=1", "--amr.distributed=true"]

    def run(label, *flags, method="fft", reject=None):
        directory = root / label
        directory.mkdir()
        job = subprocess.run([*common, f"--gravity.solver={method}", *flags], cwd=directory,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                             timeout=120)
        if reject:
            if not job.returncode or reject not in job.stdout:
                raise RuntimeError(f"Expected {reject} in {label}\n{job.stdout}")
            return {}
        fields = dict(re.findall(r"\b(\w+)=([^\s]+)", job.stdout))
        if (job.returncode or fields.get("localities") != "2" or
                fields.get("solver", "multigrid") != method):
            raise RuntimeError(f"{label} did not use {method} on two sites\n{job.stdout}")
        for name in ("phi_relative_l2", "g_relative_l2", "energy", "potential_energy",
                     "total_energy_change", "residual"):
            if name in fields and not math.isfinite(float(fields[name])):
                raise RuntimeError(f"{label} has nonfinite {name}")
        if "steps" in fields:
            cycles = int(fields["poisson_cycles"])
            if int(fields["remote_poisson_cells"]) <= 0 or (cycles == 0) != (method == "fft"):
                raise RuntimeError(f"Wrong remote work for {label}\n{job.stdout}")
        print(label, fields.get("steps", fields.get("g_relative_l2")), flush=True)
        return fields

    with tempfile.TemporaryDirectory(prefix="gravity_fft_") as tmp:
        root = Path(tmp)
        for dimension in (2, 3):
            for mode in ("periodic", "multipole", "james"):
                label = f"static_{dimension}_{mode}"
                fields = run(label, "--run.problem=gravity", f"--run.mode={mode}",
                             f"--gravity.dimensions={dimension}", "--grid.order=6",
                             "--grid.cellsPerAxis=16", "--output.enabled=true")
                if float(fields["phi_relative_l2"]) > .001 or float(fields["g_relative_l2"]) > .02:
                    raise RuntimeError(f"Unexpected {label} errors")
                for rank in (0, 1):
                    path = root / label / f"gravity_{mode}_rank{rank}.csv"
                    with path.open() as stream:
                        if sum(1 for _ in stream) != 1 + 16**dimension // 2:
                            raise RuntimeError(f"Incorrect shard size in {path}")

        particle = ["--run.problem=dark_matter", "--run.mode=sphere",
                    "--grid.cellsPerAxis=8", "--initial.totalMass=1",
                    "--initial.particleCount=101", "--run.finalTime=0.2",
                    "--output.interval=1", "--checkpoint.interval=1", "--output.enabled=true"]
        full = run("particles", *particle)
        restart = f"--checkpoint.restart={root / 'particles' / 'dark_matter.1.chk.h5'}"
        resumed = run("resumed", *particle, restart)
        last = int(full["steps"])
        if last < 2 or int(resumed["steps"]) != last:
            raise RuntimeError("Particle restart did not advance to the same endpoint")
        for i in range(1, last + 1):
            file = f"dark_matter.{i}.csv"
            if (root / "particles" / file).read_bytes() != (root / "resumed" / file).read_bytes():
                raise RuntimeError(f"Particle restart changed {file}")
        run("mismatch", *particle, restart, method="multigrid", reject="gravity_solver")

        gas = ["--run.problem=jeans_stable", "--grid.cellsPerAxis=8", "--amr.levels=1",
               "--amr.layout=octree", "--amr.threshold=5e-7", "--amr.subcycle=true",
               "--checkpoint.interval=1", "--output.enabled=true"]
        run("gas", *gas, "--run.finalTime=0.0001")
        run("control", *gas, "--run.finalTime=0.0001", method="multigrid")
        mixed = [*gas, "--gravity.darkMatter=true", "--initial.particleCount=37",
                 "--initial.totalMass=0.03"]
        run("mixed", *mixed, "--run.finalTime=0.0001")
        checkpoint = root / "mixed" / "jeans_stable_gravity_dm.1.chk.h5"
        continued = run("continued", *mixed, "--run.finalTime=0.0002",
                        f"--checkpoint.restart={checkpoint}")
        if int(continued["steps"]) < 2 or int(continued["particles"]) != 37:
            raise RuntimeError("Mixed restart did not retain all particles and advance")


if __name__ == "__main__":
    main()
