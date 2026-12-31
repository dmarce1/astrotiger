#!/usr/bin/env python3
"""Compare single-locality and distributed MCFLD on CPU or CUDA.

Add --cuda to check both single-locality and distributed CUDA against the CPU reference.

python3 benchmark/check_mcfld_hpx.py ./build/octoII --launcher /path/to/hpxrun.py
"""

import sys
import argparse
import csv
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
import tempfile
from typing import NamedTuple

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools import physical_constants as pc


class Case(NamedTuple):
    mode: str
    transport: str
    partition: str
    levels: int = 1
    subcycle: bool = False
    hydro: bool = False
    regrid: bool = False
    velocity: float = 0.
    outflow: bool = False


CASES = {
    "hybrid_sync": Case("interface", "hybrid", "level", 2, regrid=True),
    "hybrid_subcycle": Case("interface", "hybrid", "morton", 2, subcycle=True, regrid=True),
    "imc_periodic": Case("streaming", "imc", "domain"),
    "imc_outflow": Case("streaming", "imc", "morton", subcycle=True, outflow=True),
    "moving_interface": Case("interface", "hybrid", "domain", subcycle=True, velocity=1.e5),
    "diffusion": Case("diffusion", "diffusion", "morton"),
    "hydro_sync": Case("interface", "hybrid", "domain", hydro=True),
    "hydro_subcycle": Case("interface", "hybrid", "level", subcycle=True, hydro=True),
}
FIELDS = ("rho", "vx", "vy", "vz", "temperature", "gas_energy", "E0", "radiation_energy")
COUNTERS = ("steps", "diffusion_cells", "packets", "passes", "retries", "leaves", "level",
            "regrids", "radiation_steps", "hydro_leaf_steps", "diffusion_leaf_steps")
BUDGET = ("mc_to_diffusion", "diffusion_to_mc", "escaped", "injected", "external_work")
WIDTH, LENGTH = 4, 100.


def hpx_command(args):
    if any(Path(word).name == "hpxrun.py" for word in args.launcher):
        return [*args.launcher, "-l", str(args.localities), "-t", str(args.distributed_threads),
                "--", args.driver]
    return [*args.launcher, args.driver, f"--hpx:localities={args.localities}",
            f"--hpx:threads={args.distributed_threads}"]


def run(command, directory, cuda):
    # Exercise the explicit solver option independently of automatic selection.
    # Preserve the launcher's device assignment for both CUDA runs.
    env = dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0",
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    if cuda:
        command = [*command, "--mcfld.cuda=true"]
    else:
        env["CUDA_VISIBLE_DEVICES"] = ""
    env.pop("OCTOII_AMR_PROFILE", None)
    directory.mkdir()
    result = subprocess.run(command, cwd=directory, env=env, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True, errors="replace")
    if result.returncode:
        raise RuntimeError(f"{' '.join(map(str, command))} exited {result.returncode}\n"
                           f"{result.stdout[-2500:]}")
    reports = re.findall(r"\bmcfld mode=[^\n]+", result.stdout)
    if len(reports) != 1:
        raise AssertionError(f"Expected one MCFLD summary in {directory}\n{result.stdout[-1500:]}")
    summary = dict(re.findall(r"(\w+)=([^\s]+)", reports[0]))
    for key in (*COUNTERS, "sites", "active_sites", "migrations", "hydro",
                "cuda_packet_sites", "cuda_diffusion_sites"):
        summary[key] = int(summary[key])
        if summary[key] < 0:
            raise AssertionError(f"Negative {key} in {reports[0]}")
    for key in (*BUDGET, "relative_energy_error", "time_s", "linear_residual"):
        summary[key] = float(summary[key])
        if not math.isfinite(summary[key]):
            raise AssertionError(f"Nonfinite {key} in {reports[0]}")
    return summary


def close(name, actual, expected, atol=1.e-13, rtol=3.e-10):
    if not math.isclose(actual, expected, abs_tol=atol, rel_tol=rtol):
        raise AssertionError(f"{name} got {actual}, expected {expected}")


def profile(directory, stats, case):
    path = directory / "mcfld.csv"
    if list(directory.rglob("*.csv")) != [path]:
        raise AssertionError(f"Expected exactly one mcfld.csv under {directory}")
    rows = {}
    with path.open(newline="") as file:
        reader = csv.DictReader(file)
        if reader.fieldnames != ["x", "y", "z", *FIELDS, "diffusion_fraction", "level", "dx",
                                 "volume"]:
            raise AssertionError(f"Unexpected columns in {path} {reader.fieldnames}")
        for row in reader:
            data = {k: float(v) for k, v in row.items()}
            level = int(row["level"])
            if (not all(math.isfinite(v) for v in data.values()) or not 0 <= level <= case.levels
                    or min(data[k] for k in ("rho", "temperature", "gas_energy")) <= 0
                    or min(data["E0"], data["radiation_energy"]) < 0
                    or data["diffusion_fraction"] not in (0., 1.)):
                raise AssertionError(f"Invalid leaf in {path} at line {reader.line_num}")
            size = WIDTH << level
            dx = LENGTH / size
            index = tuple(math.floor(data[k] / dx) for k in "xyz")
            if (data["dx"] != dx or data["volume"] != dx**3 or
                    any(not 0 <= i < size or data[k] != (i + .5) * dx
                        for k, i in zip("xyz", index)) or (level, index) in rows):
                raise AssertionError(f"Invalid or duplicate geometry in {path} at {level, index}")
            rows[level, index] = data
    for level, index in rows:
        for shift in range(1, level + 1):
            if (level - shift, tuple(i >> shift for i in index)) in rows:
                raise AssertionError(f"Overlapping leaf in {path} at {level, index}")
    if (not rows or len(rows) != stats["leaves"] or max(level for level, _ in rows) != stats["level"]
            or sum(r["diffusion_fraction"] for r in rows.values()) != stats["diffusion_cells"]
            or sum(r["volume"] for r in rows.values()) != LENGTH**3):
        raise AssertionError(f"Inconsistent mesh or diffusion mask in {path}")
    # Only the static, transparent photon test uses open boundaries.
    mass = math.fsum(r["rho"] * r["volume"] for r in rows.values())
    close(f"{path} mass", mass, .001 * LENGTH**3, rtol=2.e-12)
    if case.transport != "hybrid":
        # With no regrid, absorption or gas motion we can recover the initial
        # cell-center quadrature independently of the driver's energy ledger.
        def pulse(r):
            x, y, z = (r[k] / LENGTH for k in "xyz")
            return .001 + 10 * math.exp(-((x - .25)**2 + (y - .5)**2 + (z - .5)**2) / .01)

        initial = LENGTH**3 if case.transport == "diffusion" else math.fsum(
            pulse(r) * r["volume"] for r in rows.values())
        energy = math.fsum(r["radiation_energy"] * r["volume"] for r in rows.values())
        close(f"{path} radiation energy", energy + stats["escaped"], initial)
    return rows


def verify(stats, rows, case, sites, cuda):
    steps = 3 if case.regrid else 2
    backend = "cuda" if cuda else "cpu"
    if (stats["backend"] != backend or stats["mode"] != case.mode or stats["steps"] != steps
            or stats["transport"] != case.transport or stats["hydro"] != case.hydro
            or stats["sites"] != sites or not min(sites, 2) <= stats["active_sites"] <= sites
            or (sites == 1 and stats["migrations"]) or stats["level"] != case.levels
            or bool(stats["regrids"]) != case.regrid or stats["regrids"] >= steps
            or abs(stats["relative_energy_error"]) > 1.e-8 or stats["linear_residual"] < 0
            or stats["escaped"] < 0 or bool(stats["escaped"]) != case.outflow
            or stats["injected"] != 0 or (case.velocity and not stats["external_work"])):
        raise AssertionError(f"Unexpected MCFLD summary {stats}")
    # These are owners that actually performed device work. The hybrid
    # partition can put all thick leaves or all packets on a single owner.
    packets = stats["cuda_packet_sites"]
    diffusion = stats["cuda_diffusion_sites"]
    if not cuda or sites == 1:
        if packets or diffusion:
            raise AssertionError(f"Unexpected distributed CUDA work in control run {stats}")
    elif case.transport == "imc":
        if not 2 <= packets <= sites or diffusion:
            raise AssertionError(f"Expected multiple CUDA packet owners only {stats}")
    elif case.transport == "diffusion":
        if packets or not 2 <= diffusion <= sites:
            raise AssertionError(f"Expected multiple CUDA diffusion owners only {stats}")
    elif not (1 <= packets <= sites and 1 <= diffusion <= sites):
        raise AssertionError(f"Expected both CUDA packet and diffusion work {stats}")
    close("physical end time", stats["time_s"], .02 * steps * LENGTH / pc.SPEED_OF_LIGHT, atol=0.)
    if stats["radiation_steps"] < steps or stats["passes"] < stats["radiation_steps"]:
        raise AssertionError(f"Too few radiation steps or replays {stats}")
    if case.subcycle and stats["radiation_steps"] <= steps:
        raise AssertionError(f"No radiation subcycling {stats}")
    if not stats["retries"] and not (case.regrid and case.subcycle):
        ticks = steps * (2**case.levels if case.subcycle else 1)
        if stats["radiation_steps"] != ticks:
            raise AssertionError(f"Expected {ticks} accepted radiation intervals {stats}")
    if case.hydro or case.velocity:
        # Frozen hierarchy, two gas half advances per macro step.
        updates = 2 * steps * sum(2**level if case.subcycle else 1 for level, _ in rows)
        if stats["hydro_leaf_steps"] != updates:
            raise AssertionError(f"Expected {updates} gas leaf updates {stats}")
    elif stats["hydro_leaf_steps"]:
        raise AssertionError(f"Unexpected gas advances {stats}")
    if not stats["retries"] and not case.regrid:
        sources = steps * sum(2**level if case.subcycle else 1
                              for (level, _), row in rows.items() if row["diffusion_fraction"])
        if stats["diffusion_leaf_steps"] != sources:
            raise AssertionError(f"Expected {sources} thick-cell source updates {stats}")
    if case.transport == "hybrid":
        if (not 0 < stats["diffusion_cells"] < len(rows) or not stats["packets"]
                or min(stats["mc_to_diffusion"], stats["diffusion_to_mc"]) <= 0):
            raise AssertionError(f"Missing two-way packet/diffusion transfer {stats}")
    elif case.transport == "imc":
        lost = 4 * len(rows) - stats["packets"]
        if stats["diffusion_cells"] or lost < 0 or bool(lost) != case.outflow:
            raise AssertionError(f"Wrong transparent packet census {stats}")
        if sites > 1 and not stats["migrations"]:
            raise AssertionError(f"No photons crossed locality boundaries {stats}")
    elif stats["packets"] or stats["diffusion_cells"] != len(rows) or stats["migrations"]:
        raise AssertionError(f"Unexpected pure diffusion census {stats}")


def check(args, root, name):
    case = CASES[name]
    boundary = "reflecting" if case.transport == "hybrid" else "periodic"
    options = ["--hpx:use-process-mask", "--run.problem=mcfld", f"--run.mode={case.mode}",
               f"--grid.cellsPerAxis={WIDTH}", f"--grid.boxLength={LENGTH}",
               f"--run.finalTime={.06 if case.regrid else .04}", "--output.enabled=true",
               "--amr.layout=octree", f"--amr.levels={case.levels}",
               f"--amr.subcycle={str(case.subcycle).lower()}",
               f"--amr.regridInterval={int(case.regrid)}", "--amr.threshold=.08",
               f"--mcfld.transport={case.transport}", f"--mcfld.hydro={str(case.hydro).lower()}",
               f"--mcfld.packetsPerCell={2 if case.regrid else 4}", "--mcfld.seed=42",
               f"--mcfld.velocityX={case.velocity}",
               f"--mcfld.boundary={'outflow' if case.outflow else boundary}"]
    serial = [args.driver, "--hpx:threads=1", "--amr.distributed=false", *options]
    parallel = [*hpx_command(args), "--amr.distributed=true",
                f"--amr.partition={case.partition}", *options]

    def execute(tag, command, sites, cuda):
        directory = root / tag
        stats = run(command, directory, cuda)
        rows = profile(directory, stats, case)
        verify(stats, rows, case, sites, cuda)
        return stats, rows

    def compare(label, baseline, candidate):
        a, reference = baseline
        b, result = candidate
        for key in COUNTERS:
            if a[key] != b[key]:
                raise AssertionError(f"{name} {label} {key} differs, got {b[key]}, expected {a[key]}")
        for key in BUDGET:
            close(f"{name} {label} {key}", b[key], a[key])
        if result.keys() != reference.keys():
            raise AssertionError(f"{name} {label} leaf geometry differs")
        for cell, expected in reference.items():
            for key in (*FIELDS, "diffusion_fraction"):
                close(f"{name} {label} leaf {cell} {key}", result[cell][key], expected[key])

    cpu = execute("serial", serial, 1, False)
    if args.cuda:
        gpu = execute("serial_cuda", serial, 1, True)
        compare("serial CUDA vs CPU", cpu, gpu)
    distributed = execute("distributed", parallel, args.localities, args.cuda)
    compare("distributed vs CPU", cpu, distributed)
    if args.cuda:
        compare("distributed vs serial CUDA", gpu, distributed)
    b, _ = distributed
    owners = (f" cuda_packet_sites={b['cuda_packet_sites']}"
              f" cuda_diffusion_sites={b['cuda_diffusion_sites']}" if args.cuda else "")
    print(f"{name} passed on {b['active_sites']}/{b['sites']} sites, "
          f"partition={case.partition} leaves={b['leaves']} migrations={b['migrations']} "
          f"radiation_steps={b['radiation_steps']} hydro_leaf_steps={b['hydro_leaf_steps']}{owners}",
          flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--launcher", type=shlex.split, default="hpxrun.py",
                        help="hpxrun.py with optional flags, or a configured HPX launcher prefix")
    parser.add_argument("--localities", type=int, default=2)
    parser.add_argument("--distributed-threads", type=int, default=1)
    parser.add_argument("--case", action="append", choices=CASES)
    parser.add_argument("--cuda", action="store_true",
                        help="check serial and distributed CUDA against the serial CPU solution")
    args = parser.parse_args()
    if not args.launcher or args.localities < 2 or args.distributed_threads < 1:
        parser.error("provide an HPX launcher, at least two localities and a positive thread count")
    args.driver = args.driver.resolve()
    for name in args.case or CASES:
        with tempfile.TemporaryDirectory(prefix=f"octoII_mcfld_{name}_") as directory:
            check(args, Path(directory).resolve(), name)


if __name__ == "__main__":
    main()
