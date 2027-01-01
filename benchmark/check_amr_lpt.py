#!/usr/bin/env python3
"""Check the coupled cosmology start, AMR gas + DM steps and restart across locality counts."""

import sys
import argparse
import csv
from itertools import product
import math
from pathlib import Path
import re
import shlex
import tempfile

from check_hpx_patches import check_poisson, diagnostics, run, traffic

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools import physical_constants as pc


BASE = "cosmology_3d_gravity_dm"
N = 8
LENGTH = 100 * 0.02  # Physical Mpc at the initial epoch, held fixed by this solver.
OMEGA_B, OMEGA_C = 0.049389, 0.26503
# H0 / c in inverse Mpc and G=1. The input box is comoving.
CRITICAL_MASS = 3 * (0.6732 * pc.REDUCED_HUBBLE_PER_MPC)**2 * 100**3 / (8 * math.pi)


def close(label, actual, expected):
    if not math.isclose(float(actual), expected, rel_tol=1e-11):
        raise RuntimeError(f"{label} is {actual}, expected {expected}")


def initial(directory, fields, distributed, perturbed):
    if fields["distributed_2lpt"] != str(int(distributed)):
        raise RuntimeError("Unexpected 2LPT generation path")
    close("initial epoch", fields["lpt_epoch"], .02)
    close("physical box length", fields["physical_box"], LENGTH)
    close("initial gas mass", fields["gas_mass"], OMEGA_B * CRITICAL_MASS)

    # Reconstruct the initial baryon density independently from the saved
    # CDM realization using cell-centered CIC with periodic wrapping.
    density = [0.] * N**3
    moving = False
    kinetic = 0.
    momentum = [0., 0., 0.]
    norm = [0., 0., 0.]
    with (directory / f"{BASE}.0.csv").open(newline="") as stream:
        bodies = list(csv.DictReader(stream))
    if len(bodies) != N**3:
        raise RuntimeError("Incomplete initial particle lattice")
    for i, p in enumerate(bodies):
        if int(p["id"]) != i or not all(math.isfinite(float(v)) for v in p.values()):
            raise RuntimeError(f"Invalid initial particle {i}")
        close("particle mass", p["mass"], OMEGA_C * CRITICAL_MASS / N**3)
        gas_mass = float(p["mass"]) * (OMEGA_B / OMEGA_C)
        for axis, d in enumerate("xyz"):
            v = float(p["p" + d])
            moving |= v != 0
            kinetic += .5 * gas_mass * v**2
            momentum[axis] += gas_mass * v
            norm[axis] += gas_mass * abs(v)
        corners = []
        for d in "xyz":
            x = float(p[d])
            if not 0 <= x < LENGTH:
                raise RuntimeError(f"Unwrapped particle {i}")
            u = x * N / LENGTH - .5
            j = math.floor(u)
            w = u - j
            corners.append(((j % N, 1 - w), ((j + 1) % N, w)))
        rho = gas_mass * (N / LENGTH)**3
        for (x, wx), (y, wy), (z, wz) in product(*corners):
            density[(x * N + y) * N + z] += rho * wx * wy * wz
    internal = float(fields["gas_specific_internal"])
    if not (math.isfinite(internal) and internal > 0):
        raise RuntimeError("Nonpositive initial gas internal energy")
    close("initial gas energy", fields["gas_energy"], kinetic + OMEGA_B * CRITICAL_MASS * internal)
    for axis, d in enumerate("xyz"):
        if not math.isclose(float(fields["gas_p" + d]), momentum[axis], abs_tol=1e-12 * norm[axis]):
            raise RuntimeError("Gas momentum differs from the shared realization")
    close("minimum gas density", fields["gas_density_min"], min(density))
    close("maximum gas density", fields["gas_density_max"], max(density))
    if (not math.isclose(min(density), max(density))) != perturbed or moving != perturbed:
        raise RuntimeError("Unexpected initial density fluctuations or particle motion")


def distributed_storage(fields, localities, restart, output_enabled):
    # On restart the census must use the checkpoint count, even when the
    # command line deliberately requests an invalid initial lattice.
    count = N**3
    peak = int(fields.get("console_io_peak", -1))
    limit = min(8192, (count + 1) // 2)
    if (int(fields.get("resident_particles", -1)) != count or
            not 0 < int(fields.get("console_owned_particles", 0)) < count or
            not (0 < peak <= limit if output_enabled else peak == 0)):
        raise RuntimeError(f"Invalid particle residency or console I/O peak: {fields}")
    # The console owns only its own leaves. Silo and restart may buffer
    # one remote block, regardless of the total number of refined leaves.
    cells = int(fields.get("resident_gas_cells", -1))
    local_cells = int(fields.get("console_owned_gas_cells", -1))
    gas_peak = int(fields.get("console_gas_io_peak", -1))
    if (cells != int(fields["cells"]) or not 0 < local_cells < cells or
            not (0 < gas_peak <= 4**3 if output_enabled else gas_peak == 0)):
        raise RuntimeError(f"Invalid gas residency or console I/O peak: {fields}")
    if restart:
        return

    # The first FFT worker gets the first remainder plane on uneven splits.
    local = ((N + localities - 1) // localities) * N**2
    packets = int(fields.get("lpt_deposit_packets", 0))
    if (int(fields.get("lpt_local_particles", -1)) != local or
            int(fields.get("lpt_remote_particles", -1)) != count - local or
            not 0 < int(fields.get("lpt_remote_cells", 0)) < N**3 or
            not 0 < packets <= int(fields.get("lpt_deposit_bytes", 0))):
        raise RuntimeError(f"Missing distributed lattice or gas deposition: {fields}")


def solve(args, directory, distributed, perturbed, restart=None, advance=False, output_enabled=True):
    directory.mkdir()
    if distributed:
        command = [*shlex.split(args.launcher), args.driver, f"--hpx:localities={args.localities}",
                   "--hpx:ini=hpx.parcel.mpi.enable=1", "--amr.distributed=true"]
    else:
        command = [args.driver, "--amr.parallel=false"]
    command += ["--hpx:threads=1", "--hpx:use-process-mask", "--run.problem=cosmology_3d",
                "--run.mode=2lpt", "--grid.scale.initial=.02", "--grid.boxLength=100",
                f"--grid.cellsPerAxis={N}", "--amr.levels=1", "--amr.blockSize=4",
                "--amr.layout=octree", "--amr.threshold=0.001", "--amr.subcycle=true",
                "--amr.regridInterval=1", "--run.finalTime=.0002" if advance else "--run.finalTime=.0001",
                "--checkpoint.interval=1",
                "--output.interval=1", "--hydro.integrator=" + ("rk" if perturbed else "ader")]
    if restart:
        # A noncubic count would fail if the generator were called on restart.
        command += [f"--checkpoint.restart={restart}", "--initial.particleCount=7",
                    "--lpt.sigma8=0", "--lpt.seed=99"]
    else:
        command += [f"--initial.particleCount={N**3}", "--lpt.seed=12345678901",
                    "--lpt.sigma8=" + (".78" if perturbed else "0")]
    if not output_enabled:
        command.append("--output.enabled=false")
    output = run(command, directory)
    lines = diagnostics(output)
    fields = dict(re.findall(r"\b(\w+)=(\S+)", output))
    if int(fields["steps"]) != (2 if advance else 1) or int(fields["particles"]) != N**3:
        raise RuntimeError(f"Wrong checkpoint cycle or particle count\n{output}")
    close("gas mass", float(fields["mass"]) * LENGTH**3, OMEGA_B * CRITICAL_MASS)
    close("particle mass", fields["particle_mass"], OMEGA_C * CRITICAL_MASS)
    if restart:
        fresh = {"distributed_2lpt", "lpt_local_particles", "lpt_remote_particles",
                 "lpt_remote_cells", "lpt_deposit_bytes", "lpt_deposit_packets"}
        if (not fresh.isdisjoint(fields) or bool(int(fields["cell_updates"])) != advance or
                (not advance and float(fields["total_energy_change"]))):
            raise RuntimeError(f"Unexpected restart initialization or advance\n{output}")
    else:
        if output_enabled:
            initial(directory, fields, distributed, perturbed)
        if not int(fields["cell_updates"]) or int(fields["finest_level"]) != int(perturbed):
            raise RuntimeError(f"Unexpected AMR hierarchy or inactive gas\n{output}")
    if distributed:
        distributed_storage(fields, args.localities, restart, output_enabled or restart is not None)
        refresh = bool(restart) and not advance
        case = "gravity3_cosmology" if refresh else "gravity3_dm_cosmology"
        counters = traffic(output, args.localities, case, single_patch=refresh)
        # A homogeneous right-hand side may need no multigrid cycles.
        if perturbed:
            check_poisson(case, output, counters, refresh=refresh)
    return lines, fields


def compare_fresh(args, root, perturbed):
    case = "perturbed" if perturbed else "homogeneous"
    serial, parallel = root / f"{case}_serial", root / f"{case}_parallel"
    reference, _ = solve(args, serial, False, perturbed)
    candidate, result = solve(args, parallel, True, perturbed)
    if reference != candidate:
        raise RuntimeError(f"Serial and distributed {case} diagnostics differ")
    if not perturbed:
        quiet, _ = solve(args, root / "no_output", True, False, output_enabled=False)
        if quiet != candidate:
            raise RuntimeError("Disabling output changed initial or evolved particle totals")
    for cycle in (0, 1):
        name = f"{BASE}.{cycle}.csv"
        if (serial / name).read_bytes() != (parallel / name).read_bytes():
            raise RuntimeError(f"Different {case} particle data at cycle {cycle}")
    checkpoint = f"{BASE}.1.chk.h5"
    report = run([args.compare, serial / checkpoint, parallel / checkpoint], root)
    patches, levels, datasets, _ = report.strip().split(",")
    if datasets != "8" or (not perturbed and (patches, levels) != ("8", "0")):
        raise RuntimeError(f"Unexpected {case} gas + DM checkpoint {report}")
    return parallel, result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--launcher", required=True)
    parser.add_argument("--localities", type=int, default=2)
    parser.add_argument("--compare", type=Path)
    args = parser.parse_args()
    args.driver = args.driver.resolve(strict=True)
    args.compare = (args.compare or args.driver.with_name("compare_patch_fields")).resolve(strict=True)
    if args.localities < 2 or not shlex.split(args.launcher):
        parser.error("supply a launcher for at least two HPX localities")

    with tempfile.TemporaryDirectory(prefix="amr_lpt_") as tmp:
        root = Path(tmp)
        compare_fresh(args, root, False)
        full, result = compare_fresh(args, root, True)
        resumed = root / "restart"
        checkpoint = f"{BASE}.1.chk.h5"
        _, restored = solve(args, resumed, True, True, full / checkpoint)
        name = f"{BASE}.1.csv"
        if (full / name).read_bytes() != (resumed / name).read_bytes():
            raise RuntimeError("Restart changed particle data")
        for key in ("mass", "energy", "particle_mass", "particle_kinetic",
                    "particle_px", "particle_py", "particle_pz"):
            if result[key] != restored[key]:
                raise RuntimeError(f"Restart changed {key}")
        local, remote = root / "continue_one", root / "continue_many"
        reference, _ = solve(args, local, False, True, full / checkpoint, advance=True)
        candidate, _ = solve(args, remote, True, True, full / checkpoint, advance=True)
        if reference != candidate:
            raise RuntimeError("Continuing the same checkpoint changed diagnostics")
        quiet, _ = solve(args, root / "restart_no_output", True, True, full / checkpoint,
                              advance=True, output_enabled=False)
        if quiet != candidate:
            raise RuntimeError("Restart without snapshots changed the evolved diagnostics")
        second = f"{BASE}.2.chk.h5"
        run([args.compare, local / second, remote / second], root)
        print("Serial/distributed parity passed for homogeneous ADER, perturbed RK and restart")


if __name__ == "__main__":
    main()
