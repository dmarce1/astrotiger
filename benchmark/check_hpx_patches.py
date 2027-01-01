#!/usr/bin/env python3
"""Compare full AMR checkpoint datasets and radiation profiles with serial patch execution.

(cd build && h5c++ -std=c++17 -O2 ../benchmark/compare_patch_fields.cpp -o compare_patch_fields)
taskset -c 18-21 python3 benchmark/check_hpx_patches.py ./build/octoII > checks.csv

Use --launcher 'mpiexec -n 2' for serial vs distributed execution.
The launcher is split into arguments, without a shell. Use absolute paths for
any process-binding wrapper. Use --batch-cycles=1 to return after each cycle.
Each invocation runs in its own scratch directory. Particle migration cases
always start from a checkpoint with two bodies crossing the periodic seam.
Use --shard 1 6 through --shard 6 6 for six disjoint groups of cases.
Use --cold-stress with a migration case for the original long rejection test.
"""
import argparse
import csv
import filecmp
import os
import re
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile

# Fixed level-zero layouts: number of hydro patches and Poisson mesh width.
UNIFORM_GRAVITY = {"gravity3_idle": (1, 4), "gravity3_dm_idle": (1, 4),
                   "gravity3_jeans_uniform": (27, 16)}


def cases():
    def add(name, problem, width, method, stepping, *options, levels=1, checkpoint=1):
        return name, [
            f"--run.problem={problem}", f"--grid.cellsPerAxis={width}",
            f"--hydro.integrator={method}", f"--amr.levels={levels}",
            "--amr.subcycle=" + ("true" if stepping == "subcycle" else "false"),
            "--run.finalTime=0.00001", "--output.enabled=true", "--output.interval=0",
            f"--checkpoint.interval={checkpoint}", *options,
        ]

    octree = "--amr.layout=octree"
    for method in ("rk", "ader"):
        for step in ("sync", "subcycle"):
            suffix = f"{method}_{step}"
            yield add(f"euler2_{suffix}", "sod", 64, method, step, levels=2)
            yield add(f"euler3_{suffix}", "sedov_3d", 12, method, step, octree)
            for dim, problem, n in ((2, "alfven_wave", 16), (3, "alfven_wave_3d", 8)):
                for cleaning in ("ct", "glm"):
                    yield add(f"mhd{dim}_{cleaning}_{suffix}", problem, n, method, step,
                              f"--hydro.mhdCleaning={cleaning}")
    for method in ("rk", "ader"):
        # Multiple cycles in one action, then retag and transfer overlapping cells.
        name, options = add(f"euler2_{method}_regrid", "sod", 32, method, "subcycle", octree)
        yield name, [o for o in options if not o.startswith(("--run.finalTime=", "--checkpoint.interval="))] + [
            "--run.finalTime=0.013", "--checkpoint.interval=4", "--amr.regridInterval=3"]
    # Sample only the final cycle of a batch. Require mixed levels in the
    # resulting checkpoints and compare every gas coefficient across owners.
    name, options = add("euler2_shadow_regrid", "sod", 48, "rk", "subcycle", octree,
                        "--amr.shadow=true", "--amr.threshold=0.0005",
                        "--amr.regridInterval=2", checkpoint=4)
    yield name, [o for o in options if not o.startswith("--run.finalTime=")] + ["--run.finalTime=0.01"]
    yield "euler2_shadow_r3", [o for o in options if not o.startswith(
        ("--grid.cellsPerAxis=", "--run.finalTime="))] + [
        "--amr.ratio=3", "--grid.cellsPerAxis=72", "--run.finalTime=0.005"]
    yield add("mhd2_vortex_ader_subcycle", "orszag_tang", 16, "ader", "subcycle", octree,
              "--amr.blockSize=2", "--amr.threshold=0.17", "--hydro.mhdCleaning=ct")
    yield add("mhd2_hll_rk_sync", "alfven_wave", 16, "rk", "sync",
              "--hydro.mhdSolver=hll", "--hydro.mhdCleaning=glm")
    for solver, step in (("hll", "sync"), ("hllc", "subcycle")):
        srhd = ("--run.mode=srhd", f"--hydro.srhdSolver={solver}")
        yield add(f"srhd2_{solver}_rk_{step}", "sod", 32, "rk", step, *srhd)
        yield add(f"srhd3_{solver}_rk_{step}", "sedov_3d", 12, "rk", step, octree, *srhd)
    yield add("helmholtz2_rk_subcycle", "sod", 32, "rk", "subcycle", octree,
              "--hydro.eos=helmholtz")
    yield add("helmholtz3_rk_sync", "sod_3d", 12, "rk", "sync", octree,
              "--hydro.eos=helmholtz")
    for method in ("rk", "ader"):
        for step in ("sync", "subcycle"):
            yield add(f"gravity3_{method}_{step}", "sedov_3d", 12, method, step, octree,
                      "--gravity.selfGravity=true")
            yield add(f"gravity3_dm_{method}_{step}", "sedov_3d", 12, method, step, octree,
                      "--gravity.darkMatter=true", "--initial.particleCount=177",
                      "--initial.totalMass=0.03")
            for clock in ("physical", "supercomoving"):
                yield add(f"motion3_{clock}_{method}_{step}", "sedov_3d", 12, method, step, octree,
                          "--grid.scale.initial=0.5", "--grid.scale.rate=1",
                          "--grid.omega.x=1", "--grid.omega.y=-2", "--grid.omega.z=2",
                          f"--grid.omega.clock={clock}")

    # Keep multiple gravity steps in each batch unless --batch-cycles overrides it.
    for step in ("sync", "subcycle"):
        yield add(f"gravity3_dm_migrate_{step}", "sedov_3d", 12, "rk", step, octree,
                  "--gravity.darkMatter=true", "--initial.particleCount=2",
                  "--initial.totalMass=2e-6", "--amr.regridInterval=2", checkpoint=20)
    # Exercise projection of both gas and species and the self-gravity
    # binding correction when the restarted hierarchy coarsens.
    yield add("gravity3_coarsen", "sedov_3d", 12, "rk", "sync", octree,
              "--gravity.selfGravity=true", "--hydro.species=2", "--amr.regridInterval=1")
    yield add("gravity3_idle", "sod_3d", 4, "rk", "sync", "--gravity.selfGravity=true", levels=0)
    yield add("gravity3_dm_idle", "sod_3d", 4, "rk", "sync", "--gravity.darkMatter=true",
              "--initial.particleCount=177", "--initial.totalMass=0.03", levels=0)
    # The Jeans problem has length 3 and a nonuniform density. Its 12-cubed
    # hydro grid overlaps an independently partitioned 16-cubed Poisson grid.
    yield add("gravity3_jeans_uniform", "jeans_stable", 12, "rk", "sync", octree,
              "--amr.blockSize=4", levels=0)

    # Four patches and two steps. The periodic seam and the interior cut
    # each require one cell per direction, with two doubles per cell.
    yield "rad_slab_counts", [
        "--run.problem=radiation_front", "--grid.cellsPerAxis=8", "--run.finalTime=0.1",
        octree, "--amr.blockSize=2", "--amr.levels=0", "--amr.subcycle=false",
        "--amr.regridInterval=0", "--output.enabled=true",
    ]
    for problem, n, stop, step in (
        ("radiation_front", 64, "0.02", "subcycle"),
        ("radiation_front", 64, "0.01", "sync"),
        *((f"streaming_front_m{i}", 16, "0.125", "subcycle") for i in range(1, 5)),
        *((f"streaming_wave_m{i}", 8, "0.04", "sync") for i in range(1, 5)),
        *((f"gaussian_diffusion_m{i}", 8, "0.05", "sync") for i in range(1, 5)),
    ):
        mesh = ["--amr.levels=2"] if n == 64 else [octree, "--amr.blockSize=2", "--amr.levels=1"]
        yield f"rad_{problem}_{step}", [
            f"--run.problem={problem}", f"--grid.cellsPerAxis={n}", f"--run.finalTime={stop}",
            *mesh, "--amr.regridInterval=1", "--output.enabled=true",
            "--amr.subcycle=" + ("true" if step == "subcycle" else "false"),
        ]


def traffic(output, localities, case, *, single_patch=False):
    lines = re.findall(r"^localities=.*", output, re.MULTILINE)
    if len(lines) != 1:
        raise RuntimeError(f"Expected one distributed patch report in {case}")
    counters = {}
    for field in lines[0].split():
        key, _, value = field.partition("=")
        if key in counters or not value.isdecimal():
            raise RuntimeError(f"Invalid distributed counter {field} in {case}")
        counters[key] = int(value)
    required = ["transfer_bytes", "transfer_buffers"]
    if case.startswith("mhd"):
        required.append("remote_cells")
    elif "streaming_front" not in case and not single_patch:
        # A single patch or a transversely split x-only front has no remote halo.
        required.extend(["halo_bytes", "halo_buffers"])
    if case.startswith("gravity"):
        required.extend(["gravity_bytes", "gravity_buffers"])
    if case == "gravity3_dm_idle":
        if counters.get("remote_particle_steps") != 0 or counters.get("particle_migrations") != 0:
            raise RuntimeError(f"Expected all particles to remain on the only patch owner: {counters}")
    elif case.startswith("gravity3_dm_"):
        required.append("remote_particle_steps")
        if case.startswith("gravity3_dm_migrate_") and counters.get("particle_migrations", 0) < 2:
            raise RuntimeError(f"Expected two migrations across the periodic seam: {counters}")
    if case == "rad_slab_counts" and localities == 2:
        if counters.get("halo_bytes") != 128 or counters.get("halo_buffers") != 4:
            raise RuntimeError(f"Unexpected two-step slab exchange {counters}")
    if counters.get("localities") != localities or any(counters.get(k, 0) <= 0 for k in required):
        raise RuntimeError(f"Missing distributed patch traffic\n{output[-2500:]}")
    return counters


def check_poisson(case, output, counters, *, refresh=False):
    # Even with only one hydro patch, other sites must own Poisson cells.
    cells = counters.get("poisson_cells", 0)
    if not (0 < counters.get("remote_poisson_cells", 0) < cells
            and counters.get("poisson_cycles", 0) > 0
            and 0 < counters.get("poisson_bytes", 0) <= counters["gravity_bytes"]
            and 0 < counters.get("poisson_buffers", 0) <= counters["gravity_buffers"]):
        raise RuntimeError(f"Invalid distributed Poisson work or traffic in {case}: {counters}")
    if case in UNIFORM_GRAVITY:
        # One initial solve, then an updated field only if time advances.
        width = UNIFORM_GRAVITY[case][1]
        solves = 1 if refresh else 2
        if cells != solves * width**3 or f"gravity=periodic poisson_width={width} " not in output:
            raise RuntimeError(f"Expected {solves} {width}^3 Poisson solves in {case}: {counters}")
        # The console takes its share of the plane pairs, rounded up.
        sites = counters["localities"]
        local_planes = 2 * ((width // 2 + sites - 1) // sites)
        if counters["remote_poisson_cells"] != cells - solves * local_planes * width**2:
            raise RuntimeError(f"Incorrect Poisson slab ownership in {case}: {counters}")


def gas_residency(case, output, restart, writing=True):
    if not case.startswith(("euler", "motion", "srhd", "helmholtz", "gravity")):
        return
    fields = {key: int(value) for key, value in re.findall(r"\b(\w+)=(\d+)", output)}
    cells = fields.get("cells", 0)
    patches = fields.get("patches", 0)
    owned = fields.get("console_owned_gas_cells", -1)
    peak = fields.get("console_gas_io_peak", -1)
    if cells <= 0 or fields.get("resident_gas_cells") != cells or not 0 <= owned <= cells:
        raise RuntimeError(f"Missing gas ownership for {case}: {fields}")
    if patches > 1 and owned == cells:
        raise RuntimeError(f"No remote gas patches for {case}")
    if not case.startswith("gravity3_dm_") and "resident_particles" in fields:
        raise RuntimeError(f"Unexpected particle session for {case}")
    if not restart and not writing:
        if peak != 0:
            raise RuntimeError(f"Staged gas without I/O in {case}: {peak}")
    elif (patches > 1 or restart) and peak <= 0:
        raise RuntimeError(f"No patch staged for I/O in {case}")
    if case in ("gravity3_idle", "gravity3_jeans_uniform"):
        # One scalar request and reply per remote site even for the 27-patch
        # hierarchy. Include the optional Poisson counters in the upper bound.
        peers = fields["localities"] - 1
        if fields["transfer_buffers"] != 2 * peers or fields["transfer_bytes"] > 134 * peers:
            raise RuntimeError(f"Unexpected gas-only interval transfers in {case}: {fields}")
    if case in UNIFORM_GRAVITY and peak > 4**3:
        raise RuntimeError(f"Staged more than one octree block for {case}: {peak}")


def diagnostics(output):
    lines = tuple(line for line in output.splitlines()
                  if line.startswith(("amr dimensions=", "steps=", "gravity=periodic ", "wave_l1=",
                                      "density_l1=", "grid.omega=", "particles=")))
    if not any("cell_updates=" in line for line in lines) or not any("steps=" in line and
            "fine_steps=" not in line for line in lines):
        raise RuntimeError(f"Missing solver diagnostics\n{output[-2500:]}")
    return lines


def run(command, cwd):
    result = subprocess.run(command, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            text=True, errors="replace")
    if result.returncode:
        raise RuntimeError(f"{' '.join(map(str, command))} exited {result.returncode}\n"
                           f"{result.stdout[-2500:]}")
    return result.stdout


def run_serial(command, cwd):
    output = run(command, cwd)
    # These drivers emit a patch traffic report only for distributed runs.
    if re.search(r"^localities=", output, re.MULTILINE):
        raise RuntimeError("Unexpected distributed patch report in serial reference")
    return output


def restart_options(args, seed, options, migrate, coarsen=False, *, cold=False):
    seed.mkdir()
    run_serial([args.driver, "--hpx:threads=1", "--hpx:use-process-mask",
                "--amr.parallel=false", *options], seed)
    saved = max(seed.glob("*.chk.h5"), key=lambda f: int(f.name.split(".")[-3]))
    if migrate:
        fixture = seed / "migration.chk.h5"
        mode = "--seed-cold-migration" if cold else "--seed-particle-migration"
        run([args.compare, mode, saved, fixture], seed)
        saved = fixture
    if coarsen:
        fixture = seed / "coarsen.chk.h5"
        run([args.compare, "--seed-gas-coarsening", saved, fixture], seed)
        saved = fixture
    stop = float(next(o.split("=")[1] for o in options if o.startswith("--run.finalTime=")))
    # In the cold copy drift only 0.0085 toward the seam from z=0.99/0.01.
    # A full particle step crosses it and can supply heat instead of a debit.
    end = stop + 1.e-6 if cold else 2 * stop
    return stop, [o for o in options if not o.startswith("--run.finalTime=")] + [
        f"--checkpoint.restart={saved}", f"--run.finalTime={end}"]


def check_cold_rejection(args, root, options):
    # Keep both heavy particles. By default, cool a separate copy of the
    # gas to make the very first step fail. Never modify the positive case.
    heavy = ["--initial.totalMass=0.03" if o.startswith("--initial.totalMass=") else o
             for o in options]
    _, replay = restart_options(args, root / "cold_seed", heavy, True,
                                cold=not getattr(args, "cold_stress", False))
    cold = root / "cold"
    cold.mkdir()
    result = subprocess.run([args.driver, "--hpx:threads=1", "--hpx:use-process-mask",
                             "--amr.parallel=false", *replay], cwd=cold, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if result.returncode != 1 or "Insufficient neighboring heat for gravitational work" not in result.stdout:
        raise RuntimeError(f"Expected a cold gas rejection, got {result.returncode}\n{result.stdout[-2500:]}")


def command(args, parallel):
    launcher, distributed = [], []
    threads = args.threads
    if parallel and args.launcher:
        launcher = shlex.split(args.launcher)
        threads = args.distributed_threads
        distributed = [f"--hpx:localities={args.localities}", "--hpx:ini=hpx.parcel.mpi.enable=1",
                       "--amr.distributed=true", f"--amr.batchCycles={args.batch_cycles}"]
    return [*launcher, args.driver, f"--hpx:threads={threads}", "--hpx:use-process-mask",
            f"--amr.parallel={str(parallel).lower()}", *distributed]


def check(args, case, options, root, *, inspect_distributed=None, level_zero_patches=None):
    checkpoints = []
    radiation = case.startswith("rad_")
    mixed = case.startswith("gravity3_dm_")
    migrate = case.startswith("gravity3_dm_migrate_")
    reference = None
    refresh_reference = None
    if migrate:
        check_cold_rejection(args, root, options)
    if args.restart or migrate:
        stop, options = restart_options(args, root / "seed", options, migrate,
                                        case == "gravity3_coarsen")
    if args.restart and case == "gravity3_coarsen":
        options += ["--amr.threshold=100"]
        level_zero_patches = 27
    for parallel in (False, True):
        destination = root / ("candidate" if parallel else "serial")
        destination.mkdir()
        distributed = parallel and args.launcher
        invocation = command(args, parallel)
        execute = run if parallel else run_serial
        if args.restart and args.launcher and case in UNIFORM_GRAVITY:
            # Restore at the saved time. Exercise the diagnostic-only solve
            # with both a single hydro patch and a split hydro hierarchy.
            refresh = [o for o in options if not o.startswith(("--run.finalTime=", "--output.enabled="))]
            output = execute([*invocation, *refresh, f"--run.finalTime={stop}", "--output.enabled=false"],
                             destination)
            current = diagnostics(output)
            if "cell_updates=0" not in output.split() or "total_energy_change=0" not in output.split():
                raise RuntimeError(f"State changed during gravity refresh in {case}: {current}")
            if distributed:
                counters = traffic(output, args.localities, case, single_patch=True)
                check_poisson(case, output, counters, refresh=True)
                gas_residency(case, output, True, writing=False)
                if current != refresh_reference:
                    raise RuntimeError(f"Different refresh diagnostics\n{refresh_reference}\n{current}")
            else:
                refresh_reference = current
        if distributed and case == "gravity3_jeans_uniform" and not args.restart:
            silent = [o for o in options if not o.startswith("--output.enabled=")]
            no_io = run([*invocation, *silent, "--output.enabled=false"], destination)
            gas_residency(case, no_io, False, writing=False)
            if diagnostics(no_io) != reference:
                raise RuntimeError(f"Gas diagnostics changed with output disabled in {case}")
        output = execute([*invocation, *options], destination)
        if case.startswith("euler2_shadow_") and "amr.shadow=true" not in output.splitlines():
            raise RuntimeError("Shadow tagging was not selected")
        if distributed:
            gas_residency(case, output, args.restart or migrate)
            counters = traffic(output, args.localities, case, single_patch=level_zero_patches == 1)
            if case.startswith("gravity"):
                check_poisson(case, output, counters)
            if args.restart and case == "gravity3_coarsen" and "layout_changes=1" not in output.split():
                raise RuntimeError("Expected a gas-only layout change on restart")
            if inspect_distributed is not None:
                inspect_distributed(output, counters)
            if case == "rad_slab_counts" and args.localities == 2:
                expected = 4 if args.batch_cycles == 1 else 2
                if counters["transfer_buffers"] != expected:
                    raise RuntimeError(f"Expected {expected} transfers, got {counters}")
        current = diagnostics(output)
        setup = tuple(line for line in output.splitlines() if line.startswith(("problem=", "mode=mhd ")))
        if not parallel:
            serial_setup = setup
        elif setup != serial_setup:
            raise RuntimeError(f"Different dispatch in {case}: {serial_setup} vs {setup}")
        if mixed:
            count = next(o.split("=")[1] for o in options if o.startswith("--initial.particleCount="))
            if not any(line.startswith(f"particles={count} ") for line in current):
                raise RuntimeError(f"Missing mixed gravity diagnostics in {case}")
        if reference is None:
            reference = current
        elif reference != current:
            raise RuntimeError(f"Different work or diagnostics\n{reference}\n{current}")
        if radiation:
            profile = destination / (options[0].split("=")[1] + ".csv")
            if not profile.is_file():
                raise RuntimeError(f"Missing leaf profile {profile.name}")
            checkpoints.append({profile.name: profile})
            continue
        files = {f.name: f for f in destination.glob("*.chk.h5")}
        if not files:
            raise RuntimeError(f"No checkpoints written in {destination.name}\n{output[-2500:]}")
        checkpoints.append(files)

    serial, candidate = checkpoints
    if serial.keys() != candidate.keys():
        raise RuntimeError(f"Different checkpoint cycles {sorted(serial)} vs {sorted(candidate)}")
    if mixed:
        final = max(serial, key=lambda name: int(name.split(".")[-3]))
        left, right = (files[final].with_suffix("").with_suffix(".csv") for files in checkpoints)
        if not filecmp.cmp(left, right, shallow=False):
            raise RuntimeError(f"Different particle snapshots in {final}")
        if migrate:
            with left.open() as stream:
                bodies = list(csv.DictReader(stream))
            # The two drifts are ±0.085 in a unit box. Check both stable IDs and wrap direction.
            if ([p.get("id") for p in bodies] != ["0", "1"]
                    or any(float(p["mass"]) != 1.e-6 for p in bodies)
                    or not 0.07 < float(bodies[0].get("z", "nan")) < 0.08
                    or not 0.92 < float(bodies[1].get("z", "nan")) < 0.93):
                raise RuntimeError(f"Unexpected particle order or periodic drift in {final}")
    for name in sorted(serial):
        if radiation:
            if not filecmp.cmp(serial[name], candidate[name], shallow=False):
                raise RuntimeError(f"Different leaf profile in {name}")
            with serial[name].open() as stream:
                rows = csv.DictReader(stream)
                levels = set()
                cells = 0
                for row in rows:
                    levels.add(row["level"])
                    cells += 1
            work = dict(re.findall(r"(\w+)=(\w+)", next(line for line in reference
                                                            if line.startswith("amr "))))
            refined = case != "rad_slab_counts"
            if (int(work["patches"]) < 2 or int(work["cells"]) != cells
                    or (refined and int(work["finest_level"]) < 1)):
                raise RuntimeError(f"Inactive or incomplete radiation mesh in {name}")
            if work["stepping"] == "subcycle" and len(levels) < 2:
                raise RuntimeError(f"Expected mixed radiation levels in {name}")
            yield name, work["patches"], "+".join(sorted(levels)), 1, serial[name].stat().st_size
            continue
        result = run([args.compare, serial[name], candidate[name]], root)
        patches, levels, datasets, size = result.strip().split(",")
        if mixed and int(datasets) != 8:
            raise RuntimeError(f"Missing particles in {name}")
        if level_zero_patches is not None:
            if levels != "0" or int(patches) != level_zero_patches:
                raise RuntimeError(f"Expected {level_zero_patches} level-zero patches in {name}")
        elif int(patches) < 2 or "+" not in levels:
            raise RuntimeError(f"Expected mixed levels in {name}, got {patches} patches at {levels}")
        yield name, patches, levels, datasets, size


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("driver", type=Path, nargs="?")
    parser.add_argument("--compare", type=Path, help="path to compare_patch_fields next to driver by default")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--batch-cycles", type=int, default=0)
    parser.add_argument("--launcher", help="compare distributed against serial patches")
    parser.add_argument("--localities", type=int, default=2)
    parser.add_argument("--distributed-threads", type=int, default=1)
    parser.add_argument("--restart", action="store_true",
                        help="seed each checkpoint case on one worker and compare continuations")
    parser.add_argument("--skip-helmholtz", action="store_true")
    parser.add_argument("--list", action="store_true", help="show available cases and solver options")
    parser.add_argument("--case", action="append", help="run a single named case, repeatable")
    parser.add_argument("--shard", nargs=2, type=int, metavar=("INDEX", "COUNT"),
                        help="run one of COUNT round-robin groups after filtering (1-based)")
    parser.add_argument("--cold-stress", action="store_true",
                        help="use the original heavy-particle rejection test (can take hours)")
    args = parser.parse_args()
    matrix = {name: options for name, options in cases()
              if (not args.skip_helmholtz or not name.startswith("helmholtz"))
              and (not args.restart or not name.startswith("rad_"))}
    if args.case:
        missing = set(args.case) - matrix.keys()
        if missing:
            parser.error(f"unknown or unavailable cases {sorted(missing)}")
        matrix = {name: matrix[name] for name in args.case}
    if args.shard:
        index, count = args.shard
        if not 1 <= index <= count <= len(matrix):
            parser.error("expected 1 <= shard index <= count <= selected case count")
        matrix = {name: matrix[name] for name in list(matrix)[index - 1::count]}
    if args.list:
        for name, options in matrix.items():
            print(name, *options)
        return 0
    if not args.driver:
        parser.error("provide the octoII executable")
    args.driver = args.driver.resolve()
    args.compare = (args.compare or args.driver.with_name("compare_patch_fields")).resolve()
    for executable in (args.driver, args.compare):
        if not executable.is_file() or not os.access(executable, os.X_OK):
            parser.error(f"missing executable {executable}")
    if args.threads < 1 or args.distributed_threads < 1 or args.localities < 2:
        parser.error("expected positive thread counts and at least two distributed localities")

    os.environ.update(APEX_DISABLE="1", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["case", "comparison", "checkpoint", "patches", "levels", "datasets", "bytes"])
    mode = "distributed" if args.launcher else "parallel"
    if args.restart:
        mode += "_restart"
    failed = 0
    for name, options in matrix.items():
        try:
            with tempfile.TemporaryDirectory(prefix="octoII-") as directory:
                level_zero = UNIFORM_GRAVITY[name][0] if name in UNIFORM_GRAVITY else None
                for row in check(args, name, options, Path(directory), level_zero_patches=level_zero):
                    writer.writerow([name, mode, *row])
                    sys.stdout.flush()
        except (RuntimeError, ValueError, OSError) as error:
            print(f"{name} failed\n{error}", file=sys.stderr, flush=True)
            failed += 1
    print(f"{len(matrix) - failed}/{len(matrix)} {mode} cases passed", file=sys.stderr)
    return int(failed != 0)


if __name__ == "__main__":
    sys.exit(main())
