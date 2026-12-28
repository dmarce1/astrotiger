#!/usr/bin/env python3
"""Compare serial and two-owner CPU AMR.

python3 benchmark/check_amr_coverage.py build/octoII --check-catalog
python3 benchmark/check_amr_coverage.py build/octoII --launcher 'mpiexec -n 2' --first
python3 benchmark/check_amr_coverage.py build/octoII --launcher 'mpiexec -n 2' --reject

Build compare_patch_fields next to octoII or pass --compare. Omit --first
to exercise every available assignment, or repeat --case for named controls.
The separate noh_wall suite needs compare_amr_noh beside the driver. It
checks both layouts, migration and a two-to-one checkpoint restart.
For the gas tubes, noh_corner, radiation_hydro_3d or the full suite also pass --three
'mpiexec -n 3' for changed-count restarts. Build compare_amr_leblanc for
leblanc, compare_amr_tubes for the other tubes, compare_amr_corner for
noh_corner and inspect_amr_coupled and
check_amr_coupling for the coupled case beside the driver.
Configure both OCTOII_AMR_LAUNCHER and OCTOII_AMR_THREE_LAUNCHER.

The driver must implement --run.catalog. For pre-catalog binaries only, pass
--legacy explicitly. --first runs the four reference controls. Each JSON
record describes one variant. Aggregate halos alone cannot establish that
the remote face joins different levels.

Manifest entries give the driver family, root width and optional tagging
threshold. The 12-cell streaming front cuts across x on two owners. The
16-cell control in check_hpx_patches can split transversely with no halos.
The oblique waves need a wider grid and a threshold near the largest jump
to avoid tagging every block. Cosmology uses a fixed particle seed.
Gas-only gravity waves compare solver diagnostics and density errors without
writing thousands of Silo blocks. Use --gravity-checkpoints for full fields.
"""

import argparse
import csv
import json
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
import tempfile

import check_hpx_patches as patches
import check_mcfld_hpx as mc

MANIFEST = Path(__file__).with_name("amr_coverage.json")
# Base width, end time and checkpoint cycle for the synchronized air tubes.
TUBES = {"double_rarefaction": (196, .15, 413),
         "interacting_blasts": (200, .038, 1301),
         "shu_osher": (240, 1.8, 733)}
PULSES = ("gaussian_pulse", "gaussian_pulse_m1")
ROTOR = "mhd_rotor_3d"
DG_VOLUMES = ("gresho_3d", "kelvin_helmholtz_3d", ROTOR)


def options(problem, family, width, threshold=0.08):
    # Fix one synchronized step and a static hierarchy for the comparison.
    block = 4 if problem in ("sedov_3d", "cosmology_3d") else 2
    stop = ".0001" if problem == "cosmology_3d" else ".00001"
    interval = 4 if problem == ROTOR else 0
    result = [f"--run.problem={problem}", f"--grid.cellsPerAxis={width}",
              f"--run.finalTime={stop}", "--output.enabled=true", "--amr.levels=1",
              "--amr.subcycle=false", f"--amr.regridInterval={interval}",
              "--amr.layout=octree", f"--amr.blockSize={block}", f"--amr.threshold={threshold}"]
    if family != "rad":
        result += ["--hydro.integrator=rk", "--checkpoint.interval=1", "--output.interval=1"]
    if family == "mhd":
        result += ["--hydro.mhdCleaning=ct"]
    if problem == ROTOR:
        result += ["--grid.order=3", "--hydro.gamma=1.4", "--hydro.mhdSolver=hll"]
    if problem == "sedov_3d":
        result += ["--gravity.darkMatter=true", "--initial.particleCount=177",
                   "--initial.totalMass=0.03"]
    elif problem == "cosmology_3d":
        result += ["--run.mode=2lpt", "--grid.scale.initial=.02", "--grid.boxLength=100",
                   "--initial.particleCount=512", "--lpt.seed=12345678901", "--lpt.sigma8=.78"]
    return result


def unique(entries):
    result = {}
    for key, value in entries:
        if key in result:
            raise ValueError(f"duplicate assignment {key}")
        result[key] = value
    return result


def read_manifest():
    manifest = json.loads(MANIFEST.read_text(), object_pairs_hook=unique)
    cases, pilots = manifest["cases"], manifest["pilots"]
    dedicated = manifest["dedicated"]
    if (manifest["schema"] != 1 or len(cases) != 40 + len(PULSES) + len(DG_VOLUMES) or
            set(cases) & dedicated.keys() or
            (cases.keys() | dedicated.keys()) & pilots.keys()):
        raise ValueError("expected distinct baseline controls, dedicated suites and pilots")
    cases.update(dedicated)
    return cases, pilots


def check_catalog(catalog, cases, pilots):
    if catalog["schema"] != 1:
        raise ValueError("unknown catalog schema")
    rows = unique((entry["name"], entry) for entry in catalog["problems"])
    for name, entry in rows.items():
        if any(type(entry[key]) is not bool for key in ("available", "distributed_amr")):
            raise ValueError(f"non-boolean capability for {name}")
    candidates = {name for name, row in rows.items() if row["distributed_amr"]}
    missing = candidates - cases.keys()
    stale = {name for name in cases if name not in rows or
             (rows[name]["available"] and name not in candidates)}
    if missing or stale or not pilots.keys() <= rows.keys():
        raise ValueError(f"unassigned {sorted(missing)}, stale {sorted(stale)}, "
                         f"missing pilots {sorted(pilots.keys() - rows.keys())}")
    unavailable = {name for name in cases if not rows[name]["available"]}
    if ("cosmology_3d" in cases and
            "OCTOII_DISTRIBUTED_2LPT" not in catalog["build"]["features"]):
        unavailable.add("cosmology_3d")
    return unavailable


def fields(output, prefix):
    lines = [line for line in output.splitlines() if line.startswith(prefix)]
    if len(lines) != 1:
        raise ValueError(f"expected one {prefix} report")
    return unique(re.findall(r"(\w+)=(\S+)", lines[0]))


def inspect(problem, family, width, output, traffic):
    setup = fields(output, "problem=")
    mesh = fields(output, "amr dimensions=")
    dimensions = int(mesh["dimensions"])
    cells = int(mesh["cells"])
    expected = 3 if (problem.endswith("_3d") or family.startswith("gravity") or
                     family in ("rad", "fld")) else 2
    if problem == "radiation_front" or problem in PULSES:
        expected = 1
    stop = .01 if family == "fld" else .0001 if problem == "cosmology_3d" else .00001
    if (dimensions != expected or setup["problem"] != problem or int(setup["width"]) != width or
            float(setup["final_time"]) != stop or
            setup["integrator"] != ("backward_euler" if family == "fld" else "rk")):
        raise ValueError(f"wrong driver or method {setup}")
    if (mesh["layout"] != "octree" or mesh["stepping"] != "synchronized" or
            int(mesh["finest_level"]) != 1 or int(mesh["patches"]) < 2 or
            not width**dimensions < cells < (2 * width)**dimensions or
            int(mesh["fine_steps"]) != 1 or int(mesh["cell_updates"]) != cells):
        raise ValueError(f"expected one step on mixed levels {mesh}")
    if traffic["localities"] != 2 or min(traffic["transfer_buffers"], traffic["transfer_bytes"]) <= 0:
        raise ValueError("missing two-owner transfers")
    if problem in DG_VOLUMES and setup["order"] != "3":
        raise ValueError(f"expected third-order AMR for {problem}")
    if problem in PULSES:
        if setup["order"] != "1" or fields(output, "steps=")["steps"] != "1":
            raise ValueError("expected one Gaussian FV1 step")
        # The two owners exchange at least one (F,E) pair in each direction.
        if (traffic["halo_buffers"] < 2 or traffic["halo_bytes"] < 2 * 2 * 8 or
                traffic["transfer_buffers"] < 2):
            raise ValueError("incomplete Gaussian owner exchange")
    if family == "mhd":
        # Synchronized RK counts remote interiors once per stage.
        mode = fields(output, "mode=mhd ")
        if problem == ROTOR:
            if mode["solver"] != "hll" or float(mode["gamma"]) != 1.4:
                raise ValueError("expected HLL with gamma=1.4 for the 3D rotor")
            state = fields(output, "steps=")
            if (state["steps"] != "1" or
                    any(not 0 < float(state[k]) < math.inf for k in ("min_rho", "min_p")) or
                    any(not 0 <= float(state[k]) < 2.e-12 for k in ("divB_modal_max", "Bn_jump_max"))):
                raise ValueError(f"invalid rotor state or CT constraints {state}")
            traffic["remote_cells_per_stage"] = traffic["remote_cells"] // 3
        if mode["cleaning"] != "ct":
            raise ValueError("missing constrained transport")
        stages = int(setup["order"])
        if (int(mesh["coarse_fine_faces"]) <= 0 or stages not in (2, 3) or
                not 0 < traffic["remote_cells"] < stages * cells or traffic["remote_cells"] % stages):
            raise ValueError("missing remote magnetic work or coarse/fine faces")
    else:
        if min(traffic["halo_bytes"], traffic["halo_buffers"]) <= 0:
            raise ValueError("missing two-owner halos")
        if family.startswith(("gravity", "euler")):
            owned = int(fields(output, "resident_gas_cells=")["console_owned_gas_cells"])
            if not 0 < owned < cells:
                raise ValueError("expected gas cells on both owners")
            traffic["console_owned_gas_cells"] = owned
            if family == "gravity3_dm":
                particles = fields(output, "resident_particles=")
                count = 512 if problem == "cosmology_3d" else 177
                if (int(particles["resident_particles"]) != count or
                        not 0 < int(particles["console_owned_particles"]) < count):
                    raise ValueError("expected particles on both owners")
                traffic["console_owned_particles"] = int(particles["console_owned_particles"])
                if problem == "cosmology_3d":
                    if not re.search(r"\bdistributed_2lpt=1\b", output):
                        raise ValueError("missing distributed initial conditions")
                    initial = fields(output, "lpt_local_particles=")
                    for key in ("lpt_remote_particles", "lpt_remote_cells", "lpt_deposit_bytes",
                                "lpt_deposit_packets"):
                        traffic[key] = int(initial[key])
                        if traffic[key] <= 0:
                            raise ValueError(f"missing 2LPT work {key}")
    return {"mesh": mesh, "traffic": traffic, "setup": setup}


def patch_control(args, root, problem, family, width, *threshold):
    report = {}

    def capture(output, counters):
        report.update(inspect(problem, family, width, output, counters))

    case = f"{family}_{problem}"
    flags = options(problem, family, width, *threshold)
    if family == "gravity3" and not args.gravity_checkpoints:
        flags = [f for f in flags if not f.startswith(("--output.", "--checkpoint."))]
        flags.append("--output.enabled=false")
        serial = patches.run([*patches.command(args, False), *flags], root)
        output = patches.run([*patches.command(args, True), *flags], root)
        diagnostics = patches.diagnostics(output)
        if (diagnostics != patches.diagnostics(serial) or
                fields(output, "problem=") != fields(serial, "problem=")):
            raise ValueError("different gravity wave, work or solver diagnostics")
        if not 0 <= float(fields(output, "density_l1=")["density_l1"]) < math.inf:
            raise ValueError("invalid density error")
        counters = patches.traffic(output, 2, case)
        patches.check_poisson(case, output, counters)
        patches.gas_residency(case, output, False, writing=False)
        capture(output, counters)
        return dict(report, comparison="exact diagnostics", diagnostics=diagnostics)
    rows = list(patches.check(args, case, flags, root, inspect_distributed=capture))
    if not report or len(rows) != 1 or rows[0][2] != "0+1" or rows[0][1] != report["mesh"]["patches"]:
        raise ValueError(f"expected complete, mixed-level output {rows}")
    return dict(report, comparison="exact", outputs=rows)


def compare_fld(args, root, problem, width, threshold):
    # Reuse the multigrid tolerances from tests/check_fld_hpx.py.
    flags = [f"--run.problem={problem}", f"--grid.cellsPerAxis={width}", "--run.finalTime=.01",
             "--output.enabled=true", "--amr.layout=octree", "--amr.blockSize=2",
             "--amr.levels=1", f"--amr.threshold={threshold}", "--amr.subcycle=false",
             "--amr.regridInterval=0"]
    reference = None
    for distributed in (False, True):
        directory = root / ("candidate" if distributed else "serial")
        directory.mkdir()
        output = patches.run([*patches.command(args, distributed), *flags], directory)
        summary = fields(output, "radiation_groups=")
        mesh = fields(output, "amr dimensions=")
        if not (int(summary["steps"]) == 1 and int(summary["mg_cycles"]) > 0 and
                0 <= float(summary["residual"]) <= 1.e-11 and
                0 <= float(summary["energy_error"]) <= 1.e-10):
            raise ValueError(f"invalid FLD solve {summary}")
        cells = {}
        with (directory / f"{problem}.csv").open() as stream:
            for row in csv.DictReader(stream):
                key = tuple(row[k] for k in ("x", "y", "z", "level", "dx"))
                state = tuple(float(row[k]) for k in ("E_g0", "gas_energy", "E"))
                if key in cells or not all(math.isfinite(x) and x >= 0 for x in state):
                    raise ValueError(f"invalid FLD cell {row}")
                cells[key] = state
        if len(cells) != int(mesh["cells"]) or {key[3] for key in cells} != {"0", "1"}:
            raise ValueError("missing mixed FLD leaves")
        if not distributed:
            reference = cells
            serial_mesh = mesh
    if serial_mesh != mesh or reference.keys() != cells.keys():
        raise ValueError("different FLD geometry")
    worst = 0.
    for key, values in reference.items():
        for a, b in zip(values, cells[key]):
            if not math.isclose(a, b, rel_tol=5.e-10, abs_tol=1.e-16):
                raise ValueError(f"FLD mismatch at {key}")
            worst = max(worst, abs(a - b))
    report = inspect(problem, "fld", width, output, patches.traffic(output, 2, problem))
    return dict(report, comparison="rtol 5e-10 atol 1e-16", max_abs=worst)


def compare_mc(args, root, problem, width):
    # Preserve the existing IMC control's native, seeded MCFLD octree.
    case = mc.CASES["imc_periodic"]
    flags = [f"--run.problem={problem}", f"--run.mode={case.mode}", f"--grid.cellsPerAxis={width}",
             f"--grid.boxLength={mc.LENGTH}", "--run.finalTime=.04", "--output.enabled=true",
             "--amr.layout=octree", "--amr.levels=1", "--amr.subcycle=false",
             "--amr.regridInterval=0", "--amr.threshold=.08", "--amr.partition=domain",
             "--mcfld.transport=imc", "--mcfld.hydro=false", "--mcfld.packetsPerCell=4",
             "--mcfld.seed=42", "--mcfld.boundary=periodic"]
    for distributed in (False, True):
        directory = root / ("candidate" if distributed else "serial")
        stats = mc.run([*patches.command(args, distributed), *flags], directory, False)
        rows = mc.profile(directory, stats, case)
        mc.verify(stats, rows, case, 2 if distributed else 1, False)
        if {level for level, _ in rows} != {0, 1}:
            raise ValueError("missing mixed MCFLD leaves")
        if not distributed:
            serial, reference = stats, rows
    if rows.keys() != reference.keys() or any(stats[k] != serial[k] for k in mc.COUNTERS):
        raise ValueError("MCFLD geometry or work changed")
    for key in mc.BUDGET:
        mc.close(key, stats[key], serial[key])
    worst = 0.
    for cell, row in reference.items():
        for key in (*mc.FIELDS, "diffusion_fraction"):
            mc.close(key, rows[cell][key], row[key])
            worst = max(worst, abs(rows[cell][key] - row[key]))
    return dict(summary=stats, levels=[0, 1], comparison="rtol 3e-10 atol 1e-13", max_abs=worst)


def noh_report(output, order, problem="noh_wall"):
    data = fields(output, f"case={problem} ")
    if (data["sites"] != "2" or data["order"] != str(order) or data["amr"] != "1" or
            float(data["t"]) != .6 or any(int(data[key]) <= 0 for key in (
                "remote_cf_faces", "stage_bytes", "stage_packets", "updates", "regrids",
                "refined", "coarsened", "migrated"))):
        raise ValueError(f"incomplete distributed {problem} evolution {data}")
    return data


def compare_noh(args, root):
    # The dedicated comparator verifies the shock and mixed mesh, wall/inlet
    # budgets, step history and bitwise FV state, including after restart.
    suite = Path(__file__).resolve().parents[1] / "tests" / "check_amr_noh.py"
    work = root / "noh"
    output = patches.run([sys.executable, "-B", suite, args.driver,
                          args.driver.with_name("compare_amr_noh"), "--launcher", args.launcher,
                          "--work", work], root)
    reports = {}
    for layout, order in (("patch", 1), ("octree", 2)):
        if f"PASS order={order} layout={layout} bitwise matches=2 " not in output:
            raise ValueError(f"missing {layout} restart comparison")
        reports[layout] = noh_report((work / layout / "two" / "run.log").read_text(), order)
    return dict(comparison="exact fields and restart", layouts=reports)


def corner_report(output, log, layout, order, width, cycle):
    # The comparator reconstructs the remote coarse/fine cut at the saved
    # cycle and compares both changed-count restarts with the serial run.
    saved = fields(output, f"PASS order={order} ")
    live = noh_report(log, order, "noh_corner")
    if (saved["layout"] != layout or saved["bitwise"] != "3" or
            int(saved["cycle"]) != cycle or not 0 < float(saved["t"]) < .6 or
            int(saved["remote_cf"]) <= 0 or not 0 < int(saved["migrated"]) <= int(live["migrated"]) or
            int(live["nx"]) != width or int(live["steps"]) <= cycle):
        raise ValueError(f"incomplete {layout} Noh corner restart {saved}")
    return dict(evolution=live, checkpoint=saved)


def compare_corner(args, root):
    suite = Path(__file__).resolve().parents[1] / "tests" / "check_amr_corner_evolution.py"
    work = root / "corner"
    output = patches.run([sys.executable, "-B", suite, args.driver,
                          args.driver.with_name("compare_amr_corner"), "--launcher", args.launcher,
                          "--three", args.three, "--work", work], root)
    reports = {}
    for layout, order, width, cycle in (("patch", 1, 128, 413), ("octree", 2, 32, 137)):
        log = (work / layout / "two" / "run.log").read_text()
        reports[layout] = corner_report(output, log, layout, order, width, cycle)
    return dict(comparison="exact fields and history", restarts=[1, 3], layouts=reports)


def tube_report(problem, output, logs, layout, order):
    # The dedicated comparators check mesh, fields, history and signed fluxes
    # in the checkpoint data. Also require evidence of work on each owner.
    width, end, split = (240, 6, 823) if problem == "leblanc" else TUBES[problem]
    saved = fields(output, f"PASS order={order} ")
    if (saved["layout"] != layout or saved["bitwise"] != "3" or
            not 0 < float(saved["checkpoint_time"]) < end or
            not 0 <= float(saved["conservation"]) < 5.e-12):
        raise ValueError(f"incomplete {layout} {problem} checkpoint comparison {saved}")

    history = ("steps", "updates", "regrids", "refined", "coarsened")
    remote = ("remote_cf_faces", "stage_bytes", "stage_packets")
    # The symmetric fan can have a fixed two-way cut. After the split,
    # three owners exchange same-level faces even when no level cut remains.
    stationary = problem == "double_rarefaction" and layout == "octree"
    rows = {}
    for run, sites in (("one", 1), ("two", 2), ("two_to_one", 1), ("two_to_three", 3)):
        row = fields(logs[run], f"case={problem} ")
        rows[run] = row
        required = remote[1:] if stationary and sites == 3 else remote
        if (row["amr"] != "1" or int(row["order"]) != order or int(row["sites"]) != sites or
                int(row["nx"]) != width or float(row["t"]) != end or int(row["steps"]) <= split or
                any(int(row[k]) <= 0 or row[k] != rows["one"][k] for k in history) or
                int(row["remote_cf_faces"]) < 0 or
                any((int(row[k]) <= 0 if sites > 1 else int(row[k]) != 0) for k in required)):
            raise ValueError(f"incomplete {layout} {problem} evolution in {run}")
        if problem in TUBES:
            if (any(not abs(float(row[k + "_error"])) < 5.e-12 for k in ("mass", "energy", "momentum")) or
                    any(not 0 < float(row[k]) < math.inf for k in ("rho_min", "p_min", "peak_field_bytes")) or
                    (int(row["peak_ghost_cells"]) > 0) != (sites > 1)):
                raise ValueError(f"invalid {layout} {problem} budget or work in {run}")
            continue

        # Reconstruct the signed change from both outflow boundaries. The
        # initial states occupy lengths 3 and 6 in the nine-unit tube.
        for key, initial in (("mass", 3.006), ("energy", .3000000006), ("momentum", 0.)):
            change = float(row["left_" + key]) - float(row["right_" + key])
            if (not abs(float(row[key]) - initial - change) < 5.e-12 or
                    not abs(float(row[key + "_error"])) < 5.e-12):
                raise ValueError(f"invalid {layout} LeBlanc {key} budget in {run}")

    # The single-site restart keeps the saved migration count. Resuming
    # on three sites must move additional cells after the checkpoint.
    migrated = int(rows["two_to_one"]["migrated"])
    full = int(rows["two"]["migrated"])
    if (int(rows["one"]["migrated"]) != 0 or not 0 <= migrated <= full or
            (not stationary and full == 0) or (problem == "leblanc" and migrated == 0) or
            int(rows["two_to_three"]["migrated"]) <= migrated):
        raise ValueError(f"missing {layout} {problem} migration")
    return dict(evolution=rows["two"], checkpoint=saved, saved_migrations=migrated,
                three={key: rows["two_to_three"][key] for key in (*remote, "migrated")})


def compare_tube(args, root, problem):
    air = problem in TUBES
    target = "tubes" if air else "leblanc"
    suite = Path(__file__).resolve().parents[1] / "tests" / f"check_amr_{target}.py"
    work = root / problem
    select = ["--case", problem] if air else []
    output = patches.run([sys.executable, "-B", suite, args.driver,
                          args.driver.with_name(f"compare_amr_{target}"), *select, "--launcher", args.launcher,
                          "--three", args.three, "--work", work], root)
    for name in ("wrong_order", "wrong_problem" if air else "invalid_last_cell"):
        if fields(output, f"PASS rejected={name} ")["sites"] != "2":
            raise ValueError(f"missing distributed {problem} rejection for {name}")
    reports = {}
    for layout, order in (("patch", 1), ("octree", 2)):
        logs = {run: (work / layout / run / "run.log").read_text()
                for run in ("one", "two", "two_to_one", "two_to_three")}
        reports[layout] = tube_report(problem, output, logs, layout, order)
    return dict(comparison="exact fields, history and boundary fluxes", restarts=[1, 3], layouts=reports)


def coupled_report(output):
    records = [json.loads(line, object_pairs_hook=unique) for line in output.splitlines()
               if line.startswith("{")]
    complete = unique((row["case"], row) for row in records if "passed" in row)
    work = unique((row["case"], row["traffic"]) for row in records if row.get("run") == "two")
    expected = {"gas", "light", "both"}
    if set(complete) != expected or set(work) != expected:
        raise ValueError("incomplete gas and radiation coverage")
    for name, row in complete.items():
        if (row["passed"] is not True or row["restarts"] != [1, 3] or
                row["rejection"] != "clight_rsla"):
            raise ValueError(f"missing coupled restart or rejection for {name}")
    return dict(comparison="exact native fields and full resident trajectory",
                restarts=[1, 3], traffic=work)


def compare_coupled(args, root):
    suite = Path(__file__).resolve().parents[1] / "tests" / "check_amr_coupled.py"
    output = patches.run([sys.executable, "-B", suite, args.driver, "--compare", args.compare,
                          "--source", args.driver.with_name("check_amr_coupling"),
                          "--inspect", args.driver.with_name("inspect_amr_coupled"),
                          "--launcher", args.launcher, "--three", args.three,
                          "--work", root / "coupled"], root)
    return coupled_report(output)


def rejection(args, root, name, distributed, reason=""):
    command = patches.command(args, distributed)
    if not distributed:
        command.append("--amr.distributed=true")
    width = 64 if name in PULSES or name == "leblanc" else 8
    command.extend([f"--run.problem={name}", "--amr.levels=1", "--output.enabled=false",
                    f"--grid.cellsPerAxis={width}", "--run.finalTime=.00001"])
    message = "Distributed AMR requires a patch problem and at least two HPX localities"
    if name in ("noh_wall", "noh_corner", "leblanc", *TUBES):
        command.append("--amr.subcycle=true")
        if name in TUBES:
            command.append("--hydro.gamma=1.4")
        message = f"{name} AMR requires --amr.subcycle=false"
    elif name in PULSES:
        command.extend(["--amr.layout=octree", "--amr.blockSize=2", "--grid.order=3"])
        message = f"{name} AMR requires grid.order=1"
    elif name == ROTOR:
        command.extend(["--amr.layout=octree", "--amr.blockSize=2", "--hydro.gamma=1.4",
                        "--hydro.integrator=rk", "--hydro.mhdCleaning=ct", "--amr.regridInterval=4",
                        "--grid.order=1" if reason == "order-1" else "--grid.order=3",
                        "--hydro.mhdSolver=hlld" if reason == "hlld" else "--hydro.mhdSolver=hll",
                        "--amr.subcycle=true" if reason == "subcycled" else "--amr.subcycle=false"])
        required = {"hlld": "--hydro.mhdSolver=hll", "subcycled": "--amr.subcycle=false",
                    "order-1": "grid.order=3"}
        message = f"{name} AMR requires {required[reason]}"
    elif name in DG_VOLUMES:
        command.extend(["--amr.layout=octree", "--amr.blockSize=2", "--grid.order=1"])
        message = f"{name} AMR requires grid.order=3"
    elif name == "radiation_hydro_3d":
        command.append("--grid.order=2")
        message = "Coupled AMR requires grid.order=3"
    result = subprocess.run(command, cwd=root, text=True, errors="replace",
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if (result.returncode != 1 or message not in result.stdout or
            re.search(r"^(?:problem|steps|localities)=", result.stdout, re.MULTILINE)):
        raise RuntimeError(f"expected pre-dispatch rejection for {name}\n{result.stdout[-1200:]}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--compare", type=Path)
    parser.add_argument("--launcher")
    parser.add_argument("--three", help="three-locality HPX launcher for changed-count restarts")
    parser.add_argument("--legacy", action="store_true", help="pre-catalog binaries only")
    parser.add_argument("--gravity-checkpoints", action="store_true",
                        help="also write and compare checkpoints for gas-only gravity waves")
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument("--check-catalog", action="store_true")
    selection.add_argument("--first", action="store_true")
    selection.add_argument("--reject", action="store_true",
                           help="check unsupported locality counts, subcycling, orders and gated routes")
    selection.add_argument("--case", action="append")
    parser.set_defaults(threads=1, distributed_threads=1, batch_cycles=0, localities=2, restart=False)
    args = parser.parse_args()
    args.driver = args.driver.resolve()
    args.compare = (args.compare or args.driver.with_name("compare_patch_fields")).resolve()
    os.environ.update(APEX_DISABLE="1", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                      OCTOII_CUDA="0", CUDA_VISIBLE_DEVICES="")
    cases, pilots = read_manifest()
    unavailable = set()
    if args.legacy:
        if args.check_catalog:
            parser.error("--check-catalog requires a compiled catalog")
        print("Pre-catalog driver, dispatch coverage unverified", file=sys.stderr)
    else:
        with tempfile.TemporaryDirectory() as root:
            data = patches.run([args.driver, "--hpx:threads=1", "--hpx:use-process-mask",
                                "--run.catalog"], root)
        catalog = json.loads(data, object_pairs_hook=unique)
        unavailable = check_catalog(catalog, cases, pilots)
        print(json.dumps(dict(build=catalog["build"], assigned=len(cases),
                              unavailable=sorted(unavailable), expected_limitations=pilots)))
        if args.check_catalog:
            return 0
    if not args.launcher or not shlex.split(args.launcher):
        parser.error("a two-locality HPX --launcher is required")
    if args.reject:
        rejected = ["one-site sod"]
        with tempfile.TemporaryDirectory(prefix="octoII-reject-") as root:
            rejection(args, root, "sod", False)
            for reason, names in (("subcycled", ("noh_wall", "noh_corner", "leblanc", *TUBES, ROTOR)),
                                  ("hlld", (ROTOR,)),
                                  ("order-3", PULSES), ("order-1", DG_VOLUMES),
                                  ("order-2", ("radiation_hydro_3d",)), ("", pilots)):
                for name in names:
                    rejection(args, root, name, True, reason)
                    rejected.append(f"{reason} {name}".strip())
        print(json.dumps(dict(rejected=rejected)))
        return 0
    names = args.case or (list(cases)[:4] if args.first else list(cases))
    if len(set(names)) != len(names) or set(names) - cases.keys():
        parser.error("unknown or repeated control")
    if not (args.three and shlex.split(args.three)):
        for name in names:
            if cases[name][0] in ("corner", "leblanc", "tube", "coupled"):
                parser.error(f"{name} also needs a three-locality HPX --three launcher")
    failed = passed = 0
    for name in names:
        family, *params = cases[name]
        if name in unavailable:
            print(json.dumps(dict(problem=name, result="unavailable")), flush=True)
            continue
        try:
            with tempfile.TemporaryDirectory(prefix="octoII-amr-") as root:
                if family == "noh":
                    report = compare_noh(args, Path(root))
                elif family == "corner":
                    report = compare_corner(args, Path(root))
                elif family in ("leblanc", "tube"):
                    report = compare_tube(args, Path(root), name)
                elif family == "coupled":
                    report = compare_coupled(args, Path(root))
                elif family == "mcfld":
                    report = compare_mc(args, Path(root), name, *params)
                elif family == "fld":
                    report = compare_fld(args, Path(root), name, *params)
                else:
                    report = patch_control(args, Path(root), name, family, *params)
            print(json.dumps(dict(problem=name, result="matched", **report)), flush=True)
            passed += 1
        except (ValueError, OSError, RuntimeError, AssertionError, KeyError) as error:
            print(json.dumps(dict(problem=name, result="failed", reason=str(error))), flush=True)
            failed += 1
    print(f"{passed}/{len(names)} matched, {failed} failed, {len(names)-passed-failed} unavailable",
          file=sys.stderr)
    return int(bool(failed or ((args.case or args.first) and passed != len(names)) or not passed))


if __name__ == "__main__":
    sys.exit(main())
