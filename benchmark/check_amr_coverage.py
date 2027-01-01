#!/usr/bin/env python3
"""Compare serial and two-owner CPU AMR.

python3 benchmark/check_amr_coverage.py build/octoII --check-catalog
python3 benchmark/check_amr_coverage.py build/octoII --launcher 'mpiexec -n 2' --first
python3 benchmark/check_amr_coverage.py build/octoII --launcher 'mpiexec -n 2' --reject

Build compare_patch_fields next to octoII or pass --compare. Omit --first
to exercise every available assignment, or repeat --case for named controls.
The separate noh_wall suite needs compare_amr_noh beside the driver. It
checks both layouts, migration and a two-to-one checkpoint restart.
For 1D acoustic waves, gas tubes, noh_corner, radiation_hydro_3d or the full suite pass --three
'mpiexec -n 3' for changed-count restarts. Build compare_amr_leblanc for
leblanc, compare_amr_tubes for the other tubes, compare_amr_acoustic for
1D sound waves, compare_amr_corner for noh_corner and inspect_amr_coupled and
check_amr_coupling for the coupled case beside the driver.
Configure both OCTOII_AMR_LAUNCHER and OCTOII_AMR_THREE_LAUNCHER.

The driver must implement --run.catalog. For pre-catalog binaries only, pass
--legacy explicitly. --first runs the four reference controls. Each JSON
record describes one variant. Aggregate halos alone cannot establish that
the remote face joins different levels.

Manifest entries give the driver family, root width and optional tagging
threshold. Only degree 1 of radiation_pN, gaussian_pulse_pN and gaussian_pulse_3d_pN
has an AMR assignment. The 12-cell streaming front cuts across x on two owners. The
16-cell control in check_hpx_patches can split transversely with no halos.
The oblique waves need a wider grid and a threshold near the largest jump
to avoid tagging every block. Cosmology uses a fixed particle seed.
Gas-only gravity waves compare solver diagnostics and density errors without
writing thousands of Silo blocks. Use --gravity-checkpoints for full fields.
"""

import argparse
import contextlib
import csv
import filecmp
import hashlib
import importlib.util
import itertools
import json
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools import physical_constants as pc

import check_hpx_patches as patches
import check_mcfld_hpx as mc

MANIFEST = Path(__file__).with_name("amr_coverage.json")
# Base width, end time and checkpoint cycle for the synchronized air tubes.
TUBES = {"double_rarefaction": (196, .15, 413),
         "interacting_blasts": (200, .038, 1301),
         "shu_osher": (240, 1.8, 733)}
ACOUSTIC = ("acoustic_left", "acoustic_right", "acoustic_standing")
VOLUME_TUBES = {"double_rarefaction_3d": [(1, 2)], "shu_osher_3d": [(1, 10)],
                "interacting_blasts_3d": [(1, 10), (9, 10)], "leblanc_3d": [(1, 3)],
                "noh_wall_3d": [(0, 1)]}
MHD_LINES = ("brio_wu", "ryu_jones_2a")
PERIODIC_MHD = ("orszag_tang_3d", "mhd_blast_3d", "mhd_blast_axis_3d", "current_sheet_3d",)
MHD_TUBES = (*MHD_LINES, *(name + "_3d" for name in MHD_LINES), *PERIODIC_MHD)
RT = ("rayleigh_taylor", "rayleigh_taylor_3d")
MACH = ("double_mach", "double_mach_3d")
DISK = ("keplerian_disk", "keplerian_disk_3d")
PHYSICAL = (*DISK, "implosion", "implosion_3d", "noh", "noh_3d", *RT, *MACH)
GRAY_VOLUME = tuple(f"radiation_3d_m{degree}" for degree in range(1, 4))
SOURCE_VOLUME = tuple(f"su_olson_3d_m{degree}" for degree in range(1, 4))
WALL_VOLUME = SOURCE_VOLUME + tuple(f"marshak_3d_m{degree}" for degree in range(1, 4))
SPHERE_VOLUME = tuple(f"emitting_sphere_3d_m{n}" for n in (1, 2, 3, 4))
EQUILIBRIUM_VOLUME = tuple(f"equilibrium_sphere_3d_m{n}" for n in (1, 2, 3))
LINE_VOLUME = tuple(f"line_source_3d_m{n}" for n in (1, 2, 3))
POINT_VOLUME = tuple(f"point_source_3d_m{n}" for n in (1, 2, 3, 4))
OPTICAL_VOLUME = POINT_VOLUME + LINE_VOLUME
VOLUME_OPTICS = tuple(f"{name}_3d_m{degree}" for name, limit in
                      (("crossing_beams", 4), ("single_shadow", 3), ("double_shadow", 4))
                      for degree in range(1, limit + 1))
PLANE_OPTICS = tuple(f"{name}_m{degree}" for name in
                     ("line_source", "crossing_beams", "single_shadow", "double_shadow") for degree in range(1, 5))
BOUNDARY_GAS = ("pressure_tube", "subcritical_shock", "supercritical_shock")
BOUNDARY_VOLUME = tuple(f"{name}_3d_m{degree}" for name in BOUNDARY_GAS for degree in (1, 2, 3))
HYDRO_VOLUME = BOUNDARY_VOLUME + tuple(f"{name}_3d_m{degree}" for name in ("advected_pulse", "radiative_acoustic")
                     for degree in (1, 2, 3))
THERMAL_VOLUME = tuple(f"ensman_{mode}_3d_m{degree}" for mode in ("heating", "cooling") for degree in (1, 2, 3))
SHELL_VOLUME = tuple(f"{name}_3d_m{n}" for name in ("dusty_shell", "radiating_blast") for n in (1, 2, 3))
VOLUME_MOMENTS = SHELL_VOLUME + THERMAL_VOLUME + HYDRO_VOLUME + OPTICAL_VOLUME + EQUILIBRIUM_VOLUME + SPHERE_VOLUME + GRAY_VOLUME + WALL_VOLUME + tuple(f"{profile}_3d_m{degree}" for profile in ("radiation_front", "gaussian_pulse")
                       for degree in (1, 2, 3))
SLAB_P1 = "gaussian_pulse_p1"
CUBE_P1 = "gaussian_pulse_3d_p1"
EXCHANGE_P1 = "radiation_p1"
P1_FAMILIES = {"radiation_pN": EXCHANGE_P1, "gaussian_pulse_pN": SLAB_P1, "gaussian_pulse_3d_pN": CUBE_P1}
AXIAL = {"gaussian_pulse_m2": 2, "gaussian_pulse_m3": 3, "gaussian_pulse_m4": 4}
GRAY_SLAB = {f"radiation_m{degree}": degree for degree in range(1, 5)}
MARSHAK = {"marshak": 1, "marshak_m2": 2, "marshak_m3": 3, "marshak_m4": 4}
SU_OLSON = {f"su_olson_m{n}": n for n in (1, 2, 3)}
RADIAL = {f"emitting_sphere_m{n}": n for n in (1, 2, 3)}
EQUILIBRIUM = {f"equilibrium_sphere_m{n}": n for n in (1, 2, 3)}
ENSMAN = {f"ensman_{mode}_m{n}": n for mode in ("heating", "cooling") for n in (1, 2, 3)}
WALL_SLAB = {**MARSHAK, **SU_OLSON, **RADIAL, **EQUILIBRIUM, **ENSMAN}
PULSE_SLAB = {f"advected_pulse_m{n}": n for n in (1, 2, 3)}
WAVE_SLAB = {f"radiative_acoustic_m{n}": n for n in (1, 2, 3)}
DUST_SLAB = {f"dusty_shell_m{n}": n for n in (1, 2, 3)}
BLAST_SLAB = {f"radiating_blast_m{n}": n for n in (1, 2, 3)}
BOUNDARY_SLAB = {f"{name}_m{n}": n for name in BOUNDARY_GAS for n in (1, 2, 3)}
SLAB_MOMENTS = {EXCHANGE_P1: 1, SLAB_P1: 1, **BOUNDARY_SLAB, **DUST_SLAB, **BLAST_SLAB, **PULSE_SLAB, **WAVE_SLAB, **AXIAL, **GRAY_SLAB, **WALL_SLAB}
PULSES = ("gaussian_pulse", "gaussian_pulse_m1", *AXIAL, *P1_FAMILIES.values())
STATIONARY = ("gaussian_pulse_p0", "gaussian_pulse_m0", "radiation_p0", "radiation_m0")
CUBES = ("gaussian_pulse_3d_p0", "gaussian_pulse_3d_m0", "radiation_3d_p0", "radiation_3d_m0")
MONOPOLES = STATIONARY + CUBES
ROTOR = "mhd_rotor_3d"
AIR = ("advected_square", "advected_square_slow", "isentropic_vortex")
ADVECTED = (*AIR, *(name + "_3d" for name in AIR))
DG_VOLUMES = ("gresho_3d", "kelvin_helmholtz_3d", ROTOR, *(name + "_3d" for name in ACOUSTIC))


STATIC_GRAVITY = ("gravity", "binary_potential", "gravity_prism", "maclaurin_spheroid")
MANUFACTURED = ("mms_hydro", "mms_radiation", "mms_coupled")
BENCHMARKS = (*STATIC_GRAVITY, "dark_matter", *MANUFACTURED, "nuclear_burn")


def benchmark_options(name, width, threshold):
    order = 1 if name in MANUFACTURED or name == "nuclear_burn" else 2
    flags = [f"--run.problem={name}", f"--grid.cellsPerAxis={width}", f"--grid.order={order}",
             "--amr.layout=octree", "--amr.levels=1", "--amr.ratio=2", "--amr.partition=level",
             "--amr.blockSize=4", "--amr.subcycle=false", "--amr.regridInterval=0",
             f"--amr.threshold={threshold}", "--output.enabled=true"]
    if name in STATIC_GRAVITY:
        return flags + ["--run.mode=multipole", "--gravity.multipoleDegree=8"]
    if name == "dark_matter":
        return flags + ["--run.mode=boosted_wave", "--initial.particleCount=216", "--initial.totalMass=.01",
                        "--output.interval=1", "--run.finalTime=.24"]
    if name == "nuclear_burn":
        return flags + ["--burn.density=1e7", "--burn.temperature=1e9", "--burn.fuel=He-4",
                        "--run.finalTime=1e-8"]
    return flags + ["--run.finalTime=.04"]


def options(problem, family, width, threshold=0.08):
    if family == "benchmark":
        return benchmark_options(problem, width, threshold)
    if family == "diffusion":
        return [f"--run.problem={problem}", f"--grid.cellsPerAxis={width}", "--grid.order=3",
                "--run.finalTime=.003", "--output.enabled=true", "--radiation.clightRsla=1",
                "--amr.layout=patch", "--amr.partition=morton", "--amr.levels=1",
                "--amr.subcycle=false", "--amr.regridInterval=0", f"--amr.threshold={threshold}"]
    # Fix one synchronized step and a static hierarchy for the comparison.
    block = 4 if problem in ("sedov_3d", "cosmology_3d", "double_mach", EXCHANGE_P1, SLAB_P1, *AXIAL, *WALL_SLAB, *PULSE_SLAB, *WAVE_SLAB, *BOUNDARY_SLAB, *DUST_SLAB, *BLAST_SLAB, *MHD_LINES) else 2
    stop = ".0001" if problem == "cosmology_3d" else ".00001"
    if problem in MONOPOLES:
        stop = ".001"
    if problem in SLAB_MOMENTS:
        stop = "10.25" if problem in SU_OLSON else ".19" if problem in MARSHAK else ".014" if problem in GRAY_SLAB else ".012"
    if problem in RADIAL or problem in EQUILIBRIUM:
        stop = ".055"
    if problem in ENSMAN:
        stop = "200"
    if problem in VOLUME_OPTICS:
        stop = ".04"
    if problem in PLANE_OPTICS:
        # For W20 shadows the B2 Morton cut lies entirely on same-level
        # faces with two owners. B4 puts illuminated coarse/fine faces on it.
        if "_shadow_" in problem:
            block = 4
        stop = ".45" if problem.startswith("line_source") else ".4" if problem.startswith("crossing_beams") else ".5"
    if problem == EXCHANGE_P1:
        stop = ".047"
    if problem in DUST_SLAB:
        stop = "3.4e-7"
    if problem in BLAST_SLAB:
        stop = "4"
    if problem in PULSE_SLAB:
        stop = "4.5e-10"
    if problem in WAVE_SLAB:
        stop = ".013"
    if problem in BOUNDARY_SLAB:
        stop = "1.1e-10" if problem.startswith("pressure_tube") else ".09"
    if problem == CUBE_P1:
        stop = ".023"
    if problem in VOLUME_TUBES or problem in PHYSICAL:
        stop = ".0001" if problem == "interacting_blasts_3d" else ".001"
    if problem in RT:
        stop = ".01"
    if problem in MACH + DISK + MHD_TUBES:
        # The sheet can reach .02 in one CFL step at width 12.
        stop = ".1" if problem == "current_sheet_3d" else ".02"
    if problem in VOLUME_MOMENTS:
        stop = "11.125" if problem in SOURCE_VOLUME else ".25" if problem in WALL_VOLUME else ".06"
    if problem in SHELL_VOLUME:
        stop = "4e-6" if problem.startswith("dusty") else "100"
    if problem in THERMAL_VOLUME:
        stop = "250"
    if problem in SPHERE_VOLUME:
        stop = ".15"
    if problem in OPTICAL_VOLUME:
        stop = ".20"
    if problem in BOUNDARY_VOLUME:
        stop = "1.2e-10" if problem.startswith("pressure_tube") else ".06"
    elif problem in HYDRO_VOLUME:
        stop = "1e-9" if problem.startswith("advected") else ".026"
    interval = 4 if problem == ROTOR else 0
    result = [f"--run.problem={problem}", f"--grid.cellsPerAxis={width}",
              f"--run.finalTime={stop}", "--output.enabled=true", "--amr.levels=1",
              "--amr.subcycle=false", f"--amr.regridInterval={interval}",
              "--amr.layout=octree", f"--amr.blockSize={block}", f"--amr.threshold={threshold}"]
    if (problem == EXCHANGE_P1 or problem in BOUNDARY_SLAB or problem in BOUNDARY_VOLUME or
            problem in DUST_SLAB or problem in BLAST_SLAB or problem in THERMAL_VOLUME):
        result.append("--radiation.clightRsla=1")
    if problem in VOLUME_OPTICS:
        result += ["--grid.order=1", "--radiation.clightRsla=1", "--output.interval=1"]
    if problem in PLANE_OPTICS:
        result += ["--grid.order=1", "--radiation.clightRsla=1"]
    if problem in SLAB_MOMENTS and problem != SLAB_P1:
        result.append("--grid.order=1")
    if problem in SHELL_VOLUME:
        result += ["--grid.order=1", "--output.interval=1", "--radiation.clightRsla=1"]
    elif problem in VOLUME_MOMENTS:
        result += ["--grid.order=1", "--output.interval=2" if problem in THERMAL_VOLUME + SPHERE_VOLUME + EQUILIBRIUM_VOLUME + OPTICAL_VOLUME + HYDRO_VOLUME else
                   "--output.interval=5" if problem in GRAY_VOLUME + WALL_VOLUME else "--output.interval=11"]
    if family == "mhd_tube":
        gamma = 2 if problem.startswith("brio_wu") else 5 / 3
        return result + ["--grid.order=1", "--hydro.integrator=rk", "--hydro.mhdCleaning=ct",
                         "--hydro.mhdSolver=hlld", f"--hydro.gamma={gamma}"]
    if family in ("volume_tube", "physical"):
        result += ["--grid.order=1", "--hydro.integrator=rk"]
        if problem[:-3] in TUBES or problem.startswith("implosion") or problem in MACH:
            result.append("--hydro.gamma=1.4")
        return result
    if family != "rad":
        result += ["--hydro.integrator=rk", "--checkpoint.interval=1", "--output.interval=1"]
    if family == "mhd":
        result += ["--hydro.mhdCleaning=ct"]
    if problem in ADVECTED:
        result += ["--hydro.gamma=1.4", "--grid.order=3"]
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
    if (manifest["schema"] != 1 or len(cases) != 41 + len(BENCHMARKS) + len(DUST_SLAB) + len(BLAST_SLAB) + len(BOUNDARY_SLAB) + len(WAVE_SLAB) + len(PULSE_SLAB) + len(WALL_SLAB) + len(GRAY_SLAB) + len(PULSES) + len(MONOPOLES) +
            len(DG_VOLUMES) + len(ADVECTED) + len(VOLUME_TUBES) + len(VOLUME_MOMENTS) + len(PHYSICAL) +
            len(MHD_TUBES) + len(PLANE_OPTICS) + len(VOLUME_OPTICS) or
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
    # The catalog lists the family once. Test the concrete degree, and
    # fail if dispatch broadens without a corresponding numerical control.
    for pattern, concrete in P1_FAMILIES.items():
        pulse = rows.pop(pattern, {})
        degrees = pulse.get("distributed_amr_degrees")
        if (concrete in rows or degrees != [1] or type(degrees[0]) is not int or
                pulse.get("distributed_amr_backends") != ["cpu"] or not pulse["distributed_amr"] or
                not pulse["available"]):
            raise ValueError(f"expected only degree 1 for distributed {pattern}")
        rows[concrete] = pulse
    # A uniform driver can be available without the optional distributed implementation.
    build = catalog["build"]
    features = build["features"]
    disabled = set()
    if "OCTOII_DISTRIBUTED_GRAVITY" not in features:
        disabled.update(STATIC_GRAVITY)
    if "OCTOII_BUILD_MMS" not in features:
        disabled.update(MANUFACTURED)
    if build.get("nuclear_network", "off") != "aprox13":
        disabled.add("nuclear_burn")
    for name in BENCHMARKS:
        if name in cases and name in rows:
            row = rows[name]
            enabled = name not in disabled
            if row["distributed_amr"] != enabled or (enabled and not row["available"]):
                raise ValueError(f"inconsistent distributed benchmark support for {name}")
    candidates = {name for name, row in rows.items() if row["distributed_amr"]}
    missing = candidates - cases.keys()
    stale = {name for name in cases if name not in rows or
             (rows[name]["available"] and name not in disabled and name not in candidates)}
    if missing or stale or not pilots.keys() <= rows.keys():
        raise ValueError(f"unassigned {sorted(missing)}, stale {sorted(stale)}, "
                         f"missing pilots {sorted(pilots.keys() - rows.keys())}")
    unavailable = {name for name in cases if name in disabled or not rows[name]["available"]}
    if ("cosmology_3d" in cases and
            "OCTOII_DISTRIBUTED_2LPT" not in catalog["build"]["features"]):
        unavailable.add("cosmology_3d")
    return unavailable


def fields(output, prefix):
    lines = [line for line in output.splitlines() if line.startswith(prefix)]
    if len(lines) != 1:
        raise ValueError(f"expected one {prefix} report")
    return unique(re.findall(r"(\w+)=(\S+)", lines[0]))


def check_advection(problem, dimensions, output):
    state = fields(output, "steps=")
    mass, energy = float(state["mass"]), float(state["energy"])
    if state["steps"] != "1" or not 0 < energy < math.inf:
        raise ValueError("invalid advected gas diagnostics")
    if problem.startswith("isentropic_vortex"):
        # The minimum density is at the center of the published vortex.
        rho_min = (1 - 25 * math.e / (28 * math.pi**2))**2.5
        if not rho_min < mass / 10**dimensions < 1:
            raise ValueError("invalid physical vortex mass")
    else:
        # The contact of density four occupies half the unit box in each
        # direction. Both 3D cases have a third velocity component of one.
        expected = 1 + 3 / 2**dimensions
        speed2 = 2 if "_slow" in problem else 142.3**2 + 31.4**2
        total = 2.5 / .4 + .5 * expected * (speed2 + dimensions - 2)
        if not (math.isclose(mass, expected, rel_tol=1.e-10) and
                math.isclose(energy, total, rel_tol=1.e-10)):
            raise ValueError("invalid advected contact budget")
    return state


def inspect(problem, family, width, output, traffic):
    setup = fields(output, "problem=")
    mesh = fields(output, "amr dimensions=")
    dimensions = int(mesh["dimensions"])
    cells = int(mesh["cells"])
    expected = 3 if (problem.endswith("_3d") or family.startswith("gravity") or
                     family in ("rad", "fld")) else 2
    if (problem == "radiation_front" or problem in STATIONARY or problem in SLAB_MOMENTS or
            (problem in PULSES and problem != CUBE_P1)):
        expected = 1
    stop = .01 if family == "fld" else .0001 if problem == "cosmology_3d" else .00001
    if problem in MONOPOLES:
        stop = .001
    if problem in SLAB_MOMENTS:
        stop = 10.25 if problem in SU_OLSON else .19 if problem in MARSHAK else .014 if problem in GRAY_SLAB else .012
    if problem in RADIAL or problem in EQUILIBRIUM:
        stop = .055
    if problem in ENSMAN:
        stop = 200
    if problem == EXCHANGE_P1:
        stop = .047
    if problem in DUST_SLAB:
        stop = 3.4e-7
    if problem in BLAST_SLAB:
        stop = 4
    if problem in PULSE_SLAB:
        stop = 4.5e-10
    if problem in WAVE_SLAB:
        stop = .013
    if problem in BOUNDARY_SLAB:
        stop = 1.1e-10 if problem.startswith("pressure_tube") else .09
    if problem == CUBE_P1:
        stop = .023
    if (dimensions != expected or setup["problem"] != problem or int(setup["width"]) != width or
            float(setup["final_time"]) != stop or
            setup["integrator"] != ("backward_euler" if family == "fld" else "rk")):
        raise ValueError(f"wrong driver or method {setup}")
    # Pure scattering at degree zero samples static leaves without a source update.
    steps = 8 if problem == EXCHANGE_P1 else 3 if problem in SLAB_MOMENTS else 2 if problem == CUBE_P1 else 1
    if problem in WALL_SLAB:
        steps = (3 if problem in ENSMAN else 6 if problem in EQUILIBRIUM else
                 4 if problem in RADIAL else 18 if problem in SU_OLSON else 12)
    updates = 0 if problem in MONOPOLES and problem.startswith("gaussian_") else cells * steps
    if (mesh["layout"] != "octree" or mesh["stepping"] != "synchronized" or
            int(mesh["finest_level"]) != 1 or int(mesh["patches"]) < 2 or
            not width**dimensions < cells < (2 * width)**dimensions or
            int(mesh["fine_steps"]) != steps or int(mesh["cell_updates"]) != updates):
        raise ValueError(f"expected {steps} steps on mixed levels {mesh}")
    if traffic["localities"] != 2 or min(traffic["transfer_buffers"], traffic["transfer_bytes"]) <= 0:
        raise ValueError("missing two-owner transfers")
    if (problem in DG_VOLUMES or problem in ADVECTED) and setup["order"] != "3":
        raise ValueError(f"expected third-order AMR for {problem}")
    if problem in PULSES:
        if setup["order"] != "1" or fields(output, "steps=")["steps"] != str(steps):
            raise ValueError(f"expected {steps} FV1 steps")
        # The two owners exchange at least one (F,E) pair in each direction.
        if (traffic["halo_buffers"] < 2 or traffic["halo_bytes"] < 2 * 2 * 8 or
                traffic["transfer_buffers"] < 2):
            raise ValueError("incomplete Gaussian owner exchange")
    if problem in SLAB_MOMENTS:
        degree = SLAB_MOMENTS[problem]
        if fields(output, "angular_degree=")["angular_degree"] != str(degree):
            raise ValueError("invalid slab degree")
        if problem in AXIAL:
            state = fields(output, "steps=")
            if not 0 < float(state["energy"]) < math.inf or not math.isfinite(float(state["flux"])):
                raise ValueError("invalid axial diagnostics")
        # A nonperiodic slab has one owner cut. Periodic rings have two.
        cuts = 1 if problem in WALL_SLAB else 2
        if problem in WALL_SLAB:
            state = fields(output, "steps=")
            if (setup["order"] != "1" or int(state["steps"]) != steps or
                    traffic["validation_reductions"] != steps + 1 or
                    traffic["remote_mixed_faces"] != 1 or traffic["remote_cells"] != 8 or
                    int(mesh["patches"]) != (5 if problem in RADIAL else 4) or
                    cells != (20 if problem in RADIAL else 16)):
                raise ValueError("invalid slab mesh or exchange")
            if problem in RADIAL:
                if traffic["mixed_faces"] != 2:
                    raise ValueError("missing radial refinement interfaces")
                check_radial_balance(state)
            elif problem in ENSMAN:
                # One request, one reply with three diagnostics and eight remote states.
                if (traffic["mixed_faces"] != 1 or traffic["remote_active_mixed_faces"] != 1 or
                        traffic["transfer_buffers"] != 2 or traffic["transfer_bytes"] != 66 + 64 * (degree + 2)):
                    raise ValueError("invalid Ensman sphere exchange")
                check_ensman_balance(problem, state)
            elif problem in EQUILIBRIUM:
                if traffic["mixed_faces"] != 1 or traffic["remote_active_mixed_faces"] != 1:
                    raise ValueError("missing active equilibrium sphere interface")
                check_equilibrium_balance(state)
            elif problem in SU_OLSON:
                check_su_olson(state)
            else:
                incident = float(state["net_incident"])
                if (fields(output, "angular_degree=")["flux_retries"] != "0" or
                        not 0 < incident < math.inf or not 0 < float(state["material_right"]) <
                        float(state["material_left"]) < math.inf or
                        not math.isclose(float(state["energy"]), 2.e-12 + incident, rel_tol=1.e-10)):
                    raise ValueError("invalid Marshak heating or incident energy")
        # Moving gas also carries the independently rounded transverse moments.
        components = degree + 1
        if problem in GRAY_SLAB:
            components = (2, 4, 6, 9)[degree - 1]
            state = fields(output, "steps=")
            if (setup["order"] != "1" or int(state["steps"]) != steps or float(state["clightRsla"]) != 1 or
                    traffic["validation_reductions"] != steps + 1 or
                    not math.isclose(float(state["energy"]), .01015, rel_tol=1.e-11) or
                    not math.isclose(float(state["momentum"]), .01, rel_tol=1.e-11)):
                raise ValueError("invalid moving gas exchange")
        if problem == EXCHANGE_P1:
            # The peer returns one starting energy per block, one active
            # cut flag, and four conserved quantities per owned cell.
            state = fields(output, "steps=")
            count = 9
            payload = 29 + 6 * count + 8 * (count + 1 + 4 * 36)
            if (int(mesh["patches"]) != 18 or cells != 72 or traffic["remote_cells"] != 36 or
                    traffic["mixed_faces"] != 2 or traffic["remote_mixed_faces"] != 1 or
                    traffic["remote_active_mixed_faces"] != 1 or traffic["validation_reductions"] != steps + 1 or
                    traffic["transfer_bytes"] != payload or traffic["transfer_buffers"] != 2 or
                    float(state["clightRsla"]) != 1):
                raise ValueError("invalid moving P1 mesh or exchange")
            for key, initial in (("energy", .01015), ("momentum", .01)):
                if (not math.isclose(float(state["initial_" + key]), initial, rel_tol=1.e-12) or
                        not math.isclose(float(state[key]), initial, rel_tol=1.e-10) or
                        not abs(float(state[key + "_residual"])) <= initial * 1.e-10):
                    raise ValueError(f"invalid moving P1 {key} budget")
        trace_values = components * steps
        if problem in PULSE_SLAB:
            # Only the first halo includes the initial opacity. A peer owns seven
            # blocks and replies with 28 conserved states in physical units.
            trace_values = (degree + 5) * steps + 1
            state = fields(output, "steps=")
            if (setup["order"] != "1" or int(state["steps"]) != steps or
                    int(mesh["patches"]) != 14 or cells != 56 or traffic["remote_cells"] != 28 or
                    traffic["validation_reductions"] != steps + 1 or traffic["mixed_faces"] != 2 or
                    traffic["remote_mixed_faces"] != 1 or traffic["remote_active_mixed_faces"] != 1 or
                    traffic["transfer_buffers"] != 2 or traffic["transfer_bytes"] != 71 + 224 * (degree + 5)):
                raise ValueError("invalid periodic pulse mesh or exchange")
            check_advected_balance(state)
        if problem in DUST_SLAB:
            cuts = 1
            trace_values = (degree + 5) * steps + 1
            # Four remote blocks, one mixed cut and the outer face.
            payload = 37 + 6 * 4 + 8 * (1 + 3 + 5 * 4 + 16 * (degree + 5))
            if (setup["order"] != "1" or int(fields(output, "steps=")["steps"]) != steps or
                    int(mesh["patches"]) != 8 or cells != 32 or traffic["remote_cells"] != 16 or
                    traffic["validation_reductions"] != steps + 1 or traffic["mixed_faces"] != 1 or
                    traffic["remote_mixed_faces"] != 1 or traffic["remote_active_mixed_faces"] != 1 or
                    traffic["transfer_buffers"] != 2 or traffic["transfer_bytes"] != payload):
                raise ValueError("invalid dusty shell mesh or exchange")
        if problem in BOUNDARY_SLAB or problem in BLAST_SLAB:
            # One interior owner cut, plus initial opacity on the pressure tube.
            tube = problem.startswith("pressure_tube")
            blast = problem in BLAST_SLAB
            cuts = 1
            trace_values = (degree + 5) * steps + int(tube)
            state = fields(output, "steps=")
            if (setup["order"] != "1" or int(state["steps"]) != steps or
                    int(mesh["patches"]) != 8 or cells != 32 or traffic["remote_cells"] != 16 or
                    traffic["validation_reductions"] != steps + 1 or traffic["mixed_faces"] != 1 or
                    traffic["remote_mixed_faces"] != 1 or traffic["remote_active_mixed_faces"] != 1 or
                    traffic["transfer_buffers"] != 2 or traffic["transfer_bytes"] != (142 if blast else 182) + 128 * (degree + 5)):
                raise ValueError("invalid moving radiation mesh or exchange")
            if blast:
                check_blast_balance(state)
            else:
                check_boundary_balance(state, tube)
        if problem in WAVE_SLAB:
            # Constant opacity, so the first exchange needs no extra value.
            trace_values = (degree + 5) * steps
            state = fields(output, "steps=")
            if (setup["order"] != "1" or int(state["steps"]) != steps or
                    int(mesh["patches"]) != 20 or cells != 80 or traffic["remote_cells"] != 40 or
                    traffic["validation_reductions"] != steps + 1 or traffic["mixed_faces"] != 4 or
                    traffic["remote_mixed_faces"] != 2 or traffic["remote_active_mixed_faces"] != 2 or
                    traffic["transfer_buffers"] != 2 or traffic["transfer_bytes"] != 97 + 320 * (degree + 5)):
                raise ValueError("invalid periodic acoustic mesh or exchange")
            check_wave_balance(state)
        if (int(mesh["layout_changes"]) != 0 or not 0 < traffic["remote_cells"] < cells or
                traffic["mixed_faces"] <= 0 or
                not 0 <= traffic["remote_mixed_faces"] <= traffic["mixed_faces"] or
                traffic["halo_bytes"] != 2 * cuts * trace_values * 8 or traffic["halo_buffers"] != 2 * steps):
            raise ValueError("invalid slab ownership or exchange")
    if problem == CUBE_P1:
        if (fields(output, "angular_degree=")["angular_degree"] != "1" or
                int(mesh["layout_changes"]) or not 0 < traffic["remote_cells"] < cells or
                not 0 < traffic["active_mixed_faces"] <= traffic["remote_mixed_faces"] <= traffic["remote_faces"] or
                traffic["halo_buffers"] != 2 * steps or
                8 * (cells - width**3) != 7 * int(mesh["fine_cells"]) or
                not 0 < float(fields(output, "steps=")["energy"]) < math.inf):
            raise ValueError("invalid Cartesian P1 evolution or remote coarse-fine work")
    if problem in MONOPOLES:
        # Degree zero has no spatial flux. Count off-console updates and
        # result transfers, and reject a transport solver that sends halos.
        if (setup["order"] != "1" or fields(output, "angular_degree=")["angular_degree"] != "0" or
                fields(output, "steps=")["steps"] != "1" or int(mesh["layout_changes"]) != 0 or
                traffic["halo_bytes"] != 0 or traffic["halo_buffers"] != 0 or
                not 0 < traffic["remote_cells"] < cells):
            raise ValueError(f"invalid stationary state or remote work for {problem}")
        if problem in CUBES and not 0 < traffic["remote_patches"] < int(mesh["patches"]):
            raise ValueError("missing Cartesian patch ownership")
    elif family == "mhd":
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
    report = {"mesh": mesh, "traffic": traffic, "setup": setup}
    if problem in ADVECTED:
        report["diagnostics"] = check_advection(problem, dimensions, output)
    return report


def patch_control(args, root, problem, family, width, *threshold):
    report = {}

    def capture(output, counters):
        report.update(inspect(problem, family, width, output, counters))

    case = f"{family}_{problem}"
    flags = options(problem, family, width, *threshold)
    if family == "gravity3" and not args.gravity_checkpoints:
        flags = [f for f in flags if not f.startswith(("--output.", "--checkpoint."))]
        flags.append("--output.enabled=false")
        serial = patches.run_serial([*patches.command(args, False), *flags], root)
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


def check_cube(rows, problem, width, cells):
    # The same finest-cell mask used by check_amr_coupled detects holes
    # and overlaps even if both output files have the same row count.
    gas = problem.startswith("radiation_")
    state = (["Hx", "Hy", "Hz", "rho", "vx", "vy", "vz", "gas_energy"] if gas
             else ["Fx", "Fy", "Fz"])
    if rows.fieldnames != ["x", "y", "z", "E", *state, "level", "dx"]:
        raise ValueError(f"wrong moment fields for {problem}")
    side = 2 * width
    occupied = bytearray(side**3)
    levels, count = set(), 0
    left = right = False
    for row in rows:
        if None in row or None in row.values() or any(not math.isfinite(float(v)) for v in row.values()):
            raise ValueError("invalid Cartesian profile")
        level = int(row["level"])
        dx = float(row["dx"])
        if level not in (0, 1) or dx != 1 / (width << level):
            raise ValueError("invalid Cartesian spacing")
        flux = float(row[state[0]])
        if (float(row["E"]) <= 0 or (problem != CUBE_P1 and flux != 0) or
                any(float(row[k]) != 0 for k in state[1:3])):
            raise ValueError("invalid Cartesian moments")
        left |= flux < 0
        right |= flux > 0
        if gas and (float(row["rho"]) != 1 or float(row["gas_energy"]) <= 0 or
                    any(float(row[k]) != 0 for k in state[4:7])):
            raise ValueError("invalid stationary gas")
        stride = 2 >> level
        spans = []
        for axis in "xyz":
            pos = float(row[axis])
            index = round(pos / dx - .5)
            if not 0 <= index < width << level or pos != (index + .5) * dx:
                raise ValueError("misaligned Cartesian cell")
            spans.append(range(index * stride, (index + 1) * stride))
        for i, j, k in itertools.product(*spans):
            idx = (k * side + j) * side + i
            if occupied[idx]:
                raise ValueError("overlapping Cartesian cells")
            occupied[idx] = 1
        levels.add(level)
        count += 1
    if count != cells or levels != {0, 1} or 0 in occupied:
        raise ValueError("incomplete Cartesian mesh")
    if problem == CUBE_P1 and not (left and right):
        raise ValueError("missing bilateral pulse transport")


def check_radial_balance(state):
    initial, final, source, escaped = (float(state[key]) for key in
                                       ("initial_energy", "energy", "deposited", "escaped"))
    if (not all(0 < x < math.inf for x in (initial, final, source, escaped)) or
            float(state["c_over_chat"]) != 1 or not 0 <= float(state["energy_residual"]) < 1e-8 or
            not math.isclose(final, initial + source - escaped, rel_tol=1e-10) or
            not 0 < float(state["E_L1"]) < math.inf or
            not all(0 < float(state[k]) <= 1 for k in ("surface_closure", "surface_exact"))):
        raise ValueError("invalid emitting sphere diagnostics")


def check_radial_profile(rows, degree, state):
    moments = ["r", "E", "F_over_c", "P"] + (["Q"] if degree == 3 else [])
    exact = ["E_exact", "H_exact", "P_exact", "Q_exact", "R_exact"]
    if rows.fieldnames != [*moments, *exact, "luminosity_over_c", "level", "dx"]:
        raise ValueError("wrong radial profile columns")
    # W16 refines only the last four luminous shells immediately inside r = 1.
    energy = initial = error = radius = 0.
    for row in rows:
        level = int(.5 <= radius < 1.)
        dx = .125 / (1 << level)
        if (None in row or None in row.values() or not all(math.isfinite(float(v)) for v in row.values()) or
                int(row["level"]) != level or float(row["dx"]) != dx or float(row["r"]) != radius + dx / 2):
            raise ValueError("invalid radial leaf")
        e, h, p, ref = (float(row[k]) for k in ("E", "F_over_c", "P", "E_exact"))
        if (min(e, ref) <= 0 or abs(h) > e or not 0 <= p <= e or
                not math.isclose(float(row["luminosity_over_c"]), 4 * math.pi * float(row["r"])**2 * h,
                                 rel_tol=1e-12)):
            raise ValueError("invalid radial moment or luminosity")
        volume = 4 * math.pi / 3 * ((radius + dx)**3 - radius**3)
        energy += volume * e
        initial += volume * ref
        error += volume * abs(e - ref)
        radius += dx
    if (radius != 2 or not math.isclose(initial, float(state["initial_energy"]), rel_tol=1e-12) or
            not math.isclose(energy, float(state["energy"]), rel_tol=1e-12) or
            not math.isclose(error / (32 * math.pi / 3), float(state["E_L1"]), rel_tol=1e-8)):
        raise ValueError("incomplete or inconsistent radial profile")


def check_equilibrium_balance(state):
    initial, final, deposited, escaped = (float(state[key]) for key in
                                           ("initial_energy", "energy", "deposited", "escaped"))
    # The Gaussian of width .2 deposits its integral inside the unit sphere.
    power = .01 * (math.erf(5) - 10 * math.exp(-25) / math.sqrt(math.pi))
    if (not all(0 < value < math.inf for value in (initial, final, deposited, escaped)) or
            not math.isclose(deposited, power * .055, rel_tol=1e-12) or
            not math.isclose(final, initial + deposited - escaped, rel_tol=1e-10) or
            not 0 <= float(state["energy_residual"]) < 1e-10 or
            not 0 < float(state["diffusion_mean_abs_E"]) < math.inf or
            not math.isclose(float(state["rho_left"]), 1, rel_tol=1e-14) or
            float(state["c_over_chat"]) != 1 or float(state["max_Tgas"]) != 1):
        raise ValueError("invalid equilibrium sphere source or energy budget")


def check_wave_balance(state):
    c = pc.SPEED_OF_LIGHT
    mass, energy, momentum = (float(state[k]) for k in ("initial_mass", "initial_energy", "initial_momentum"))
    if (not 0 < min(mass, energy) or not all(math.isfinite(x) for x in (mass, energy, momentum)) or
            not math.isclose(mass, float(state["mass"]), rel_tol=1e-10) or
            not math.isclose(energy, float(state["energy"]), rel_tol=1e-8) or
            not abs(momentum - float(state["momentum"])) < 1e-8 * energy / c or
            float(state["c_over_chat"]) != 1 or not 0 <= float(state["energy_residual"]) < 1e-8):
        raise ValueError("invalid radiative acoustic balance")
    if (not 0 < float(state["phase_speed"]) < 1 or not 0 < float(state["measured_speed"]) < 1 or
            not all(math.isfinite(float(state[k])) for k in ("damping", "measured_damping")) or
            not .98 < float(state["measured_amplitude"]) < 1.02 or not 0 <= float(state["mode_error"]) < .01):
        raise ValueError("invalid radiative acoustic mode")
    # The speed and decay fit describe the very same complex mode.
    t = .013
    amplitude = float(state["measured_amplitude"])
    phase = math.tau * t * (float(state["measured_speed"]) - float(state["phase_speed"]))
    decay = float(state["damping"])
    if not 0 <= decay:
        raise ValueError("invalid acoustic damping")
    error = abs(amplitude * complex(math.cos(phase), math.sin(phase)) - math.exp(-t * decay))
    if (not math.isclose(-math.log(amplitude) / t, float(state["measured_damping"]), abs_tol=1e-12) or
            not math.isclose(error, float(state["mode_error"]), abs_tol=1e-13)):
        raise ValueError("inconsistent radiative acoustic fit")


DUST_RADIUS = 5 * pc.PARSEC  # Five parsecs in cm.
DUST_POWER = 2.e42  # erg/s


def check_dust_profile(rows, name, state):
    expected = ["r", "E", "F_over_c", "P"] + (["Q"] if DUST_SLAB[name] == 3 else [])
    if rows.fieldnames != expected + ["rho", "v", "p", "Tgas", "Trad", "gas_energy", "level", "dr"]:
        raise ValueError("wrong dusty shell fields")
    mass = energy = 0.
    count = 0
    for i, row in enumerate(rows):
        if None in row or None in row.values() or not all(math.isfinite(float(v)) for v in row.values()):
            raise ValueError("invalid dusty shell cell")
        level = int(i < 16)
        dr = 4 * DUST_RADIUS / (24 << level)
        r = ((i if level else i - 8) + .5) * dr
        rho, gas, light = (float(row[k]) for k in ("rho", "gas_energy", "E"))
        if (int(row["level"]) != level or not math.isclose(float(row["dr"]), dr, rel_tol=1e-12) or
                not math.isclose(float(row["r"]), r, rel_tol=1e-12) or
                min(light, rho, float(row["p"]), float(row["Tgas"]), float(row["Trad"])) <= 0 or
                gas <= .5 * rho * float(row["v"])**2 or abs(float(row["F_over_c"])) > light * (1 + 1e-12)):
            raise ValueError("invalid dusty shell geometry or state")
        volume = 4 * math.pi * dr * (r*r + dr*dr / 12)
        mass += rho * volume
        energy += (gas + light) * volume
        count += 1
    x = {k: float(v) for k, v in state.items()}
    source = DUST_POWER * 3.4e-7 * DUST_RADIUS / 2.e5
    if (count != 32 or not all(map(math.isfinite, x.values())) or x["c_over_chat"] != 1 or
            min(x["floor_mass"], x["floor_heat"]) < 0 or x["escape_integral"] <= 0 or
            not math.isclose(x["source_integral"], source, rel_tol=1e-11) or
            not math.isclose(x["boundary_energy"], -x["escape_integral"] - x["gas_escape"], rel_tol=1e-11)):
        raise ValueError("wrong dusty shell source or boundary")
    for key, value, addition in (("mass", mass, x["floor_mass"]), ("energy", energy, source + x["floor_heat"])):
        total = x["initial_" + key] + x["boundary_" + key] + addition
        if (not 0 <= x[key + "_residual"] < 2e-11 or not math.isclose(value, total, rel_tol=2e-11) or
                not math.isclose(value, x[key], rel_tol=2e-11)):
            raise ValueError(f"wrong dusty shell {key} balance")


def check_blast_balance(state):
    # The radial blast starts with a single Gaussian heat deposit.
    if (float(state["c_over_chat"]) != 1 or not 0 <= float(state["energy_residual"]) < 1e-8 or
            not 0 < float(state["max_Tgas"]) < math.inf or not 0 < float(state["rho_left"]) < math.inf):
        raise ValueError("invalid blast diagnostics")
    for key in ("mass", "energy"):
        initial, incoming, final = (float(state[prefix + key]) for prefix in ("initial_", "boundary_", ""))
        if (not all(map(math.isfinite, (initial, incoming, final))) or min(initial, final) <= 0 or
                not math.isclose(initial + incoming, final, rel_tol=1e-10)):
            raise ValueError(f"invalid blast {key} transfer")
    if float(state["initial_energy"]) < 1e47 * (1 - 1e-12):
        raise ValueError("missing Gaussian blast deposit")


def check_blast_profile(rows, name, state):
    degree = BLAST_SLAB[name]
    check_thermal_header(rows, degree, spacing="dr")
    c, kb, ar = pc.SPEED_OF_LIGHT, pc.BOLTZMANN, pc.RADIATION_CONSTANT
    cv = 3 * kb / pc.HYDROGEN_MASS
    energy = mass = peak = speed = 0.
    count = 0
    for i, row in enumerate(rows):
        if None in row or None in row.values() or not all(math.isfinite(float(v)) for v in row.values()):
            raise ValueError("invalid blast field")
        # Eight refined W24 cells cover the first third of the radial domain.
        level = int(i < 16)
        dr = 1e13 / (24 << level)
        r = ((i if level else i - 8) + .5) * dr
        rho, v, e, f, p, gas, temp = (float(row[k]) for k in
                                      ("rho", "v", "E", "F", "P", "gas_energy", "Tgas"))
        if (int(row["level"]) != level or min(rho, e, p, gas, temp, float(row["E_initial"]),
                                            float(row["Tgas_initial"])) <= 0 or
                abs(f) > c * e * (1 + 1e-12) or p > e * (1 + 1e-12) or
                (degree == 3 and abs(float(row["Q"])) > p * (1 + 1e-12)) or
                (i == 0 and not math.isclose(rho, float(state["rho_left"]), rel_tol=1e-11)) or
                not all(math.isclose(float(row[k]), value, rel_tol=1e-10) for k, value in (
                    ("r", r), ("dr", dr), ("Trad", (e / ar)**.25),
                    ("gas_energy", rho * (cv * temp + .5 * v * v)),
                    ("luminosity", 4 * math.pi * r**2 * f)))):
            raise ValueError("inconsistent blast shell or material state")
        volume = 4 * math.pi * dr * (r * r + dr * dr / 12)
        mass += volume * rho
        energy += volume * (e + gas)
        peak = max(peak, temp)
        speed = max(speed, abs(v))
        count += 1
    if (count != 32 or speed == 0 or not math.isclose(peak, float(state["max_Tgas"]), rel_tol=1e-10) or
            not math.isclose(mass, float(state["mass"]), rel_tol=1e-11) or
            not math.isclose(energy, float(state["energy"]), rel_tol=1e-11)):
        raise ValueError("incomplete or inconsistent moving blast profile")


def check_boundary_balance(state, tube):
    # The reported boundary transfers are signed positive into the slab.
    if (float(state["c_over_chat"]) != 1 or not 0 <= float(state["energy_residual"]) < 1e-8 or
            not 0 < float(state["max_Tgas"]) < math.inf):
        raise ValueError("invalid slab speed, residual or temperature")
    for key in ("mass", "energy", "momentum"):
        initial, incoming, final = (float(state[prefix + key]) for prefix in ("initial_", "boundary_", ""))
        # Momentum can be small compared with the incoming boundary impulses.
        atol = 1e-8 * float(state["initial_energy"]) / pc.SPEED_OF_LIGHT if key == "momentum" else 0.
        if (not all(map(math.isfinite, (initial, incoming, final))) or
                (key != "momentum" and min(initial, final) <= 0) or
                (not tube and key != "momentum" and incoming <= 0) or
                not math.isclose(initial + incoming, final, rel_tol=1e-10, abs_tol=atol)):
            raise ValueError(f"invalid slab {key} transfer")
    if tube:
        if not (0 <= float(state["max_pressure_drift"]) < 1 and 0 < float(state["max_delta_v"]) < math.inf):
            raise ValueError("invalid pressure tube response")
    elif not float(state["rho_left"]) > 7.78e-10:
        raise ValueError("missing wall compression")


def check_boundary_profile(rows, name, state):
    tube = name.startswith("pressure_tube")
    third = BOUNDARY_SLAB[name] == 3
    if tube:
        fields = ["x", "E", "F_over_c", "P"] + (["Q"] if third else []) + ["rho", "v", "p", "Tgas", "Trad"]
    else:
        fields = ["x", "E", "F", "P", "rho", "v", "gas_energy", "Tgas", "Trad",
                  "E_initial", "F_initial", "Tgas_initial"] + (["Q", "Q_initial"] if third else [])
    if rows.fieldnames != fields + ["level", "dx"]:
        raise ValueError("wrong wall profile columns")
    length, origin = (128., 0.) if tube else (7e10, -3.5e10)
    c, kb, ar = pc.SPEED_OF_LIGHT, pc.BOLTZMANN, pc.RADIATION_CONSTANT
    gas_constant = kb / ((2.33 if tube else .5) * pc.HYDROGEN_MASS)
    equilibrium = gas_constant * 2.75e7 + ar * 2.75e7**4 / 3
    mass = energy = peak = speed = drift = 0.
    momentum = []
    edge = 0
    for i, row in enumerate(rows):
        if None in row or None in row.values() or not all(math.isfinite(float(v)) for v in row.values()):
            raise ValueError("invalid slab data")
        x, dx, rho, v, e, p, gas, rad = (float(row[k]) for k in ("x", "dx", "rho", "v", "E", "P", "Tgas", "Trad"))
        level = int(row["level"])
        if level != int(i < 16):
            raise ValueError("unexpected wall refinement")
        span = 2 >> level
        if (not math.isclose(dx, length / (24 << level), rel_tol=1e-14) or
                not math.isclose(x, origin + (edge + span / 2) * (length / 48),
                                 abs_tol=1e-14 * length, rel_tol=0)):
            raise ValueError("misaligned wall profile")
        edge += span
        # Tube F_over_c is an energy density. The shock CSV prints physical flux.
        flux = float(row["F_over_c"]) if tube else float(row["F"]) / c
        if (min(e, rho, gas, rad) <= 0 or abs(flux) > e or not 0 < p <= e or
                (third and abs(float(row["Q"])) > p) or
                not math.isclose(rad, (e / ar)**.25, rel_tol=1e-12)):
            raise ValueError("invalid slab moments or temperature")
        kinetic = .5 * rho * v * v
        if tube:
            pressure = float(row["p"])
            material = 1.5 * pressure + kinetic
            drift = max(drift, abs((pressure + p) / equilibrium - 1))
        else:
            material = float(row["gas_energy"])
            pressure = (material - kinetic) / 1.5
            t = 85 - 75 * (x / length + .5)
            half = 37.5 * dx / length
            initial = ar * (t**4 + 2 * (t * half)**2 + half**4 / 5)
            initial_v = -6e5 if name.startswith("subcritical") else -2e6
            if (not math.isclose(t, float(row["Tgas_initial"]), rel_tol=1e-11) or
                    not math.isclose(initial, float(row["E_initial"]), rel_tol=1e-11) or
                    not math.isclose((4 / 3) * initial_v * initial, float(row["F_initial"]), rel_tol=1e-11) or
                    (i == 0 and not math.isclose(rho, float(state["rho_left"]), rel_tol=1e-10))):
                raise ValueError("invalid shock reference or left state")
        if not math.isclose(pressure, rho * gas_constant * gas, rel_tol=1e-10):
            raise ValueError("inconsistent slab gas temperature")
        mass += dx * rho
        momentum.append(dx * (rho * v + flux / c))
        energy += dx * (material + e)
        peak = max(peak, gas)
        speed = max(speed, abs(v))
    if edge != 48:
        raise ValueError("incomplete wall profile")
    totals = dict(mass=mass, energy=energy, momentum=math.fsum(momentum), max_Tgas=peak)
    if tube:
        totals.update(max_delta_v=speed, max_pressure_drift=drift)
    for key, value in totals.items():
        atol = 1e-14 * energy / c if key == "momentum" else 1e-14 if key == "max_pressure_drift" else 0.
        if not math.isclose(value, float(state[key]), rel_tol=1e-10, abs_tol=atol):
            raise ValueError(f"slab fields disagree with {key}")


def check_advected_balance(state):
    for key in ("mass", "momentum", "energy"):
        initial = float(state["initial_" + key])
        final = float(state[key])
        if not (0 < initial < math.inf and math.isclose(final, initial, rel_tol=1e-10)):
            raise ValueError(f"invalid periodic pulse {key}")
    if (float(state["c_over_chat"]) != 1 or not 0 <= float(state["energy_residual"]) < 1e-10 or
            not 1e7 < float(state["max_Tgas"]) < math.inf or
            not 0 < float(state["max_delta_v"]) < math.inf):
        raise ValueError("invalid pulse temperature, velocity or energy residual")


def check_advected_profile(rows, degree, state, *, wave=False):
    moments = ["x", "E", "F_over_c", "P"] + (["Q"] if degree == 3 else [])
    comoving = [] if wave else ["x_comoving"]
    if rows.fieldnames != [*moments, "rho", "v", "p", "Tgas", "Trad", *comoving, "level", "dx"]:
        raise ValueError("wrong advected pulse profile")
    # Native gas models, CGS units, gamma = 5/3 and c/chat = 1.
    length, origin = (1, 0) if wave else (1024, -512)
    c, kb, ar = pc.SPEED_OF_LIGHT, pc.BOLTZMANN, pc.RADIATION_CONSTANT
    gas_constant = .01 * c**2 / 1e7 if wave else kb / (2.33 * pc.HYDROGEN_MASS)
    mass = momentum = energy = peak = speed = 0.
    edge = count = 0
    for row in rows:
        if None in row or None in row.values() or not all(math.isfinite(float(v)) for v in row.values()):
            raise ValueError("invalid pulse field")
        x, e, flux, pressure, rho, v, p, gas, rad, dx = (float(row[k]) for k in
            ("x", "E", "F_over_c", "P", "rho", "v", "p", "Tgas", "Trad", "dx"))
        level = int(row["level"])
        if level not in (0, 1):
            raise ValueError("invalid pulse level")
        span = 2 >> level
        if (edge % span or dx != length / (48 << level) or
                not math.isclose(x, origin + (edge + span / 2) * (length / 96), abs_tol=2e-13, rel_tol=0) or
                (not wave and not math.isclose(float(row["x_comoving"]), math.remainder(x - 1e6 * 4.5e-10, 1024),
                                               abs_tol=2e-13, rel_tol=0)) or min(rho, p, gas, rad, e) <= 0 or
                not abs(flux) <= e or not 0 < pressure <= e or
                (degree == 3 and abs(float(row["Q"])) > pressure) or
                not math.isclose(gas, p / (gas_constant * rho), rel_tol=1e-12) or
                not math.isclose(rad, (e / ar)**.25, rel_tol=1e-12)):
            raise ValueError(f"invalid advected pulse cell {row}")
        edge += span
        count += 1
        mass += dx * rho
        momentum += dx * (rho * v + flux / c)
        energy += dx * (1.5 * p + .5 * rho * v * v + e)
        peak = max(peak, gas)
        speed = max(speed, abs(v - 1e6))
    if count != (80 if wave else 56) or edge != 96:
        raise ValueError("incomplete periodic mesh")
    values = dict(mass=mass, momentum=momentum, energy=energy)
    if not wave:
        values.update(max_Tgas=peak, max_delta_v=speed)
    for key, value in values.items():
        # The wave has near-zero net momentum, unlike the boosted pulse.
        atol = 1e-14 * energy / c if wave and key == "momentum" else 0
        if not math.isclose(value, float(state[key]), rel_tol=1e-10, abs_tol=atol):
            raise ValueError(f"pulse fields disagree with {key}")


def check_ensman_balance(name, state):
    initial, final, deposited, escaped = (float(state[key]) for key in
                                           ("initial_energy", "energy", "deposited", "escaped"))
    # Only the heating sphere has a central source (1e38 erg/s for 200 s).
    power = 1.e38 if name.startswith("ensman_heating") else 0.
    if (not all(0 < v < math.inf for v in (initial, final, escaped, float(state["max_Tgas"]))) or
            not math.isclose(deposited, 200 * power, rel_tol=1e-14) or
            not math.isclose(final, initial + deposited - escaped, rel_tol=1e-10) or
            not 0 <= float(state["energy_residual"]) < 1e-10 or
            not math.isclose(float(state["rho_left"]), 3e-11, rel_tol=1e-12) or
            not 0 < float(state["outer_flux_factor"]) <= 1 or float(state["c_over_chat"]) != 1):
        raise ValueError("invalid Ensman injection, vacuum loss or material state")


def check_ensman_profile(rows, name, state):
    check_thermal_header(rows, ENSMAN[name])
    # Physical CGS constants and hydrogen heat capacity as in getCgsConstants / ensman::initial.
    c, kb, ar = pc.SPEED_OF_LIGHT, pc.BOLTZMANN, pc.RADIATION_CONSTANT
    cv = 3 * kb / pc.HYDROGEN_MASS
    luminosity = 3.16e36 if name.startswith("ensman_heating") else 1.e38
    initial = energy = peak = factor = 0.
    count = 0
    for i, row in enumerate(rows):
        if None in row or None in row.values() or not all(math.isfinite(float(v)) for v in row.values()):
            raise ValueError("invalid Ensman field")
        # The outer four W12 cells are bisected. Split the shell crossing the material edge by volume.
        level = int(i >= 8)
        dx = 2.5e14 / (12 << level)
        r = ((i if not level else i + 8) + .5) * dx
        lo, hi = r - dx / 2, r + dx / 2
        fraction = (min(hi, 2.e14)**3 - min(lo, 2.e14)**3) / (hi**3 - lo**3)
        rho = 3.e-11 * (fraction + 1.e-10 * (1 - fraction))
        volume = 4 * math.pi * dx * (r * r + dx * dx / 12)
        e, f, p, heat, temp, ref, t0 = (float(row[k]) for k in
                                        ("E", "F", "P", "gas_energy", "Tgas", "E_initial", "Tgas_initial"))
        if (int(row["level"]) != level or float(row["v"]) != 0 or min(e, heat, temp, ref, t0) <= 0 or
                abs(f) > c * e * (1 + 1e-12) or not 0 <= p <= e * (1 + 1e-12) or
                not all(math.isclose(float(row[k]), value, rel_tol=1e-12) for k, value in (
                    ("r", r), ("dx", dx), ("rho", rho), ("gas_energy", rho * cv * temp),
                    ("Trad", (e / ar)**.25), ("Tgas_initial", (ref / ar)**.25),
                    ("F_initial", luminosity * dx / volume * (.25 if i == 0 else 1)),
                    ("luminosity", 4 * math.pi * r**2 * f)))):
            raise ValueError("inconsistent Ensman geometry, thermal state or flux")
        initial += volume * (ref + rho * cv * t0)
        energy += volume * (e + heat)
        peak = max(peak, temp)
        factor = f / (c * e)
        count += 1
    if (count != 16 or not math.isclose(initial, float(state["initial_energy"]), rel_tol=1e-12) or
            not math.isclose(energy, float(state["energy"]), rel_tol=1e-12) or
            not math.isclose(peak, float(state["max_Tgas"]), rel_tol=1e-9) or
            not math.isclose(factor, float(state["outer_flux_factor"]), rel_tol=1e-8)):
        raise ValueError("incomplete Ensman profile or inconsistent shell integrals")


def check_thermal_header(rows, degree, spacing="dx"):
    header = ["r", "E", "F", "P", "rho", "v", "gas_energy", "Tgas", "Trad",
              "luminosity", "E_initial", "F_initial", "Tgas_initial"]
    if degree == 3:
        header.extend(["Q", "Q_initial"])
    if rows.fieldnames != [*header, "level", spacing]:
        raise ValueError("wrong thermal sphere columns")


def check_equilibrium_profile(rows, degree, state):
    check_thermal_header(rows, degree)
    initial = energy = error = 0.
    count = 0
    for i, row in enumerate(rows):
        if None in row or None in row.values() or not all(math.isfinite(float(v)) for v in row.values()):
            raise ValueError("invalid equilibrium field")
        # The first four coarse shells are bisected. Outer radii remain on the W12 mesh.
        level = int(i < 8)
        dx = 1 / (12 << level)
        r = ((i if level else i - 4) + .5) * dx
        e, f, p, ref = (float(row[k]) for k in ("E", "F", "P", "E_initial"))
        if (int(row["level"]) != level or not math.isclose(float(row["dx"]), dx, rel_tol=1e-14) or
                not math.isclose(float(row["r"]), r, rel_tol=1e-14) or min(e, ref) <= 0 or
                abs(f) > e or not 0 <= p <= e or abs(float(row["F_initial"])) > ref or
                float(row["v"]) != 0 or
                not math.isclose(float(row["rho"]), 1, rel_tol=1e-14) or
                float(row["gas_energy"]) != float(row["rho"]) or
                float(row["Tgas"]) != 1 or float(row["Tgas_initial"]) != 1 or
                not math.isclose(float(row["Trad"])**4, e, rel_tol=1e-12) or
                not math.isclose(float(row["luminosity"]), 4 * math.pi * r**2 * f, rel_tol=1e-12)):
            raise ValueError("inconsistent equilibrium shell or material state")
        volume = 4 * math.pi * dx * (r * r + dx * dx / 12)
        initial += volume * ref
        energy += volume * e
        error += volume * abs(e - ref)
        count += 1
    if (count != 16 or not math.isclose(initial, float(state["initial_energy"]), rel_tol=1e-12) or
            not math.isclose(energy, float(state["energy"]), rel_tol=1e-12) or
            not math.isclose(error / (4 * math.pi / 3), float(state["diffusion_mean_abs_E"]), rel_tol=1e-8)):
        raise ValueError("incomplete equilibrium profile or inconsistent shell integrals")


def check_su_olson(state):
    # Reflecting ends, R=1. The source heats half a length unit for ten time units.
    radiation = float(state["integral_E"])
    material = float(state["integral_material"])
    if (float(state["c_over_chat"]) != 1 or float(state["deposited"]) != 5 or
            not 0 <= float(state["energy_residual"]) < 1.e-8 or
            not 0 < float(state["min_P_over_E"]) <= 1 or min(radiation, material) <= 0 or
            not math.isclose(radiation + material, 5 + 6.e-9, rel_tol=1.e-8)):
        raise ValueError("invalid Su-Olson energy balance")


def slab_index(x, dx, cells):
    index = round(x / dx - .5)
    # Both native center formulas are exact on binary grids.
    if not 0 <= index < cells or x not in ((index + .5) * dx, (index + .5) / cells):
        raise ValueError("misaligned moment cell")
    return index


def compare_diffusion(args, root, name, width, threshold):
    # Compare the DG arrays, not the HDF5 container timestamps. Use a fresh
    # instance so the two-step sample has its own physical stop time.
    path = Path(__file__).resolve().parents[1] / "tests" / "check_amr_diffusion_cli.py"
    spec = importlib.util.spec_from_file_location("diffusion_cli", path)
    audit = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(audit)
    flags = options(name, "diffusion", width, threshold)
    audit.STOP = .003
    silo = audit.open_silo()
    for sites in (1, 2):
        folder = root / str(sites)
        folder.mkdir()
        log = patches.run([*patches.command(args, sites > 1), *flags], folder)
        setup, report = fields(log, "problem="), fields(log, "steps=")
        if (setup["problem"] != name or int(setup["width"]) != width or setup["order"] != "3" or
                float(setup["final_time"]) != audit.STOP or report["steps"] != "2" or
                float(report["tau"]) != 1.e4):
            raise ValueError("wrong periodic DG diffusion configuration")
        audit.traffic(report, sites, True, False, 2)
        signature = hashlib.sha256()
        for cycle in (0, 2):
            frames = []
            for suffix in ("", ".fine"):
                with contextlib.redirect_stdout(sys.stderr):
                    data = audit.read_frame(silo, folder / f"{name}{suffix}.{cycle}.silo", cycle, bool(suffix))
                for key in sorted(data):
                    signature.update(data[key])
                frames.append(data)
            audit.check_projection(*frames)
            if not cycle:
                audit.initial_profile(frames[0])
        values = (setup, report["energy_min"], report["energy_max"], signature.digest())
        if sites == 1:
            reference = values
        elif values != reference:
            raise ValueError("different diffusion modes or energy extrema")
    return dict(comparison="exact base and fine DG modes", setup=setup,
                diagnostics=report, fields_sha256=signature.hexdigest())


def compare_pn(args, root, problem, width, *threshold):
    flags = options(problem, "rad", width, *threshold)
    profiles = []
    for distributed in (False, True):
        folder = root / ("two" if distributed else "one")
        folder.mkdir()
        execute = patches.run if distributed else patches.run_serial
        output = execute([*patches.command(args, distributed), *flags], folder)
        profiles.append(folder / f"{problem}.csv")
        diagnostics = (fields(output, "problem="), fields(output, "angular_degree="),
                       patches.diagnostics(output))
        if not distributed:
            reference = diagnostics
    if diagnostics != reference or not filecmp.cmp(*profiles, shallow=False):
        raise ValueError(f"different moment profile or diagnostics for {problem}")
    counters = fields(output, "localities=")
    if any(not value.isdecimal() for value in counters.values()):
        raise ValueError("invalid moment traffic")
    report = inspect(problem, "rad", width, output, {k: int(v) for k, v in counters.items()})
    # Both sides can agree on a truncated output. Check the physical mesh too.
    with profiles[0].open() as stream:
        rows = csv.DictReader(stream)
        if problem in CUBES or problem == CUBE_P1:
            check_cube(rows, problem, width, int(report["mesh"]["cells"]))
            return dict(report, comparison="exact Cartesian profile", diagnostics=fields(output, "steps="))
        if problem in DUST_SLAB:
            state = fields(output, "steps=")
            check_dust_profile(rows, problem, state)
            return dict(report, comparison="exact dusty shell fields and budgets", diagnostics=state)
        if problem in BLAST_SLAB:
            state = fields(output, "steps=")
            check_blast_profile(rows, problem, state)
            return dict(report, comparison="exact radial blast fields and shell budgets", diagnostics=state)
        if problem in BOUNDARY_SLAB:
            state = fields(output, "steps=")
            check_boundary_profile(rows, problem, state)
            return dict(report, comparison="exact slab fields and signed boundary budgets", diagnostics=state)
        if problem in PULSE_SLAB or problem in WAVE_SLAB:
            state = fields(output, "steps=")
            check_advected_profile(rows, SLAB_MOMENTS[problem], state, wave=problem in WAVE_SLAB)
            if problem in WAVE_SLAB:
                return dict(report, comparison="exact acoustic fields and budgets", diagnostics=state)
            return dict(report, comparison="exact periodic pulse fields and budgets", diagnostics=state)
        if problem in ENSMAN:
            state = fields(output, "steps=")
            check_ensman_profile(rows, problem, state)
            return dict(report, comparison="exact Ensman fields and energy budget", diagnostics=state)
        if problem in RADIAL or problem in EQUILIBRIUM:
            state = fields(output, "steps=")
            check = check_equilibrium_profile if problem in EQUILIBRIUM else check_radial_profile
            check(rows, WALL_SLAB[problem], state)
            return dict(report, comparison="exact radial fields and energy budget", diagnostics=state)
        extra = ("gas_energy", "gas_momentum") if problem.startswith("radiation_") else (
            "E_telegraph", "F_telegraph")
        if problem in MARSHAK:
            extra = ("material",)
        # Moving M1 outputs closure pressure, unlike Marshak M1.
        degree = 2 if problem == EXCHANGE_P1 or GRAY_SLAB.get(problem) == 1 else SLAB_MOMENTS.get(problem, 2)
        moments = ["x", "E", "F", "Pxx", "Qxxx", "Rxxxx"][:degree + 2]
        source = problem in SU_OLSON
        if source:
            moments = ["x", "E", "F_over_c", "P", "Q"][:5 if degree == 3 else 4]
            extra = ("material_energy",)
        if rows.fieldnames != [*moments, *extra, "level", "dx"]:
            raise ValueError(f"wrong moment fields for {problem}")
        levels, count = set(), 0
        occupied = bytearray(2 * width)
        moving = False
        left = right = None
        length = 30 if source else 1
        flux = "F_over_c" if source else "F"
        heat, min_factor = 0., 1.
        energy = momentum = 0.
        for row in rows:
            level = int(row["level"])
            dx = float(row["dx"])
            if (None in row or None in row.values() or level not in (0, 1) or dx != length / (width << level) or
                    any(not math.isfinite(float(v)) for v in row.values()) or float(row["E"]) <= 0):
                raise ValueError(f"invalid moment cell {row}")
            moving |= float(row[flux]) != 0
            if problem in MONOPOLES and (moving or float(row["Pxx"]) != float(row["E"]) / 3):
                raise ValueError(f"invalid stationary cell {row}")
            if (problem in AXIAL or problem in GRAY_SLAB) and (
                    abs(float(row["F"])) > float(row["E"]) or not 0 <= float(row["Pxx"]) <= float(row["E"])):
                raise ValueError("invalid axial flux or pressure")
            if problem == EXCHANGE_P1:
                if (float(row["Pxx"]) != (1. / 3) * float(row["E"]) or
                        (level == 1) != (float(row["x"]) < .5)):
                    raise ValueError("wrong moving P1 pressure or refinement")
            if problem in GRAY_SLAB or problem == EXCHANGE_P1:
                gas, px = float(row["gas_energy"]), float(row["gas_momentum"])
                if gas <= .5 * px * px:
                    raise ValueError("nonpositive gas heat")
                energy += dx * (gas + float(row["E"]))
                momentum += dx * (px + float(row["F"]))
            index = slab_index(float(row["x"]), dx, width << level)
            if source:
                e, f, p, material = (float(row[k]) for k in ("E", flux, "P", "material_energy"))
                if (material <= 0 or abs(f) > e or not 0 <= p <= e or
                        (degree == 3 and abs(float(row["Q"])) > p)):
                    raise ValueError("invalid Su-Olson moments or material")
                energy += dx * e
                heat += dx * material
                min_factor = min(min_factor, p / e)
            if problem in MARSHAK:
                e, f, material = (float(row[k]) for k in ("E", "F", "material"))
                if material <= 0 or abs(f) > e or (degree > 1 and not f * f <= e * float(row["Pxx"]) <= e * e):
                    raise ValueError("invalid Marshak moments or material")
                energy += dx * (e + material)
                if index == 0:
                    left = material
                if index == (width << level) - 1:
                    right = material
            first = index << (1 - level)
            for i in range(first, first + (2 >> level)):
                if occupied[i]:
                    raise ValueError("overlapping moment cells")
                occupied[i] = 1
            levels.add(level)
            count += 1
    if levels != {0, 1} or not all(occupied) or count != int(report["mesh"]["cells"]):
        raise ValueError(f"incomplete moment mesh for {problem}")
    if (problem in GRAY_SLAB or problem == EXCHANGE_P1) and (
            not math.isclose(energy, .01015, rel_tol=1.e-11) or not math.isclose(momentum, .01, rel_tol=1.e-11)):
        raise ValueError("moving gas profile violates energy or momentum conservation")
    if source:
        state = fields(output, "steps=")
        if (not math.isclose(energy + heat, 5 + 6.e-9, rel_tol=1.e-12) or
                not all(math.isclose(value, float(state[key]), rel_tol=5.e-9) for value, key in
                        ((energy, "integral_E"), (heat, "integral_material"), (min_factor, "min_P_over_E")))):
            raise ValueError("Su-Olson profile disagrees with source or diagnostics")
    if problem in MARSHAK:
        state = fields(output, "steps=")
        if not all(math.isclose(value, float(state[key]), rel_tol=1.e-12) for value, key in
                   ((energy, "energy"), (left, "material_left"), (right, "material_right"))):
            raise ValueError("Marshak profile disagrees with energy or endpoints")
    if problem in SLAB_MOMENTS and not moving:
        raise ValueError(f"stationary fallback for {problem}")
    label = (f"exact slab M{SLAB_MOMENTS[problem]} profile" if problem in WALL_SLAB else
             f"exact slab {problem[-2:].upper()} profile" if problem in SLAB_MOMENTS
             else "exact stationary profile")
    return dict(report, comparison=label, diagnostics=fields(output, "steps="))


def volume_columns(name, width):
    # A discontinuity that lies on a block boundary refines both sides.
    cuts = VOLUME_TUBES[name]
    return {i for start in range(0, width, 2)
            if any(start * q <= width * p <= (start + 2) * q for p, q in cuts)
            for i in (start, start + 1)}


def check_tube_profile(path, name, width, stop, columns):
    length = {"shu_osher_3d": 10, "leblanc_3d": 9}.get(name, 1)
    origin = -5 if name == "shu_osher_3d" else 0
    # Walk the native level/z/y/x stream. Check every transverse cell
    # against the expected cut blocks even when both writers agree.
    with path.open() as stream:
        rows = csv.DictReader(stream)
        for level in (0, 1):
            n = width << level
            dx = length / n
            indices = [i for i in range(n) if ((i >> level) in columns) == bool(level)]
            for k, j, i in itertools.product(range(n), range(n), indices):
                row = next(rows, None)
                if (not row or None in row or None in row.values() or
                        not all(math.isfinite(float(v)) for v in row.values()) or
                        float(row["time"]) != stop or int(row["level"]) != level or
                        float(row["dx"]) != dx or float(row["x"]) != origin + (i + .5) * dx or
                        float(row["y"]) != (j + .5) * dx or float(row["z"]) != (k + .5) * dx or
                        min(float(row[key]) for key in ("rho", "p", "energy")) <= 0 or
                        float(row["vy"]) or float(row["vz"])):
                    raise ValueError(f"invalid {name} volume cell at level {level}, {i}, {j}, {k}")
        if next(rows, None) is not None:
            raise ValueError("extra volume tube cells")


TUBE_TRAFFIC = ("localities", "remote_cells", "remote_updates", "remote_faces", "remote_cf",
            "halo_bytes", "halo_buffers", "report_bytes", "report_buffers")


def tube_work(state, cells, require_mixed):
    work = {key: int(state.pop(key)) for key in TUBE_TRAFFIC}
    if (work["localities"] != 2 or not 0 < work["remote_cells"] < cells or
            work["remote_updates"] != work["remote_cells"] * int(state["steps"]) or
            not 0 <= work["remote_cf"] <= work["remote_faces"] or
            (require_mixed and not work["remote_cf"]) or
            any(work[k] <= 0 for k in TUBE_TRAFFIC if k != "remote_cf")):
        raise ValueError(f"incomplete distributed volume tube work {work}")
    return work


def mhd_tube_work(state, volume, periodic=False):
    steps = int(state["steps"])
    work = tube_work(state, int(state["cells"]), True)
    for key in ("setup_bytes", "setup_buffers"):
        work[key] = int(state.pop(key))
    if volume:
        work["remote_transverse"] = int(state.pop("remote_transverse"))
        if periodic:
            work["remote_seam"] = int(state.pop("remote_seam"))
            if (not 0 < work["remote_seam"] <= int(state["seam_faces"]) or
                    not 0 < work["remote_transverse"] < work["remote_faces"] or
                    work["setup_bytes"] <= 0 or work["setup_buffers"] != 2 or
                    work["halo_buffers"] != 2 * steps or work["report_buffers"] != 1):
                raise ValueError("missing periodic MHD exchange")
            return work
        if work["remote_transverse"] != 832:
            raise ValueError("missing transverse MHD exchanges")
    # The line sends seven evolving fields across a single owner cut.
    expected = (2880, 896, 64, 144256, 6904, 2) if volume else (32, 1, 1, 112, 0, 0)
    if ((work["remote_cells"], work["remote_faces"], work["remote_cf"], work["halo_bytes"],
         work["setup_bytes"], work["setup_buffers"]) !=
            (*expected[:3], expected[3] * steps, *expected[4:]) or
            work["halo_buffers"] != 2 * steps or work["report_buffers"] != 1):
        raise ValueError(f"wrong MHD interface traffic {work}")
    return work


def check_periodic_mhd(values):
    if values["seam_faces"] != 144:
        raise ValueError("invalid periodic seam counts")
    for key in ("mx", "my", "mz", "mass", "energy", "Bx", "By", "Bz"):
        if values["x0_" + key] or values["x1_" + key]:
            raise ValueError("exterior flux on periodic grid")
        initial = values["initial_" + key]
        total = values[key]
        if key.startswith("B"):
            total -= values["offset_" + key]
            if abs(values["cut_" + key] - initial) > 1e-10:
                raise ValueError("periodic magnetic flux changed")
        if not math.isclose(initial, total, rel_tol=1e-10, abs_tol=1e-10):
            raise ValueError(f"periodic {key} budget failure")


def compare_mhd_tube(args, root, name, width):
    flags = options(name, "mhd_tube", width)
    volume = name.endswith("_3d")
    periodic = name in PERIODIC_MHD
    stop = .1 if name == "current_sheet_3d" else .02
    profiles = []
    for distributed in (False, True):
        folder = root / ("two" if distributed else "one")
        folder.mkdir()
        output = patches.run([*patches.command(args, distributed), *flags], folder)
        profiles.append(folder / f"{name}.csv")
        setup, state = fields(output, "problem="), fields(output, "case=")
        if distributed:
            work = mhd_tube_work(state, volume, periodic)
        else:
            if state.pop("localities") != "1":
                raise ValueError("expected one MHD owner")
            for key in (*TUBE_TRAFFIC[1:], "setup_bytes", "setup_buffers"):
                if int(state.pop(key)):
                    raise ValueError("unexpected serial MHD traffic")
            if periodic and int(state.pop("remote_seam")):
                raise ValueError("unexpected serial seam traffic")
            if volume and int(state.pop("remote_transverse")):
                raise ValueError("unexpected serial transverse faces")
            reference = setup, state
    if ((setup, state) != reference or setup["problem"] != name or state["case"] != name or
            not filecmp.cmp(*profiles, shallow=False)):
        raise ValueError(f"different MHD profiles or budgets for {name}")
    values = {k: float(v) for k, v in state.items() if k != "case"}
    cells, fine = (5760, 4608) if volume else (68, 8)
    if periodic:
        check_periodic_mhd(values)
    if (not all(map(math.isfinite, values.values())) or values["order"] != 1 or
            values["dimensions"] != (3 if volume else 1) or values["nx"] != width or
            (volume and (values["ny"] != width or values["nz"] != width)) or
            values["gamma"] != (2 if name.startswith("brio_wu") else 5 / 3) or
            values["cells"] != cells or values["fine_cells"] != fine or values["t"] != stop or
            values["steps"] <= 1 or values["updates"] != cells * values["steps"] or
            min(values["min_rho"], values["min_p"]) <= 0 or values["psi_max"] != 0 or
            not 0 <= values["divB_max"] < 1e-10 or not 0 <= values["bx_error"] < 1e-11):
        raise ValueError("invalid MHD tube diagnostics")
    for key in ("mx", "my", "mz", "mass", "energy", "Bx", "By", "Bz"):
        if abs(values[key + "_error"]) > 1e-10 * max(1, abs(values[key])):
            raise ValueError(f"MHD {key} budget failure")
    with profiles[0].open() as stream:
        rows = csv.DictReader(stream)
        count = 0
        for row in rows:
            if (float(row["time"]) != stop or min(float(row["rho"]), float(row["p"])) <= 0 or
                    not all(math.isfinite(float(v)) for v in row.values())):
                raise ValueError("invalid MHD cell")
            count += 1
        if count != cells:
            raise ValueError("incomplete MHD profile")
    return dict(comparison="exact MHD fields and flux budgets", traffic=work, diagnostics=state)


def compare_volume_tube(args, root, name, width):
    result = {}
    for n in (width, 16):
        # W16 cuts across the invariant transverse direction. The other
        # resolution must split a coarse/fine interface across owners.
        flags = options(name, "volume_tube", n)
        stop = .0001 if name == "interacting_blasts_3d" else .001
        gamma = 1.4 if name[:-3] in TUBES else 5 / 3
        columns = volume_columns(name, n)
        fine = len(columns) * 8 * n**2
        cells = n**3 + 7 * len(columns) * n**2
        profiles = []
        for distributed in (False, True):
            folder = root / f"{n}-{int(distributed)}"
            folder.mkdir()
            output = patches.run([*patches.command(args, distributed), *flags], folder)
            profiles.append(folder / f"{name}.csv")
            setup = fields(output, "problem=")
            state = fields(output, "case=")
            if distributed:
                work = tube_work(state, cells, n == width)
            else:
                if state["localities"] != "1":
                    raise ValueError("expected serial volume tube")
                for key in TUBE_TRAFFIC:
                    del state[key]
                reference = setup, state
        if (reference != (setup, state) or not filecmp.cmp(*profiles, shallow=False) or
                setup["problem"] != name or state["case"] != name or state["order"] != "1" or
                any(int(state[k]) != n for k in ("nx", "ny", "nz")) or
                float(state["t"]) != stop or not math.isclose(float(state["gamma"]), gamma) or
                int(state["cells"]) != cells or int(state["fine_cells"]) != fine or
                int(state["updates"]) != cells * int(state["steps"]) or
                not all(math.isfinite(float(v)) for k, v in state.items() if k != "case") or
                min(float(state[k]) for k in ("rho_min", "p_min")) <= 0):
            raise ValueError(f"different or invalid {name} solution at width {n}")
        for key in ("mass", "energy", "momentum"):
            scale = max(1., *(abs(float(state[p + key])) for p in ("", "left_", "right_")))
            if abs(float(state[key + "_error"])) > 1.e-9 * scale:
                raise ValueError(f"volume tube {key} budget failure")
        check_tube_profile(profiles[0], name, n, stop, columns)
        result[n] = dict(traffic=work, diagnostics=state)
    return dict(comparison="exact volume profiles", widths=result)


def physical_time(name):
    return .02 if name in MACH + DISK else .01 if name in RT else .001


def check_physical_profile(path, name, width, cells, fine):
    axes = "xyz" if name.endswith("_3d") else "xy"
    length = 5. if name in DISK else .3 if name.startswith("implosion") else 1.
    side = 2 * width
    aspect = 4 if name in MACH else 1
    occupied = bytearray(aspect * side**len(axes))
    columns = {}
    count = refined = 0
    with path.open() as stream:
        rows = csv.DictReader(stream)
        fields = ["time", *axes, "rho", *("v" + a for a in axes), "p", "energy", "tau",
                  "specific_internal_energy", "using_tau"]
        if name.startswith("noh") or name in DISK:
            fields.extend(["rho_reference", *("v" + a + "_reference" for a in axes), "p_reference"])
        if name in DISK:
            fields.extend(["r", "specific_angular_momentum", "circular_velocity"])
        if rows.fieldnames != [*fields, "level", "dx"]:
            raise ValueError(f"wrong physical profile columns for {name}")
        for row in rows:
            if (None in row or None in row.values() or not all(math.isfinite(float(v)) for v in row.values())
                    or float(row["time"]) != physical_time(name) or min(float(row[k]) for k in ("rho", "p", "energy")) <= 0):
                raise ValueError("invalid physical cell")
            level = int(row["level"])
            dx = float(row["dx"])
            if level not in (0, 1) or dx != length / (width << level):
                raise ValueError("invalid physical level or spacing")
            spans = []
            stride = 2 >> level
            for axis in axes:
                pos = float(row[axis])
                origin = -2.5 if name in DISK and axis != "z" else 0.
                index = round((pos - origin) / dx - .5)
                extent = width * (aspect if axis == "x" else 1)
                if not 0 <= index < extent << level or pos != origin + (index + .5) * dx:
                    raise ValueError("misaligned physical cell")
                spans.append(range(index * stride, (index + 1) * stride))
            if name in ("double_mach_3d", "keplerian_disk_3d"):
                # Both initial conditions and their refinement tags are extruded in z.
                key = (spans[0].start, spans[1].start)
                state = tuple(float(v) for k, v in row.items() if k != "z")
                if float(row["vz"]) or columns.setdefault(key, state) != state:
                    raise ValueError("nonuniform physical column")
            for point in itertools.product(*spans):
                index = 0
                for coord in point:
                    index = index * side + coord
                if occupied[index]:
                    raise ValueError("overlapping physical cells")
                occupied[index] = 1
            count += 1
            refined += level
    if 0 in occupied or count != cells or refined != fine:
        raise ValueError("incomplete physical mesh")


def check_physical_state(state, name, width):
    axes = "xyz" if name.endswith("_3d") else "xy"
    cells, fine = int(state["cells"]), int(state["fine_cells"])
    ratio = 2**len(axes)
    gamma = 1.4 if name.startswith("implosion") or name in MACH else 5 / 3
    aspect = 4 if name in MACH else 1
    if (state["case"] != name or state["order"] != "1" or float(state["t"]) != physical_time(name) or
            not math.isclose(float(state["gamma"]), gamma) or
            any(int(state["n" + axis]) != width * (aspect if axis == "x" else 1) for axis in axes) or
            not all(math.isfinite(float(v)) for k, v in state.items() if k != "case") or
            not 0 < fine < cells or (cells - aspect * width**len(axes))*ratio != fine*(ratio - 1) or
            int(state["steps"]) <= 0 or int(state["updates"]) != cells * int(state["steps"]) or
            min(float(state[k]) for k in ("rho_min", "p_min", "mass", "energy")) <= 0):
        raise ValueError("invalid physical state or mesh")
    if name in MACH:
        top = 1 / 6 + (1 + 20 * float(state["t"])) / math.sqrt(3)
        if not math.isclose(float(state["shock_top_x"]), top, rel_tol=1.e-9) or float(state["work"]):
            raise ValueError("invalid moving shock boundary")
        if name.endswith("_3d") and (float(state["max_abs_vz"]) or float(state["max_z_density_jump"])):
            raise ValueError("unexpected transverse Mach variation")
    if name in DISK:
        if (not all(float(state[k]) > 0 for k in ("angular_momentum", "rho_l1", "velocity_l1",
                                                  "pressure_linf", "circular_speed_l1")) or
                not float(state["work"]) or not float(state["angular_change"]) or
                any("gravity_impulse_" + a not in state for a in "xy")):
            raise ValueError("missing Keplerian source or spreading diagnostics")
        if name.endswith("_3d") and (float(state["max_abs_vz"]) or float(state["max_z_density_jump"])):
            raise ValueError("unexpected transverse disk variation")
    if name in RT:
        # Constant vertical gravity in a closed box, periodic horizontally.
        impulse = -.5 * float(state["mass"]) * float(state["t"])
        if (not math.isclose(float(state["gravity_impulse"]), impulse, rel_tol=1.e-9) or
                "work" not in state or min(float(state["kinetic_y"]), float(state["max_abs_vy"])) <= 0):
            raise ValueError("invalid Rayleigh-Taylor source or perturbation")
    for key in ("mass", "energy", *("m" + axis for axis in axes)):
        scale = max(1., abs(float(state[key])), abs(float(state["boundary_" + key])))
        if abs(float(state[key + "_error"])) > 1.e-9 * scale:
            raise ValueError(f"physical {key} budget failure")
    for axis in axes:
        for side in ("0", "1"):
            for key in ("mass", "energy", "normal"):
                if axis + side + "_" + key not in state:
                    raise ValueError("missing face budget")


def check_disk(path, state, dimensions):
    # Use physical cell volumes on the five-unit box. FV1 need not conserve
    # angular momentum, so verify the measured change against the initial disk.
    angular = initial = mass = 0.
    with path.open() as stream:
        for row in csv.DictReader(stream):
            x, y, dx = (float(row[k]) for k in ("x", "y", "dx"))
            r = math.hypot(x, y)
            speed = r * (r * r + .01)**(-.75)
            specific = x * float(row["vy"]) - y * float(row["vx"])
            if (not math.isclose(r, float(row["r"]), rel_tol=1.e-14) or
                    not math.isclose(speed, float(row["circular_velocity"]), rel_tol=1.e-14) or
                    not math.isclose(specific, float(row["specific_angular_momentum"]), abs_tol=1.e-14, rel_tol=1.e-14)):
                raise ValueError("inconsistent disk coordinates or velocity")
            volume = dx**dimensions
            mass += volume * float(row["rho"])
            angular += volume * float(row["rho"]) * specific
            initial += volume * float(row["rho_reference"]) * (
                x * float(row["vy_reference"]) - y * float(row["vx_reference"]))
    if (not math.isclose(float(state["mass"]), mass, rel_tol=1.e-12) or
            not math.isclose(float(state["angular_momentum"]), angular, rel_tol=1.e-12) or
            abs(float(state["angular_change"]) - (angular - initial)) > 1.e-12 * abs(initial)):
        raise ValueError("disk angular momentum or mass differs from profile")


def check_vertical_energy(path, dimensions, cells, *values):
    # Sum the profile independently. Owner-local sums of positive terms
    # can round differently from one serial sum, even for identical fields.
    with path.open() as stream:
        energy = math.fsum(.5 * float(u["rho"]) * float(u["vy"])**2 * float(u["dx"])**dimensions
                           for u in csv.DictReader(stream))
    if not energy > 0 or any(not math.isclose(float(v), energy, rel_tol=cells * sys.float_info.epsilon)
                             for v in values):
        raise ValueError("vertical energy differs from the physical profile")


def compare_physical(args, root, name, width):
    flags = options(name, "physical", width)
    profiles = []
    for distributed in (False, True):
        folder = root / ("two" if distributed else "one")
        folder.mkdir()
        output = patches.run([*patches.command(args, distributed), *flags], folder)
        profiles.append(folder / f"{name}.csv")
        setup, state = fields(output, "problem="), fields(output, "case=")
        if distributed:
            work = tube_work(state, int(state["cells"]), True)
            for key in ("diagnostic_bytes", "diagnostic_buffers"):
                work[key] = int(state.pop(key))
        else:
            if state["localities"] != "1":
                raise ValueError("expected one physical owner")
            for key in (*TUBE_TRAFFIC, "diagnostic_bytes", "diagnostic_buffers"):
                del state[key]
            reference = setup, state
    differences = {key for key in reference[1].keys() | state.keys() if reference[1].get(key) != state.get(key)}
    if name == "rayleigh_taylor_3d":
        differences.discard("kinetic_y")  # Checked against the CSV below.
    if (differences or reference[0] != setup or setup["problem"] != name or
            not filecmp.cmp(*profiles, shallow=False)):
        raise ValueError(f"different physical profiles or budgets for {name}")
    check_physical_state(state, name, width)
    check_physical_profile(profiles[0], name, width, int(state["cells"]), int(state["fine_cells"]))
    if name in DISK:
        check_disk(profiles[0], state, 3 if name.endswith("_3d") else 2)
    if name in RT:
        check_vertical_energy(profiles[0], 3 if name.endswith("_3d") else 2, int(state["cells"]),
                              reference[1]["kinetic_y"], state["kinetic_y"])
    return dict(comparison="exact physical profiles and budgets", traffic=work, diagnostics=state)


def check_volume_moments(report, diagnostics, n, steps=11, *, sphere=False, line_peak=0.):
    if (report["backend"] != "cpu" or int(report["sites"]) != 2 or
            not n**3 < int(report["cells"]) < (2*n)**3 or
            8 * (int(report["cells"]) - n**3) != 7 * int(report["fine_cells"]) or
            not 0 < int(report["remote_mixed"]) <= int(report["remote_faces"]) or
            min(int(report[k]) for k in ("halo_bytes", "halo_packets", "report_bytes", "report_packets",
                                          "active_mixed")) <= 0):
        raise ValueError("missing mixed Cartesian moment work")
    if (any(int(diagnostics[k]) != n for k in ("nx", "ny", "nz")) or
            diagnostics["steps"] != report["steps"] or int(report["steps"]) != steps or
            not 0 <= float(diagnostics["energy_residual"]) < 1.e-8 or
            not 0 < float(diagnostics["radiation_integral"]) < math.inf or
            any(not 0 < float(diagnostics[k]) < math.inf if sphere else float(diagnostics[k]) != expected
                for k, expected in (("max_abs_Hz", float(f"{line_peak:.9g}")), ("max_z_energy_jump", 0.)))):
        raise ValueError("invalid Cartesian moment solution")


def check_axial_third(row):
    if any(float(row[k]) for k in ("Qxxy", "Qxxz", "Qxyz", "Qyyy", "Qyyz")):
        raise ValueError("transverse third moment")
    energy = float(row["E"])
    axial = [float(row[k]) for k in ("Hx", "Pxx", "Pyy", "Qxxx", "Qxyy")]
    if not energy:
        if any(axial):
            raise ValueError("nonzero moments in vacuum")
        return
    # Normalize before taking products so the bounds hold even in the tails.
    h, p, py, q, qy = (value / energy for value in axial)
    if (not all(abs(v) <= 1 + 3.e-13 for v in (h, p, py, q, qy)) or
            abs(2 * py - (1 - p)) > 2.e-14 or abs(2 * qy - (h - q)) > 3.e-13):
        raise ValueError("invalid axial moment symmetry")
    for sign in (-1, 1):
        if (1 + sign * h) * (p + sign * q) < (h + sign * p)**2 - 3.e-14:
            raise ValueError("unrealizable axial third moment")


def check_hydro_budget(state, mass, material, radiation, *, boundary=None):
    ratio = float(state["c_over_chat"])
    initial = float(state["initial_integral"])
    initial_mass = float(state["initial_mass"])
    if not (0 < initial < math.inf and 0 < initial_mass < math.inf):
        raise ValueError("invalid initial gas mass or total energy")
    if boundary:
        values = {key: float(state[key]) for key in
                  ("gas_left", "gas_right", "radiation_left", "radiation_right", "mass_left", "mass_right")}
        if not all(map(math.isfinite, values.values())):
            raise ValueError("invalid signed radiation or material transfer")
        # Transfers are positive into the domain. The radiation flux already
        # includes the reduced-speed transport factor, so weight only the state.
        initial = math.fsum((initial, values["gas_left"], values["gas_right"],
                             values["radiation_left"], values["radiation_right"]))
        initial_mass = math.fsum((initial_mass, values["mass_left"], values["mass_right"]))
        if boundary.startswith("pressure_tube"):
            if not values["radiation_left"] > 0 > values["radiation_right"]:
                raise ValueError("missing pressure tube radiation flux")
        elif (any(values[key] for key in ("gas_left", "radiation_left", "mass_left")) or
              min(values["gas_right"], values["mass_right"]) <= 0):
            raise ValueError("invalid shock wall or reservoir flux")
    # Radiation is printed with ten significant digits. Use the unrounded
    # CSV sum for the independent energy balance, including reduced c.
    if (not 1 <= ratio < math.inf or not 0 < min(mass, material, radiation) or
            not all(map(math.isfinite, (mass, material, radiation))) or
            not math.isclose(mass, initial_mass, rel_tol=1e-10) or
            not math.isclose(mass, float(state["mass_integral"]), rel_tol=1e-11) or
            not math.isclose(material, float(state["material_integral"]), rel_tol=1e-11) or
            not math.isclose(radiation, float(state["radiation_integral"]), rel_tol=5e-10) or
            not math.isclose(initial, material + ratio * radiation, rel_tol=1e-8)):
        raise ValueError("invalid Cartesian radiation hydrodynamics budget")


def check_hydro_profile(rows, name, width, state):
    if name.startswith("pressure_tube"):
        length, origin = 128, 0
    elif name in BOUNDARY_VOLUME:
        length, origin = 7e10, -3.5e10
    else:
        length, origin = (1024, -512) if name.startswith("advected") else (1, 0)
    dx = length / width
    count = 0
    # These solutions are planar. Check each transverse copy and integrate
    # the first row only, with the full cross section.
    strip = []
    for row in rows:
        if (None in row or None in row.values() or not all(math.isfinite(float(v)) for v in row.values())):
            raise ValueError("invalid Cartesian hydro fields")
        i = count % width
        for axis, index in zip("xyz", (i, count // width % width, count // width**2)):
            expected = origin + (index + .5) * dx
            # Shock positions undergo a round trip through code units.
            atol = 1e-14 * length if length == 7e10 else 0.
            if not math.isclose(float(row[axis]), expected, rel_tol=0, abs_tol=atol):
                raise ValueError("misaligned Cartesian hydro cell")
        data = tuple(value for key, value in row.items() if key not in ("y", "z"))
        if count < width:
            rho, vx, gas, e = (float(row[k]) for k in ("rho", "vx", "gas_energy", "E"))
            if (rho <= 0 or not gas > .5 * rho * vx**2 or e <= 0 or abs(float(row["Hx"])) > e or
                    any(float(row.get(k, 0)) for k in ("Hy", "Hz", "vy", "vz", "Pxy", "Pxz", "Pyz"))):
                raise ValueError("invalid planar gas or radiation state")
            if "Qxxx" in row:
                check_axial_third(row)
            strip.append((data, rho, gas, e))
        elif data != strip[i][0]:
            raise ValueError("inconsistent transverse hydro fields")
        count += 1
    if count != width**3 or all(s[1] == strip[0][1] for s in strip):
        raise ValueError("missing Cartesian hydro profile or density variation")
    totals = (math.fsum(s[k] for s in strip) * dx * length**2 for k in (1, 2, 3))
    check_hydro_budget(state, *totals, boundary=name if name in BOUNDARY_VOLUME else None)


def check_moving_cell(row):
    vx = float(row["vx"])
    if (float(row["rho"]) != 1 or float(row["vy"]) or float(row["vz"]) or
            not float(row["gas_energy"]) > .5 * vx * vx or
            not abs(float(row["Hx"])) <= float(row["E"]) or float(row["E"]) <= 0):
        raise ValueError("invalid Cartesian radiation or moving gas")
    return vx


def check_wall_residuals(serial, distributed):
    key = "energy_residual"
    if (any(not 0 <= float(s[key]) <= 1.e-12 for s in (serial, distributed)) or
            serial != {**distributed, key: serial[key]}):
        raise ValueError("inconsistent wall diagnostics")


def check_marshak_volume(state, radiation, heat):
    left, right, material = (float(state[k]) for k in ("boundary_left", "boundary_right", "material_integral"))
    if (not 0 < left < math.inf or not math.isfinite(right) or
            not math.isclose(radiation, float(state["radiation_integral"]), rel_tol=1.e-9) or
            not math.isclose(heat, material, rel_tol=1.e-12) or
            not math.isclose(radiation + heat, 2.e-12 + left + right, rel_tol=1.e-10)):
        raise ValueError("invalid Marshak volume energy balance")


def check_source_diagnostics(serial, distributed):
    # This sum includes a rounded partial contribution from each remote owner.
    a, b = (float(s["source_integral"]) for s in (serial, distributed))
    if not max(abs(a - b), abs(a - 4500), abs(b - 4500)) <= math.ulp(4500.):
        raise ValueError("inconsistent Su-Olson dose")
    check_wall_residuals(serial, dict(distributed, source_integral=serial["source_integral"]))


def check_su_volume(state, radiation, heat):
    # Reflecting x faces and periodic transverse faces. The 0.5-wide source is on until t=10.
    if (float(state["boundary_left"]) != 0 or float(state["boundary_right"]) != 0 or
            not abs(float(state["source_integral"]) - 4500) <= math.ulp(4500.) or
            not math.isclose(radiation, float(state["radiation_integral"]), rel_tol=1.e-9) or
            not math.isclose(heat, float(state["material_integral"]), rel_tol=1.e-12) or
            not math.isclose(radiation + heat, 4500 + 27000 * 2.e-10, rel_tol=1.e-12)):
        raise ValueError("invalid Su-Olson volume energy balance")


def check_sphere_ledger(state, energy):
    source, escape = (float(state[k]) for k in ("source_integral", "escape_integral"))
    if (not 0 <= escape < source < math.inf or
            not math.isclose(energy, float(state["radiation_integral"]), rel_tol=1e-9) or
            not math.isclose(energy * float(state["c_over_chat"]), source - escape, rel_tol=1e-12)):
        raise ValueError("inconsistent emitting volume balance")


def check_equilibrium_volume(state, energy, stop):
    initial, source, escape = (float(state[k]) for k in ("initial_integral", "source_integral", "escape_integral"))
    # Six analytic reservoirs allow a signed net flux. Initial radiation is already RSLA weighted.
    if (not 0 < initial < math.inf or not math.isclose(source, .01 * stop, abs_tol=1e-12, rel_tol=0) or
            not math.isclose(energy, float(state["radiation_integral"]), rel_tol=1e-9) or
            not abs(float(state["c_over_chat"]) * energy - initial + escape - source) < 1e-8 or
            not 0 <= float(state["energy_residual"]) < 1e-10):
        raise ValueError("inconsistent Cartesian equilibrium sphere balance")


def check_optical_budget(state, energy):
    # A unit pulse, no ongoing source. The initial integral includes c/chat.
    ratio = float(state["c_over_chat"])
    initial = float(state["initial_integral"])
    escape = float(state["escape_integral"])
    if (not 1 <= ratio < math.inf or not math.isclose(initial, ratio, rel_tol=1e-13) or
            float(state["source_integral"]) != 0 or not 0 <= escape < initial or
            not math.isclose(energy, float(state["radiation_integral"]), rel_tol=1e-9) or
            not math.isclose(energy * ratio + escape, initial, rel_tol=1e-12) or
            not 0 <= float(state["energy_residual"]) < 1e-10):
        raise ValueError("inconsistent optical pulse budget")


def check_optical_cell(row, index, width, line_degree=0):
    e = float(row["E"])
    if not math.hypot(*(float(row["H" + axis]) for axis in "xyz")) <= e * (1 + 1e-12):
        raise ValueError("invalid optical flux")
    for axis, i in zip("xyz", (index % width, index // width % width, index // width**2)):
        if not math.isclose(float(row[axis]), (i + .5) * (4 / width) - 2, abs_tol=1e-14):
            raise ValueError("misplaced optical cell")
    # The native M2/M3 angular closure can leave roundoff along a uniform line.
    limit = math.ulp(e) if line_degree in (2, 3) and e > 0 else 0.
    if line_degree and abs(float(row["Hz"])) > limit:
        raise ValueError("axial transport in a periodic line source")


def check_sphere_cell(row, index, width, *, equilibrium=False):
    radius = 1 if equilibrium else 2
    for axis, i in zip("xyz", (index % width, index // width % width, index // width**2)):
        if not math.isclose(float(row[axis]), (i + .5) * (2 * radius / width) - radius, abs_tol=1e-14):
            raise ValueError("misplaced emitting sphere cell")
    e = float(row["E"])
    h = math.hypot(*(float(row["H" + axis]) for axis in "xyz"))
    if (not 0 <= float(row["rho"]) <= (0 if equilibrium else 1) or
            (equilibrium and e <= 0) or h > e * (1 + 1e-12) or
            any(float(row[key]) for key in ("vx", "vy", "vz", "gas_energy"))):
        raise ValueError("invalid emitting medium or moment vector")


def check_thermal_cell(row, index, width):
    side = 5.e14
    radius2 = 0.
    for axis, i in zip("xyz", (index % width, index // width % width, index // width**2)):
        x = side * ((i + .5) / width - .5)
        if not math.isclose(float(row[axis]), x, rel_tol=1.e-13):
            raise ValueError("misplaced thermal sphere cell")
        radius2 += x * x
    # The W12 B2 octree refines the core only. Its interface is inside
    # the dense sphere, so every base cell has a single physical density.
    density = 3.e-11 if radius2 <= (2.e14)**2 else 3.e-21
    energy = float(row["E"])
    flux = math.hypot(*(float(row["H" + axis]) for axis in "xyz"))
    if (not math.isclose(float(row["rho"]), density, rel_tol=1.e-13) or
            any(float(row[k]) for k in ("vx", "vy", "vz")) or
            not 0 < float(row["gas_energy"]) < math.inf or not 0 < energy < math.inf or
            not flux <= energy * (1 + 1.e-10)):
        raise ValueError("invalid static Cartesian thermal gas or radiation")


def check_thermal_budget(state, name, radiation, heat, stop):
    # Heating supplies 10^38 erg/s shared by all central leaves. Escape is
    # already time integrated. Only stored radiation carries the RSLA factor.
    power = 1.e38 if name.startswith("ensman_heating_") else 0.
    initial, source, escape = (float(state[k]) for k in ("initial_integral", "source_integral", "escape_integral"))
    ratio = float(state["c_over_chat"])
    if (not 0 < initial < math.inf or not 0 < escape < math.inf or
            not math.isclose(source, power * stop, rel_tol=1.e-12) or
            not math.isclose(radiation, float(state["radiation_integral"]), rel_tol=1.e-9) or
            not math.isclose(heat + ratio * radiation + escape, initial + source, rel_tol=1.e-12)):
        raise ValueError("inconsistent Cartesian thermal energy balance")


def plane_shape(name, width):
    if name.startswith("line_source"):
        return width, 4., 4., "r"
    if name.startswith("crossing_beams"):
        return 4 * width, 1., 4., "E_rays"
    return (3 * width + 2) // 5, 1., .6, "chi"


def check_plane_profile(rows, name, width, cells):
    ny, lx, ly, ref = plane_shape(name, width)
    degree = int(name[-1])
    columns = "x,y,E,Fx,Fy,Pxx,Pxy,Pyy"
    if degree >= 3:
        columns += ",Qxxx,Qxxy,Qxyy,Qyyy"
    if degree == 4:
        columns += ",Rxxxx,Rxxxy,Rxxyy,Rxyyy,Ryyyy"
    if rows.fieldnames != (columns + "," + ref + ",level,dx,dy").split(","):
        raise ValueError("wrong planar moment columns")
    # Mark the finest subcells of every leaf. Equal areas alone do not rule
    # out a repeated fine cell and a matching hole across an owner cut.
    covered = bytearray(4 * width * ny)
    energy = count = 0
    for row in rows:
        if None in row or not all(v is not None and math.isfinite(float(v)) for v in row.values()):
            raise ValueError("invalid planar leaf")
        level = int(row["level"])
        if level not in (0, 1):
            raise ValueError("wrong planar level")
        dx, dy = lx / (width << level), ly / (ny << level)
        x, y = float(row["x"]), float(row["y"])
        e = float(row["E"])
        if (float(row["dx"]) != dx or float(row["dy"]) != dy or e < 0 or
                math.hypot(float(row["Fx"]), float(row["Fy"])) > e * (1 + 1.e-10)):
            raise ValueError("wrong planar size or flux")
        if ref != "E_rays":
            x += lx / 2
            y += ly / 2
        i, j = round(x / dx - .5), round(y / dy - .5)
        if (not 0 <= i < width << level or not 0 <= j < ny << level or
                abs(x / dx - i - .5) > 1.e-12 or abs(y / dy - j - .5) > 1.e-12):
            raise ValueError("misaligned planar leaf")
        span = 2 >> level
        start = (j * 2 * width + i) * span
        for a in range(span):
            for b in range(span):
                index = start + a * 2 * width + b
                if covered[index]:
                    raise ValueError("overlapping planar leaves")
                covered[index] = 1
        energy += e * dx * dy
        count += 1
    if count != cells or not width * ny < count < len(covered) or 0 in covered or not energy > 0:
        raise ValueError("incomplete or unmixed planar mesh")
    return energy


def check_plane_budget(state, name, energy):
    line = name.startswith("line_source")
    crossing = name.startswith("crossing_beams")
    marker = "outside_front" if line else "ray_L1" if crossing else "downstream_center_E"
    start, incoming, outgoing, absorbed, lost = (float(state[k]) for k in
        ("initial_energy", "incoming", "outgoing", "absorbed", "underflow_energy"))
    if (not all(math.isfinite(float(x)) for x in state.values()) or
            min(outgoing, absorbed, lost, float(state[marker])) < 0 or
            abs(start - int(line)) > 1.e-12 or (incoming != 0 if line else incoming <= 0) or
            (absorbed != 0 if line or crossing else absorbed <= 0) or
            not math.isclose(float(state["energy"]), energy, rel_tol=1.e-12) or
            abs(energy + outgoing + absorbed + lost - start - incoming) >= 1.e-9 * (start + incoming) or
            not 0 <= float(state["energy_residual"]) < 1.e-9):
        raise ValueError("invalid signed planar radiation budget")


def compare_plane_optics(args, root, name, width, threshold):
    flags = options(name, "rad", width, threshold)
    degree = int(name[-1])
    ny = plane_shape(name, width)[0]
    for distributed in (False, True):
        folder = root / ("two" if distributed else "one")
        folder.mkdir()
        output = patches.run([*patches.command(args, distributed), *flags], folder)
        setup, state = fields(output, "problem="), fields(output, "steps=")
        mesh, traffic = fields(output, "amr "), fields(output, "localities=")
        steps, cells = int(state["steps"]), int(mesh["cells"])
        if (setup["problem"] != name or setup["order"] != "1" or int(setup["width"]) != width or
                int(state["angular_degree"]) != degree or (int(state["nx"]), int(state["ny"])) != (width, ny) or
                mesh["dimensions"] != "2" or mesh["layout"] != "octree" or mesh["finest_level"] != "1" or
                mesh["layout_changes"] != "0" or mesh["stepping"] != "synchronized" or steps <= 1 or
                int(mesh["fine_steps"]) != steps or int(mesh["cell_updates"]) != steps * cells or
                int(traffic["localities"]) != 1 + distributed or int(traffic["mixed_faces"]) <= 0):
            raise ValueError("wrong planar launch or work")
        path = folder / (name + ".csv")
        if not distributed:
            if any(int(traffic[k]) for k in traffic if k not in ("localities", "mixed_faces")):
                raise ValueError("expected a single planar owner")
            serial, topology, reference, mixed = state, mesh, path, traffic["mixed_faces"]
            continue
        remote = int(traffic["remote_cells"])
        columns = (4, 6, 10, 15)[degree - 1]
        # One job, one reply with twelve summary doubles and only the
        # requested CSV projection of the remote leaves.
        transfer = len(name) + 14 + 60 + 8 * (12 + columns * remote)
        if (not 0 < remote < cells or int(traffic["remote_updates"]) != remote * steps or
                not 0 < int(traffic["remote_active_mixed_faces"]) <= int(traffic["remote_mixed_faces"]) <= int(mixed)
                or traffic["mixed_faces"] != mixed or int(traffic["validation_reductions"]) != steps + 1 or
                int(traffic["halo_buffers"]) != 2 * steps or int(traffic["halo_bytes"]) <= 0 or
                int(traffic["transfer_buffers"]) != 2 or int(traffic["transfer_bytes"]) != transfer):
            raise ValueError("missing planar remote work or incorrect traffic")
        if mesh != topology or not filecmp.cmp(reference, path, shallow=False):
            raise ValueError("planar topology or moment field changed with placement")
        with path.open(newline="") as stream:
            energy = check_plane_profile(csv.DictReader(stream), name, width, cells)
        for ledger in (serial, state):
            check_plane_budget(ledger, name, energy)
        for key in ("nx", "ny", "steps", "angular_degree"):
            if serial[key] != state[key]:
                raise ValueError("planar controls changed with placement")
    return dict(comparison="exact mixed planar moment fields", traffic=traffic, mesh=mesh,
                diagnostics=state, serial=serial)


def check_light_budget(state, energy, crossing, pair=False):
    xl, xh, yl, yh, absorbed, lost = (float(state[k]) for k in
        ("boundary_xlo", "boundary_xhi", "boundary_ylo", "boundary_yhi",
         "absorbed_integral", "underflow_integral"))
    # The four signed boundary fluxes already include the reduced-light factor.
    expected = math.fsum((xl, xh, yl, yh, -absorbed, -lost))
    ratio = float(state["c_over_chat"])
    if (not all(math.isfinite(float(x)) for x in state.values()) or ratio < 1 or
            float(state["initial_integral"]) != 0 or energy <= 0 or
            min(absorbed, lost) < 0 or xh > 0 or
            (crossing and (xl or xh or absorbed or yl <= 0 or yh > 0)) or
            (not crossing and xl <= 0) or
            # At this early time the paired beams enter at both y faces.
            (pair and min(yl, yh) <= 0) or
            (not (pair or crossing) and (yl or yh)) or
            not math.isclose(energy, float(state["radiation_integral"]), rel_tol=1.e-9) or
            not math.isclose(energy * ratio, expected, rel_tol=1.e-10) or
            abs(float(state["energy_residual"])) >= 1.e-8):
        raise ValueError("invalid Cartesian beam or shadow energy budget")


def light_profile(rows, shape, crossing, degree):
    columns = ["x", "y", "z", "E", "Hx", "Hy", "Hz"]
    if degree >= 2:
        columns += "Pxx Pxy Pxz Pyy Pyz".split()
    if degree >= 3:
        columns += "Qxxx Qxxy Qxxz Qxyy Qxyz Qyyy Qyyz".split()
    if degree == 4:
        columns += "Rxxxx Rxxxy Rxxxz Rxxyy Rxxyz Rxyyy Rxyyz Ryyyy Ryyyz".split()
    if rows.fieldnames != columns:
        raise ValueError("wrong Cartesian optical columns")
    nx, ny, nz = shape
    length = (1., 4., 1.) if crossing else (1., .6, .6)
    spacing = tuple(a / n for a, n in zip(length, shape))
    origin = (0., 0., 0.) if crossing else (-.5, -.3, -.3)
    count = energy = 0
    for row in rows:
        if None in row or not all(v is not None and math.isfinite(float(v)) for v in row.values()):
            raise ValueError("invalid Cartesian optical cell")
        indices = count % nx, count // nx % ny, count // (nx * ny)
        for axis, i, x0, h in zip("xyz", indices, origin, spacing):
            if float(row[axis]) != x0 + (i + .5) * h:
                raise ValueError("misaligned Cartesian optical profile")
        e = float(row["E"])
        if e < 0 or math.hypot(*(float(row["H" + k]) for k in "xyz")) > (1 + 1.e-10) * e:
            raise ValueError("invalid Cartesian optical flux")
        energy += e
        count += 1
    if count != nx * ny * nz:
        raise ValueError("incomplete Cartesian optical output")
    return energy * math.prod(spacing)


def compare_volume_optics(args, root, name, width, threshold):
    crossing = name.startswith("crossing_beams")
    m = (3 * width + 2) // 5
    shape = (width, 4 * width, width) if crossing else (width, m, m)
    # Two illuminated 2x2x2 tiles in crossing beams, or one axial
    # strip through the centre of the cloud in the shadow controls.
    tagged = 16 if crossing else width * 4
    degree = int(name[-1])
    flags = options(name, "rad", width, threshold)
    for distributed in (False, True):
        folder = root / ("two" if distributed else "one")
        folder.mkdir()
        output = patches.run([*patches.command(args, distributed), *flags], folder)
        setup, state = fields(output, "problem="), fields(output, "nx=")
        state.update(fields(output, "initial_integral="))
        report = fields(output, f"volume_m{degree} ")
        steps = int(state["steps"])
        if (setup["problem"] != name or setup["order"] != "1" or float(setup["final_time"]) != .04 or
                report["backend"] != "cpu" or int(report["sites"]) != distributed + 1 or
                steps != 3 or int(report["steps"]) != steps or float(state["c_over_chat"]) != 1 or
                tuple(int(state["n" + k]) for k in "xyz") != shape or
                int(report["cells"]) != math.prod(shape) + 7 * tagged or int(report["fine_cells"]) != 8 * tagged):
            raise ValueError("wrong Cartesian optical geometry or controls")
        counters = ("remote_faces", "remote_mixed", "active_mixed",
                    "halo_bytes", "halo_packets", "report_bytes", "report_packets")
        if not distributed:
            if any(int(report[k]) for k in counters):
                raise ValueError("expected one Cartesian optical owner")
            serial = state
        elif (min(int(report[k]) for k in counters) <= 0 or int(report["remote_mixed"]) > int(report["remote_faces"])
              or int(report["active_mixed"]) > steps * int(report["remote_mixed"]) or
              int(report["halo_packets"]) != 2 * steps or
              int(report["halo_bytes"]) % (8 * (4, 6, 10, 15)[degree - 1])):
            raise ValueError("missing Cartesian optical flux exchange")
    expected = {name + ".csv"} | {f"{name}.{s}.slices.csv" for s in range(steps + 1)}
    if (any({p.name for p in (root / site).iterdir()} != expected for site in ("one", "two")) or
            any(not filecmp.cmp(root / "one" / f, root / "two" / f, shallow=False) for f in expected)):
        raise ValueError("different Cartesian optical fields or slices")
    with (folder / (name + ".csv")).open(newline="") as stream:
        energy = light_profile(csv.DictReader(stream), shape, crossing, degree)
    for ledger in (serial, state):
        check_light_budget(ledger, energy, crossing, name.startswith("double_shadow"))
    for key in ("radiation_integral", "max_abs_Hz", "max_z_energy_jump"):
        if serial[key] != state[key]:
            raise ValueError("Cartesian optical field diagnostic changed with placement")
    return dict(comparison="exact optical volume and slices", traffic=report, diagnostics=state, serial=serial)


def check_shell_traffic(name, steps, report):
    # The regular halos contain the moments and six gas fields. Shock
    # flags travel separately, with trailing zero words omitted per peer.
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests"))
    try:
        from check_amr_volume_shell import shock_traffic
    finally:
        sys.path.pop(0)
    extra_bytes, extra_packets = shock_traffic(name, "octree", 2)
    degree = int(name[-1])
    ghosts = int(report["ghost_cells"])
    halos = 8 * ((degree + 1)**2 + 6) * steps * ghosts
    if (ghosts <= 0 or int(report["fine_cells"]) != 64 or report["resident_cells"] != report["cells"] or
            int(report["halo_packets"]) != 2 * steps + extra_packets or int(report["reductions"]) != 2 + 2 * steps or
            int(report["halo_bytes"]) != halos + extra_bytes or
            int(report["active_mixed"]) > int(report["remote_mixed"]) * steps):
        raise ValueError("wrong Cartesian shell traffic or mesh")


def check_shell_profile(rows, name, width, stop, steps, report, ledgers):
    dust = name.startswith("dusty")
    dx = (8 * DUST_RADIUS if dust else 2.e13) / width
    source = DUST_POWER * stop * DUST_RADIUS / 2.e5 if dust else 0.
    mass = material = radiation = 0.
    count = 0
    for row in rows:
        if None in row or None in row.values() or not all(math.isfinite(float(v)) for v in row.values()):
            raise ValueError("invalid Cartesian shell row")
        for d, key in enumerate("xyz"):
            i = (count // width**d) % width
            if not math.isclose(float(row[key]), (i + .5 - width / 2) * dx, rel_tol=1e-12):
                raise ValueError("wrong Cartesian shell cell position")
        e, rho, gas = (float(row[k]) for k in ("E", "rho", "gas_energy"))
        speed2 = sum(float(row["v" + d])**2 for d in "xyz")
        if (min(e, rho) <= 0 or gas <= .5 * rho * speed2 or
                math.hypot(*(float(row["H" + d]) for d in "xyz")) > e * (1 + 1e-10)):
            raise ValueError("invalid Cartesian shell state")
        mass += rho
        radiation += e
        material += gas
        count += 1
    if count != width**3 or width != 10:
        raise ValueError("wrong Cartesian shell grid size")
    check_shell_traffic(name, steps, report)
    volume = dx**3
    faces = ("xlo", "xhi", "ylo", "yhi", "zlo", "zhi")
    for ledger in ledgers:
        check_volume_moments(report, ledger, width, steps, sphere=True)
        x = {k: float(v) for k, v in ledger.items()}
        if (not all(map(math.isfinite, x.values())) or min(x["floor_mass"], x["floor_energy"]) < 0 or
                not math.isclose(x["source_integral"], source, rel_tol=3e-12) or
                not dust and (x["floor_mass"] or x["floor_energy"]) or
                any(x["radiation_" + side] >= 0 for side in faces)):
            raise ValueError("wrong shell source, floor or radiation boundary")
        inward = {k: math.fsum(x[k + "_" + side] for side in faces) for k in ("gas", "mass", "radiation")}
        total = x["initial_integral"] + source + x["floor_energy"] + inward["gas"] + inward["radiation"]
        if (not math.isclose(x["initial_mass"] + x["floor_mass"] + inward["mass"], mass * volume, rel_tol=3e-12) or
                not math.isclose(x["mass_integral"], mass * volume, rel_tol=3e-12) or
                not math.isclose(x["material_integral"], material * volume, rel_tol=3e-12) or
                not math.isclose(x["radiation_integral"], radiation * volume, rel_tol=6e-9) or
                not math.isclose(total, (material + radiation) * volume, rel_tol=3e-12)):
            raise ValueError("Cartesian shell profile disagrees with signed budgets")


def compare_volume_moments(args, root, name, width, *threshold):
    flags = options(name, "rad", width, *threshold)
    shell = name in SHELL_VOLUME
    hydro = name in HYDRO_VOLUME
    optical = name in OPTICAL_VOLUME
    line = name in LINE_VOLUME
    equilibrium = name in EQUILIBRIUM_VOLUME
    thermal = name in THERMAL_VOLUME
    sphere = name in SPHERE_VOLUME or equilibrium or thermal
    wall = name in WALL_VOLUME
    source = name in SOURCE_VOLUME
    for distributed in (False, True):
        folder = root / ("two" if distributed else "one")
        folder.mkdir()
        output = patches.run([*patches.command(args, distributed), *flags], folder)
        setup, state = fields(output, "problem="), fields(output, "nx=")
        report = fields(output, f"volume_{name[-2:]} ")
        if shell:
            state.update(fields(output, "initial_integral="))
        if wall or sphere or optical or hydro:
            prefix = "initial_integral=" if thermal or equilibrium or optical or hydro else "source_integral=" if source or sphere else "boundary_left="
            state.update(fields(output, prefix))
            if name in BOUNDARY_VOLUME:
                state.update(fields(output, "gas_left="))
        if not distributed:
            # Matching field files cannot distinguish two identical distributed launches.
            if (report["backend"] != "cpu" or int(report["sites"]) != 1 or
                    report["steps"] != state["steps"] or
                    any(int(report[k]) for k in ("remote_faces", "remote_mixed", "active_mixed",
                                                 "halo_bytes", "halo_packets", "report_bytes", "report_packets"))):
                raise ValueError(f"invalid serial Cartesian moment reference for {name}")
            reference = setup, state
            mesh = report["cells"], report["fine_cells"], report["corrected"]
    # Wall energy is summed per owner, with remote terms rounded to double.
    # Check both residuals and retain the raw values, even when the fields match.
    serial = reference[1]
    if source:
        check_source_diagnostics(serial, state)
    elif wall or sphere:
        check_wall_residuals(serial, state)
    stop = 250 if thermal else .20 if optical else .15 if name in SPHERE_VOLUME else 11.125 if source else .25 if wall else .06
    if shell:
        stop = 4.e-6 if name.startswith("dusty") else 100.
    elif name in BOUNDARY_VOLUME:
        stop = 1.2e-10 if name.startswith("pressure_tube") else .06
    elif hydro:
        stop = 1e-9 if name.startswith("advected") else .026
    if (setup["problem"] != name or setup["order"] != "1" or float(setup["final_time"]) != stop or
            reference[0] != setup or (not (wall or sphere or shell) and serial != state) or mesh != (report["cells"], report["fine_cells"], report["corrected"])):
        raise ValueError(f"different Cartesian moment diagnostics for {name}")
    steps = 2 if thermal else 5 if optical else 3 if hydro or equilibrium else 4 if sphere else 34 if source else 23 if wall else 11
    if optical:
        if (int(report["cells"]) != (3072 if line else 2176) or int(report["halo_packets"]) != 2 * steps or
                float(state["escape_integral"]) != 0):
            raise ValueError("wrong optical mesh, communication or early vacuum loss")
    if thermal or equilibrium:
        fields_per_cell = (int(name[-1]) + 1)**2
        if (int(report["cells"]) != 2176 or int(report["fine_cells"]) != 512 or
                int(report["halo_packets"]) != 2 * steps or int(report["halo_bytes"]) != 517 * steps * fields_per_cell * 8):
            raise ValueError("unexpected Cartesian sphere mesh or halo traffic")
    paths = {p.name for p in folder.iterdir()}
    if (name + ".csv" not in paths or not any(p.endswith(".slices.csv") for p in paths) or
            paths != {p.name for p in (root / "one").iterdir()} or
            any(not filecmp.cmp(root / "one" / p, folder / p, shallow=False) for p in paths)):
        raise ValueError(f"different Cartesian volume or slices for {name}")
    if shell:
        # Finest spacing is half a base cell, and the 3D light CFL is 0.8 / 3.
        steps = 6 if name.startswith("dusty") else 12
        keys = ("nx", "ny", "nz", "steps", "radiation_integral", "max_z_energy_jump", "max_abs_Hz", "c_over_chat")
        if any(serial[k] != state[k] for k in keys):
            raise ValueError("different Cartesian shell diagnostics")
    if name in GRAY_VOLUME or wall or sphere or optical or hydro or shell:
        interval = 1 if shell else 2 if sphere or optical or hydro else 5
        expected = {name + f".{step}.slices.csv" for step in (*range(0, steps, interval), steps)}
        if paths != expected | {name + ".csv"} or float(state["c_over_chat"]) != 1:
            raise ValueError("incomplete Cartesian exchange output")
    with (folder / (name + ".csv")).open() as stream:
        rows = csv.DictReader(stream)
        pressure = [] if name.endswith("_m1") else "Pxx Pxy Pxz Pyy Pyz".split()
        third = "Qxxx Qxxy Qxxz Qxyy Qxyz Qyyy Qyyz".split() if name.endswith(("_m3", "_m4")) else []
        fourth = "Rxxxx Rxxxy Rxxxz Rxxyy Rxxyz Rxyyy Rxyyz Ryyyy Ryyyz".split() if name.endswith("_m4") else []
        gas = [] if optical else ["rho", "vx", "vy", "vz", "gas_energy"]
        if rows.fieldnames != ["x", "y", "z", "E", "Hx", "Hy", "Hz", *pressure, *third, *fourth, *gas]:
            raise ValueError("wrong Cartesian moment columns")
        if shell:
            check_shell_profile(rows, name, width, stop, steps, report, (serial, state))
            return dict(comparison="exact Cartesian shell volume and slices", traffic=report,
                        diagnostics=state, serial=serial)
        if hydro:
            check_hydro_profile(rows, name, width, state)
            check_volume_moments(report, state, width, steps)
            return dict(comparison="exact Cartesian hydro fields and slices", traffic=report, diagnostics=state)
        count = 0
        energy = momentum = heat = line_peak = 0.
        line_degree = int(name[-1]) if line else 0
        changed = False
        for row in rows:
            if (None in row or None in row.values() or not all(math.isfinite(float(v)) for v in row.values())
                    or float(row["E"]) < 0):
                raise ValueError("invalid Cartesian moment output")
            if optical:
                check_optical_cell(row, count, width, line_degree)
                if line:
                    line_peak = max(line_peak, abs(float(row["Hz"])))
                    if count % width**2 == 0:
                        plane = hashlib.sha256()
                    plane.update(repr(tuple(v for k, v in row.items() if k != "z")).encode())
                    if (count + 1) % width**2 == 0:
                        if count + 1 == width**2:
                            first = plane.digest()
                        elif plane.digest() != first:
                            raise ValueError("nonuniform optical line planes")
                energy += float(row["E"])
                changed |= float(row["Hx"]) != 0 and float(row["Hy"]) != 0
            elif thermal:
                check_thermal_cell(row, count, width)
                energy += float(row["E"])
                heat += float(row["gas_energy"])
            elif sphere:
                check_sphere_cell(row, count, width, equilibrium=equilibrium)
                energy += float(row["E"])
                changed |= 0 < float(row["rho"]) < 1
            elif (float(row["Hy"]) or float(row["Hz"]) or
                  (pressure and any(float(row[key]) for key in ("Pxy", "Pxz", "Pyz")))):
                raise ValueError("unexpected transverse moment")
            if name in GRAY_VOLUME:
                vx = check_moving_cell(row)
                changed |= abs(vx - .01) > 1.e-12
                energy += float(row["gas_energy"]) + float(row["E"])
                momentum += vx + float(row["Hx"])
            if wall:
                if source:
                    dx = 30 / width
                    for key, index in zip("xyz", (count % width, count // width % width, count // width**2)):
                        if float(row[key]) != (index + .5) * dx:
                            raise ValueError("misaligned Su-Olson Cartesian output")
                e, material = float(row["E"]), float(row["gas_energy"])
                if (min(e, material) <= 0 or abs(float(row["Hx"])) > e or
                        any(float(row[k]) for k in ("rho", "vx", "vy", "vz"))):
                    raise ValueError("invalid stationary slab volume")
                energy += e
                heat += material
            if third and not (sphere or optical):
                check_axial_third(row)
            count += 1
        if count != width**3:
            raise ValueError("incomplete Cartesian moment output")
        if name in GRAY_VOLUME and (not changed or
                not math.isclose(energy / count, .01015, rel_tol=1.e-11) or
                not math.isclose(momentum / count, .01, rel_tol=1.e-11)):
            raise ValueError("invalid Cartesian gas exchange or budget")
        if optical:
            if not changed:
                raise ValueError("stationary optical pulse")
            check_optical_budget(state, 64 * energy / count)
        elif thermal:
            cell_volume = (5.e14 / width)**3
            for ledger in (serial, state):
                check_thermal_budget(ledger, name, energy * cell_volume, heat * cell_volume, stop)
            state["serial_energy_residual"] = serial["energy_residual"]
        elif equilibrium:
            for ledger in (serial, state):
                check_equilibrium_volume(ledger, 8 * energy / count, stop)
            state["serial_energy_residual"] = serial["energy_residual"]
        elif sphere:
            if not changed:
                raise ValueError("missing restricted source cells")
            for ledger in (serial, state):
                check_sphere_ledger(ledger, 64 * energy / count)
            state["serial_energy_residual"] = serial["energy_residual"]
        if wall:
            if source:
                for ledger in (serial, state):
                    check_su_volume(ledger, 27000 * energy / count, 27000 * heat / count)
                state["serial_source_integral"] = serial["source_integral"]
            else:
                check_marshak_volume(state, energy / count, heat / count)
            state["serial_energy_residual"] = serial["energy_residual"]
    check_volume_moments(report, state, width, steps, sphere=sphere or name in POINT_VOLUME, line_peak=line_peak)
    return dict(comparison="exact Cartesian moment volume and slices", traffic=report, diagnostics=state)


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
        execute = patches.run if distributed else patches.run_serial
        output = execute([*patches.command(args, distributed), *flags], directory)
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
    wave = problem in ACOUSTIC
    standing = problem == "acoustic_standing"
    if wave:
        width, end, split = 128, 1, 631 if standing else 313
    else:
        width, end, split = (240, 6, 823) if problem == "leblanc" else TUBES[problem]
    saved = fields(output, f"PASS order={order} ")
    if (saved["layout"] != layout or saved["bitwise"] != "3" or
            not 0 < float(saved["checkpoint_time"]) < end or
            not 0 <= float(saved["conservation"]) < 5.e-12):
        raise ValueError(f"incomplete {layout} {problem} checkpoint comparison {saved}")

    history = ("steps", "updates", "regrids", "refined", "coarsened")
    remote = ("remote_cf_faces", "stage_bytes", "stage_packets")
    if wave:
        remote += ("remote_seam_faces", "remote_mixed_seam_faces")
    # The symmetric fan can have a fixed two-way cut. After the split,
    # three owners exchange same-level faces even when no level cut remains.
    stationary = (problem == "double_rarefaction" or standing) and layout == "octree"
    rows = {}
    for run, sites in (("one", 1), ("two", 2), ("two_to_one", 1), ("two_to_three", 3)):
        row = fields(logs[run], f"case={problem} ")
        rows[run] = row
        required = remote[:-1] if standing else remote
        if stationary and sites == 3:
            required = required[1:]
        if (row["amr"] != "1" or int(row["order"]) != order or int(row["sites"]) != sites or
                int(row["nx"]) != width or float(row["t"]) != end or int(row["steps"]) <= split or
                any(row[k] != rows["one"][k] or int(row[k]) < (0 if standing and k == "coarsened" else 1)
                    for k in history) or
                int(row["remote_cf_faces"]) < 0 or
                any((int(row[k]) <= 0 if sites > 1 else int(row[k]) != 0) for k in required)):
            raise ValueError(f"incomplete {layout} {problem} evolution in {run}")
        if wave:
            # Count actual coarse/fine exchanges across the periodic seam.
            # The standing crest can keep the seam entirely on one level.
            joint = int(row["remote_mixed_seam_faces"])
            if (int(row["mixed_faces"]) <= 0 or
                    not 0 <= joint <= min(int(row["remote_cf_faces"]), int(row["remote_seam_faces"])) or
                    any(not math.isfinite(float(row[k])) for k in ("phase_error", "amplitude_loss"))):
                raise ValueError(f"invalid periodic wave in {run}")
        if wave or problem in TUBES:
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
    # on three sites moves more cells unless the crest has stopped moving.
    migrated = int(rows["two_to_one"]["migrated"])
    full = int(rows["two"]["migrated"])
    resumed = int(rows["two_to_three"]["migrated"])
    if (int(rows["one"]["migrated"]) != 0 or not 0 <= migrated <= full or
            (not stationary and full == 0) or (problem == "leblanc" and migrated == 0) or
            resumed < migrated or (not standing and resumed == migrated)):
        raise ValueError(f"missing {layout} {problem} migration")
    return dict(evolution=rows["two"], checkpoint=saved, saved_migrations=migrated,
                three={key: rows["two_to_three"][key] for key in (*remote, "migrated")})


def compare_tube(args, root, problem):
    target = "acoustic" if problem in ACOUSTIC else "tubes" if problem in TUBES else "leblanc"
    suite = Path(__file__).resolve().parents[1] / "tests" / f"check_amr_{target}.py"
    work = root / problem
    select = ["--case", problem] if target != "leblanc" else []
    output = patches.run([sys.executable, "-B", suite, args.driver,
                          args.driver.with_name(f"compare_amr_{target}"), *select, "--launcher", args.launcher,
                          "--three", args.three, "--work", work], root)
    rejections = ("wrong_order", "wrong_problem" if select else "invalid_last_cell")
    if problem in ACOUSTIC:
        rejections = ("wrong_profile", "wrong_topology")
    for name in rejections:
        if fields(output, f"PASS rejected={name} ")["sites"] != "2":
            raise ValueError(f"missing distributed {problem} rejection for {name}")
    reports = {}
    for layout, order in (("patch", 1), ("octree", 2)):
        logs = {run: (work / layout / run / "run.log").read_text()
                for run in ("one", "two", "two_to_one", "two_to_three")}
        reports[layout] = tube_report(problem, output, logs, layout, order)
    comparison = ("exact wave fields and history" if problem in ACOUSTIC else
                  "exact fields, history and boundary fluxes")
    return dict(comparison=comparison, restarts=[1, 3], layouts=reports)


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


def gravity_rows(folder, label, sites, width):
    result = {}
    for site in range(sites):
        with (folder / f"{label}_amr_rank{site}.csv").open() as stream:
            reader = csv.reader(stream)
            if next(reader, []) != "level,i,j,k,x,y,z,h,rho,phi,gx,gy,gz,phi_exact,gx_exact,gy_exact,gz_exact".split(","):
                raise ValueError(f"wrong static field header for {label}")
            for row in reader:
                key = level, i, j, k = tuple(map(int, row[:4]))
                values = tuple(map(float, row[4:]))
                if level not in (0, 1) or key in result or len(values) != 13 or not all(map(math.isfinite, values)):
                    raise ValueError(f"invalid or duplicated {label} leaf {key}")
                n = width << level
                xyz = (i, j, k)
                if (not all(0 <= x < n for x in xyz) or values[3] != 1 / n or
                        level != int(all(n // 4 <= x < 3 * n // 4 for x in xyz)) or
                        values[:3] != tuple((x + .5) / n - .5 for x in xyz)):
                    raise ValueError(f"wrong {label} leaf geometry {key}")
                result[key] = values
    if len(result) != width**3 * 15 // 8:
        raise ValueError(f"incomplete {label} leaves")
    return result


def gravity_traffic(state):
    sent = int(state["remote_source"])
    if (int(state["localities"]) != 2 or not 0 < int(state["remote_coarse"]) < sent or
            int(state["remote_field"]) != sent or int(state["transfer_bytes"]) != 40 * sent or
            min(int(state[k]) for k in ("transfer_packets", "poisson_packets", "poisson_bytes")) <= 0):
        raise ValueError("missing remote gravity restriction or deposition")
    return {k: int(state[k]) for k in ("remote_source", "remote_field", "remote_coarse", "transfer_bytes",
                                      "transfer_packets", "poisson_bytes", "poisson_packets")}


def compare_static(outputs, name, width):
    variants = {"binary_potential": ("_single", "_oblique"), "gravity_prism": ("_cube", "_translated")}
    cases = {}
    for suffix in (*variants.get(name, ()), ""):
        label = name + suffix
        reference = None
        for sites, (folder, log) in enumerate(outputs, 1):
            state = fields(log, f"case={label} ")
            rows = gravity_rows(folder, label, sites, width)
            mass = math.fsum(row[4] * row[3]**3 for row in rows.values())
            if (int(state["localities"]) != sites or int(state["cells"]) != len(rows) or
                    int(state["fine_cells"]) != width**3 or int(state["auxiliary_width"]) != 2 * width or
                    int(state["degree"]) != 8 or not 0 <= float(state["residual"]) < 1e-9 or
                    not mass > 0 or not all(math.isclose(float(state[k]), mass, rel_tol=1e-12)
                                           for k in ("mass", "grid_mass"))):
                raise ValueError(f"invalid mixed gravity report for {label}")
            if reference is None:
                reference = rows
            else:
                if rows.keys() != reference.keys():
                    raise ValueError(f"changed {label} gravity leaves")
                for key, row in rows.items():
                    other = reference[key]
                    if (row[:5] != other[:5] or row[9:] != other[9:] or
                            not all(math.isclose(a, b, abs_tol=2e-12, rel_tol=2e-12)
                                    for a, b in zip(row[5:9], other[5:9]))):
                        raise ValueError(f"changed {label} potential or acceleration at {key}")
                cases[label] = gravity_traffic(state)
    return dict(comparison="mixed leaf gravity", traffic=cases)


def mms_work(name, state, width):
    fields_sent = {"mms_hydro": 6, "mms_radiation": 4, "mms_coupled": 10}[name]
    physical = fields_sent - int(name != "mms_radiation")
    steps = int(state["steps"])
    remote = int(state["remote_cells"])
    ghosts = int(state["ghost_cells"])
    cells = 15 * width**3 // 8
    reply = 60 + 8 * (7 + 2 * physical + fields_sent * remote)
    expected = dict(cells=cells, finest_level=1, fine_cells=width**3, cell_updates=cells*steps,
                    localities=2, resident_cells=cells, remote_updates=remote*steps,
                    halo_bytes=8*steps*fields_sent*ghosts, halo_buffers=2*steps,
                    report_bytes=reply, report_buffers=1, transfer_bytes=reply+14, transfer_buffers=2)
    if (steps < 2 or int(state["retries"]) or float(state["time"]) != .04 or
            not 0 < float(state["relative_l2"]) < 1 or not 0 < remote < cells or ghosts <= 0 or
            not 0 < int(state["remote_periodic"]) <= int(state["remote_faces"]) or
            not 0 < int(state["active_mixed"]) <= int(state["remote_mixed"])*steps or
            any(int(state[key]) != value for key, value in expected.items())):
        raise ValueError(f"incomplete manufactured solution work for {name}")
    return {key: int(state[key]) for key in (*expected, "active_mixed", "remote_cells", "remote_periodic",
                                            "remote_faces", "ghost_cells", "remote_mixed")}


def compare_manufactured(outputs, name, width):
    serial, remote = (fields(log, "steps=") for _, log in outputs)
    if (serial["steps"] != remote["steps"] or serial["dt_first"] != remote["dt_first"] or
            not math.isclose(float(serial["relative_l2"]), float(remote["relative_l2"]), rel_tol=5e-12)):
        raise ValueError(f"changed MMS time steps or error for {name}")
    traffic = mms_work(name, {**remote, **fields(outputs[1][1], "amr dimensions="),
                              **fields(outputs[1][1], "localities=")}, width)
    filename = name + ".csv"
    paths = [folder / filename for folder, _ in outputs]
    if not filecmp.cmp(*paths, shallow=False):
        raise ValueError(f"changed {name} leaf fields")
    with paths[0].open() as stream:
        rows = csv.DictReader(stream)
        count = fine = 0
        for row in rows:
            level = int(row["level"])
            if (level not in (0, 1) or not all(math.isfinite(float(x)) for x in row.values()) or
                    any(float(row[key]) <= 0 for key in ("rho", "Eg", "Er") if key in row)):
                raise ValueError(f"invalid {name} leaf")
            count += 1
            fine += level
    if (count, fine) != (traffic["cells"], traffic["fine_cells"]):
        raise ValueError(f"incomplete {name} leaf profile")
    return dict(comparison="exact", traffic=traffic, relative_l2=float(remote["relative_l2"]))


def particle_traffic(state):
    keys = ("remote_cells", "remote_poisson_cells", "remote_particles", "remote_particle_steps",
            "remote_clouds", "remote_mixed", "migrations", "cloud_bytes", "cloud_packets",
            "mesh_bytes", "mesh_packets", "migration_bytes", "migration_packets", "gravity_bytes",
            "gravity_buffers", "level_crossings", "periodic_crossings")
    counts = {k: int(state[k]) for k in keys}
    if (min(counts.values()) <= 0 or int(state["sites"]) != 2 or int(state["coarse_cells"]) != 448 or
            int(state["fine_cells"]) != 512 or int(state["aux_width"]) != 16 or
            counts["level_crossings"] != 18 or counts["periodic_crossings"] != 36 or
            counts["migration_bytes"] != 56*counts["migrations"] or
            not math.isclose(float(state["deposited_mass"]), .01, rel_tol=1e-12)):
        raise ValueError("incomplete particle migration or mixed cloud work")
    return counts


def compare_particles(outputs):
    serial, remote = (fields(log, "steps=") for _, log in outputs)
    steps = int(serial["steps"])
    for state in (serial, remote):
        if (steps < 2 or int(state["steps"]) != steps or float(state["time"]) != .24 or
                int(state["particles"]) != 216 or not 0 <= float(state["residual"]) <= 1.01e-11 or
                not math.isclose(float(state["mass"]), .01, abs_tol=1e-16, rel_tol=0.)):
            raise ValueError("bad particle budget")
    for cycle in range(steps+1):
        with contextlib.ExitStack() as stack:
            files = [stack.enter_context((folder / f"dark_matter.{cycle}.csv").open()) for folder, _ in outputs]
            tables = [csv.reader(stream) for stream in files]
            if any(next(table, []) != "id,time,a,mass,x,y,z,px,py,pz".split(",") for table in tables):
                raise ValueError("missing particle profile")
            count = 0
            for row1, row2 in zip(*tables, strict=True):
                if (len(row1) != 10 or len(row2) != 10 or int(row1[0]) != count or row1[:4] != row2[:4] or
                        any(not math.isfinite(float(x)) for x in row1 + row2) or
                        any(math.dist(tuple(map(float, row1[i:i+3])), tuple(map(float, row2[i:i+3]))) >= 2e-12
                            for i in (4, 7))):
                    raise ValueError(f"changed particle {count} at cycle {cycle}")
                count += 1
            if count != 216:
                raise ValueError(f"missing particles at cycle {cycle}")
    return dict(comparison="particle trajectories", steps=steps,
                traffic=particle_traffic(fields(outputs[1][1], "amr_dark_matter ")))


def compare_benchmark(args, root, name, width, threshold):
    flags = benchmark_options(name, width, threshold)
    outputs = []
    for parallel in (False, True):
        folder = root / ("distributed" if parallel else "serial")
        folder.mkdir()
        log = patches.run(patches.command(args, parallel) + flags, folder)
        outputs.append((folder, log))
    if name in STATIC_GRAVITY:
        return compare_static(outputs, name, width)
    if name in MANUFACTURED:
        return compare_manufactured(outputs, name, width)
    if name == "dark_matter":
        return compare_particles(outputs)
    return compare_parcels(outputs, width)


def parcel_work(state, width):
    remote = int(state["remote_cells"])
    fine = int(state["remote_fine_cells"])
    # Fixed W24 octree with four patches on the second locality. Burned parcels
    # are independent. A request and a profile reply are the only payloads.
    expected = dict(localities=2, cells=32, patches=8, fine_cells=16, restricted_cells=width,
                    remote_cells=16, remote_fine_cells=8, remote_restricted_cells=remote-fine//2,
                    halo_bytes=0, halo_buffers=0, transfer_buffers=2, transfer_bytes=21+6*4+8*16*remote)
    if (state["network"] != "aprox13" or int(state["steps"]) != 1 or
            any(int(state[key]) != value for key, value in expected.items()) or
            float(state["initial_mass"]) != 1e7 or float(state["mass"]) != 1e7 or
            not 0 < float(state["remote_heat"]) < float(state["heat"]) < math.inf):
        raise ValueError("incomplete remote parcel work")
    return expected


def compare_parcels(outputs, width):
    serial, remote = (fields(log, "steps=") for _, log in outputs)
    if serial != remote:
        raise ValueError("changed parcel totals")
    traffic = parcel_work({**remote, **fields(outputs[1][1], "amr dimensions="),
                           **fields(outputs[1][1], "localities=")}, width)
    for filename, n in (("nuclear_burn.csv", traffic["cells"]), ("nuclear_burn.restricted.csv", width)):
        paths = [folder / filename for folder, _ in outputs]
        if not filecmp.cmp(*paths, shallow=False):
            raise ValueError(f"changed {filename}")
        with paths[0].open() as stream:
            count = 0
            for row in csv.DictReader(stream):
                count += 1
                if (not all(math.isfinite(float(x)) for x in row.values()) or float(row["density"]) != 1e7 or
                        not math.isclose(math.fsum(float(row[f"X{k}"]) for k in range(13)), 1., abs_tol=1.e-12,
                                         rel_tol=0.)):
                    raise ValueError(f"invalid parcel state in {filename}")
        if count != n:
            raise ValueError(f"incomplete {filename}")
    return dict(comparison="exact", traffic=traffic, heat=float(remote["heat"]))


def rejection(args, root, name, distributed, reason=""):
    command = patches.command(args, distributed)
    if not distributed:
        command.append("--amr.distributed=true")
    width = 64 if (name in PULSES and name != CUBE_P1) or name in (*STATIONARY, *GRAY_SLAB, "leblanc") else 8
    if name == "radiation_diffusion":
        width = 16
    if name in PLANE_OPTICS or name in VOLUME_OPTICS:
        width = 20 if name in PLANE_OPTICS else 10
    command.extend([f"--run.problem={name}", "--amr.levels=1", "--output.enabled=false",
                    f"--grid.cellsPerAxis={width}", "--run.finalTime=.00001"])
    message = "Distributed AMR requires a patch problem and at least two HPX localities"
    if name in BENCHMARKS:
        order = 1 if name in MANUFACTURED or name == "nuclear_burn" else 2
        command.extend(["--amr.subcycle=false", "--amr.regridInterval=0", "--grid.order=3"])
        message = f"{name} AMR requires grid.order={order}"
    elif name == "radiation_diffusion":
        command += ["--amr.layout=octree", "--amr.blockSize=4", "--grid.order=3",
                    "--amr.partition=morton", "--amr.regridInterval=0", "--amr.subcycle=false"]
        message = f"{name} AMR requires patch layout"
    elif reason == "checkpoint":
        command.extend(["--amr.subcycle=false", "--amr.regridInterval=0", "--amr.layout=octree",
                        "--amr.blockSize=2", "--grid.order=1", "--checkpoint.interval=1"])
        message = f"{name} AMR does not support periodic checkpoints"
    elif name in ("noh_wall", "noh_corner", "leblanc", *TUBES, *ACOUSTIC):
        command.append("--amr.subcycle=true")
        if name in TUBES:
            command.append("--hydro.gamma=1.4")
        message = f"{name} AMR requires --amr.subcycle=false"
    elif name in PULSES or name in SLAB_MOMENTS or name in MONOPOLES or name in VOLUME_MOMENTS or name in PLANE_OPTICS or name in VOLUME_OPTICS:
        if name in MONOPOLES or name in SLAB_MOMENTS or name == CUBE_P1 or name in VOLUME_MOMENTS or name in PLANE_OPTICS or name in VOLUME_OPTICS:
            command.extend(["--amr.subcycle=false", "--amr.regridInterval=0"])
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
    elif name in VOLUME_TUBES or name in PHYSICAL or name in MHD_TUBES:
        command += ["--amr.layout=octree", "--amr.blockSize=2", "--amr.regridInterval=0"]
        if name[:-3] in TUBES or name.startswith("implosion") or name in MACH:
            command.append("--hydro.gamma=1.4")
        if reason == "subcycled":
            command += ["--grid.order=1", "--amr.subcycle=true"]
            message = f"{name} AMR requires --amr.subcycle=false"
        else:
            command += ["--grid.order=2", "--amr.subcycle=false"]
            message = f"{name} AMR requires grid.order=1"
    elif name in ADVECTED:
        command.extend(["--amr.layout=octree", "--amr.blockSize=2"])
        if reason == "order-1":
            command.extend(["--hydro.gamma=1.4", "--grid.order=1"])
            message = f"{name} AMR requires grid.order=3"
        else:
            message = f"{name} AMR requires --hydro.gamma=1.4"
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
            for reason, names in (("octree", ("radiation_diffusion",)),
                                  ("subcycled", ("noh_wall", "noh_corner", "leblanc", *TUBES, *ACOUSTIC, ROTOR, *VOLUME_TUBES, *PHYSICAL)),
                                  ("hlld", (ROTOR,)),
                                  ("order-3", (*VOLUME_OPTICS, *PLANE_OPTICS, *PULSES, *DUST_SLAB, *BLAST_SLAB, *BOUNDARY_SLAB, *WAVE_SLAB, *PULSE_SLAB, *GRAY_SLAB, *WALL_SLAB, *MONOPOLES, *VOLUME_MOMENTS)), ("order-1", (*DG_VOLUMES, *ADVECTED)),
                                  ("checkpoint", (EXCHANGE_P1, *SHELL_VOLUME, *VOLUME_OPTICS, *PLANE_OPTICS, *DUST_SLAB, *BLAST_SLAB, *BOUNDARY_SLAB, *WAVE_SLAB, *PULSE_SLAB, *ENSMAN, *THERMAL_VOLUME, *EQUILIBRIUM_VOLUME, *OPTICAL_VOLUME, *HYDRO_VOLUME)), ("missing-gamma", ADVECTED),
                                  ("order-2", ("radiation_hydro_3d", *VOLUME_TUBES, *PHYSICAL, *MHD_TUBES)), ("", pilots),
                                  ("order-3", (key for key in BENCHMARKS if key not in unavailable))):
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
            if cases[name][0] in ("corner", "leblanc", "tube", "acoustic", "coupled"):
                parser.error(f"{name} also needs a three-locality HPX --three launcher")
    failed = passed = 0
    for name in names:
        family, *params = cases[name]
        if name in unavailable:
            print(json.dumps(dict(problem=name, result="unavailable")), flush=True)
            continue
        try:
            with tempfile.TemporaryDirectory(prefix="octoII-amr-") as root:
                if family == "benchmark":
                    report = compare_benchmark(args, Path(root), name, *params)
                elif family == "noh":
                    report = compare_noh(args, Path(root))
                elif family == "corner":
                    report = compare_corner(args, Path(root))
                elif family in ("leblanc", "tube", "acoustic"):
                    report = compare_tube(args, Path(root), name)
                elif family == "coupled":
                    report = compare_coupled(args, Path(root))
                elif family == "diffusion":
                    report = compare_diffusion(args, Path(root), name, *params)
                elif name in MONOPOLES or name in SLAB_MOMENTS or name == CUBE_P1:
                    report = compare_pn(args, Path(root), name, *params)
                elif name in PLANE_OPTICS:
                    report = compare_plane_optics(args, Path(root), name, *params)
                elif name in VOLUME_OPTICS:
                    report = compare_volume_optics(args, Path(root), name, *params)
                elif name in VOLUME_MOMENTS:
                    report = compare_volume_moments(args, Path(root), name, *params)
                elif family == "mhd_tube":
                    report = compare_mhd_tube(args, Path(root), name, *params)
                elif family == "physical":
                    report = compare_physical(args, Path(root), name, *params)
                elif family == "volume_tube":
                    report = compare_volume_tube(args, Path(root), name, *params)
                elif family == "mcfld":
                    report = compare_mc(args, Path(root), name, *params)
                elif family == "fld_euler":
                    suite = Path(__file__).resolve().parents[1] / "tests" / "check_fld_euler_cli.py"
                    result = patches.run([sys.executable, "-B", suite, args.driver,
                                          "--launcher", args.launcher], Path(root))
                    report = json.loads(result)
                    if report.get("localities") != 2 or not report.get("remote_updates"):
                        raise ValueError("Missing distributed fld_euler evidence")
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
