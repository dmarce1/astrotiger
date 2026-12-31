#!/usr/bin/env python3
"""Check local and two-owner Cen–Ostriker formation, feedback and restarts."""

import sys
import argparse
import csv
import filecmp
import math
from pathlib import Path
import re
import shlex
import subprocess
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools import physical_constants as pc


BASE = "sod_3d_gravity_dm"
COLD = 32
COLD_MASS = 0.01


def command(args, distributed):
    if not distributed:
        return [args.driver, "--hpx:threads=1", "--amr.parallel=false"]
    if any(Path(word).name == "hpxrun.py" for word in args.launcher):
        start = [*args.launcher, "-l", "2", "-t", "1", "--", args.driver]
    else:
        start = [*args.launcher, args.driver, "--hpx:threads=1", "--hpx:localities=2",
                 "--hpx:ini=hpx.parcel.mpi.enable=1"]
    return [*start, "--amr.parallel=true", "--amr.distributed=true"]


def run(args, directory, distributed, *, restart=None, quiet=False, reject=False,
        width=8, adaptive=False, suppress=False, feedback=True, uv=False, first_only=False, live=False, pressure=True):
    directory.mkdir()
    # Eight octree blocks split the shock across owners. The smaller box leaves
    # a participant with no gas or particles, but still owning Poisson slabs.
    cmd = [*command(args, distributed), "--hpx:use-process-mask", "--hpx:bind=none",
           "--run.problem=sod_3d", f"--grid.cellsPerAxis={width}", "--amr.layout=octree",
           "--amr.blockSize=4", "--gravity.darkMatter=true", f"--initial.totalMass={COLD_MASS}",
           f"--initial.particleCount={7 if restart else COLD}", "--hydro.velocityUnit=1e5",
           "--starFormation.enabled=true", "--starFormation.minimumMass=0",
           f"--starFormation.overdensityThreshold={100 if suppress else 0}",
           "--starFormation.useJeans=false",
           "--starFormation.minimumTime=0"]
    if live:
        cmd += ["--starFormation.ionizationChemistry=true", "--hydro.densityUnit=1e-28",
                "--starFormation.initialIonizedFraction=0.02",
                "--starFormation.radiationPressure=" + ("true" if pressure and not reject else "false")]
        if width > 4:
            cmd += ["--hydro.composition=H,H+,He,C", "--starFormation.heliumFraction=0.24"]
    elif width > 4 and not suppress:
        cmd.append("--hydro.composition=H,C")
    if feedback:
        cmd += ["--starFormation.feedback=true", "--starFormation.ejectionFraction=0.25",
                "--starFormation.metalYield=0.02",
                "--starFormation.thermalEfficiency=" + ("2e-12" if reject and not uv else "1e-12")]
    if uv:
        cmd += ["--starFormation.feedbackDistRadius=1", "--starFormation.feedbackDistCellStep=2",
                "--starFormation.radiativeFeedback=true", "--radiation.clightRsla=30000",
                "--starFormation.stellarUV=" + ("4e-14" if reject and not live else "5e-14")]
        if not live:
            cmd.append("--starFormation.uvOpacity=" + ("0" if first_only else "1.25"))
    if adaptive:
        cmd += ["--hydro.integrator=ader", "--amr.levels=1", "--amr.subcycle=true",
                "--amr.regridInterval=1", "--amr.threshold=0.01",
                "--run.finalTime=0.0075"]
    else:
        cmd += ["--hydro.integrator=rk", "--amr.levels=0", "--run.finalTime=" + ("0.003" if first_only else "0.025")]
    if restart:
        cmd.append(f"--checkpoint.restart={restart}")
    if quiet:
        cmd += ["--output.enabled=false", "--amr.batchCycles=4"]
    else:
        cmd += ["--output.enabled=true", "--checkpoint.interval=1", "--output.interval=1"]
    result = subprocess.run(cmd, cwd=directory, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            text=True, errors="replace")
    output = result.stdout
    if reject:
        key = "star_pressure" if live else "star_uv_efficiency" if uv else "star_thermal_efficiency"
        if result.returncode <= 0 or f"Incompatible {key}" not in output:
            raise RuntimeError(f"Expected incompatible {key}\n{output[-2000:]}")
        return
    if result.returncode:
        raise RuntimeError(f"{directory.name} exited {result.returncode}\n{output[-2000:]}")

    fields = dict(re.findall(r"\b(\w+)=(\S+)", output))
    if uv and not suppress and not 0 < float(fields["stellar_uv_energy"]) < math.inf:
        raise RuntimeError(f"Invalid integrated M1 energy {fields}")
    stars, count = int(fields["stars"]), int(fields["particles"])
    if ((stars == 0) != suppress or count != COLD + stars or int(fields["dark_matter_particles"]) != COLD
            or not math.isclose(float(fields["particle_mass"]),
                                COLD_MASS + float(fields["stellar_mass"]), rel_tol=1e-12)):
        raise RuntimeError(f"Inconsistent stellar population in {directory.name}\n{output}")
    if distributed:
        remote = int(fields["remote_particle_steps"])
        if (int(fields["localities"]) != 2 or int(fields["resident_particles"]) != count
                or (remote > 0) != (width > 4 or adaptive) or int(fields["remote_poisson_cells"]) <= 0):
            raise RuntimeError(f"Unexpected particle or slab ownership in {directory.name}\n{output}")
    if adaptive and (fields["stepping"] != "subcycle" or int(fields["finest_level"]) == 0):
        raise RuntimeError(f"Missing subcycled refinement\n{output}")
    if quiet and any(directory.glob(f"{BASE}.*")):
        raise RuntimeError("Output-disabled evolution created snapshots")
    return fields


def compare(args, reference, other, last, start=0):
    for cycle in range(start, last + 1):
        prefix = f"{BASE}.{cycle}."
        for ext in ("csv", "stars.csv"):
            name = prefix + ext
            if not filecmp.cmp(reference / name, other / name, shallow=False):
                raise RuntimeError(f"{other.name} changed {name}")
        # A restart publishes its initial snapshots but only checkpoints new steps.
        if cycle > start:
            name = prefix + "chk.h5"
            subprocess.run([args.compare, reference / name, other / name], check=True)


def check_births(directory, last, stars):
    def births(cycle):
        with (directory / f"{BASE}.{cycle}.stars.csv").open(newline="") as stream:
            return list(csv.DictReader(stream))

    first, final = births(1), births(last)
    if not first or not len(first) < len(final) == stars or first != final[:len(first)]:
        raise RuntimeError("Existing stars changed or no new stars formed after the restart point")
    for particle_id, row in enumerate(final, COLD):
        if (int(row["id"]) != particle_id or not 0 < float(row["dynamical_time"]) < math.inf
                or not 0 <= float(row["metallicity"]) <= 1):
            raise RuntimeError(f"Invalid birth record {row}")


def check_feedback(disabled, enabled, last):
    # The first births see identical gas. Feedback returns a fraction of each
    # eligible star's mass immediately, then continues on subsequent steps.
    name = f"{BASE}.1.stars.csv"
    if not filecmp.cmp(disabled / name, enabled / name, shallow=False):
        raise RuntimeError("Feedback changed the initial birth records")

    def masses(directory, cycle):
        with (directory / f"{BASE}.{cycle}.csv").open(newline="") as stream:
            return [float(row["mass"]) for row in csv.DictReader(stream)]

    birth = masses(disabled, 1)
    first, final = masses(enabled, 1), masses(enabled, last)
    if len(first) != len(birth) or len(final) < len(first):
        raise RuntimeError("Lost particles during feedback")
    if birth[:COLD] != first[:COLD] or first[:COLD] != final[:COLD]:
        raise RuntimeError("Feedback changed a dark matter mass")
    if not all(0 < final[i] <= first[i] <= birth[i] for i in range(COLD, len(first))):
        raise RuntimeError("Invalid stellar mass history")
    if not any(final[i] < first[i] < birth[i] for i in range(COLD, len(first))):
        raise RuntimeError("Expected both prompt and subsequent stellar mass loss")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--launcher", type=shlex.split, required=True)
    parser.add_argument("--compare", type=Path, required=True)
    args = parser.parse_args()
    args.driver = args.driver.resolve(strict=True)
    args.compare = args.compare.resolve(strict=True)
    if not args.launcher:
        parser.error("Supply a two-locality HPX launcher")

    with tempfile.TemporaryDirectory(prefix="octoII_stars_") as tmp:
        root = Path(tmp)
        local, remote = root / "local", root / "remote"
        ref = run(args, local, False)
        last = int(ref["steps"])
        if last != 4:
            raise RuntimeError(f"Expected four steps of feedback, got {last}")
        check_births(local, last, int(ref["stars"]))
        disabled = root / "formation_only"
        run(args, disabled, False, feedback=False)
        check_feedback(disabled, local, last)
        full = run(args, remote, True)
        compare(args, local, remote, last)
        seed = f"{BASE}.1.chk.h5"
        for origin, distributed in ((local, True), (remote, False)):
            resumed = root / f"from_{origin.name}"
            run(args, resumed, distributed, restart=origin / seed)
            compare(args, local, resumed, last, start=1)
        run(args, root / "incompatible", True, restart=local / seed, reject=True)
        quiet = run(args, root / "quiet", True, quiet=True)
        for key in ("steps", "stars", "stellar_mass", "mass", "energy", "particle_kinetic",
                    "particle_px", "particle_py", "particle_pz"):
            if not ref[key] == full[key] == quiet[key]:
                raise RuntimeError(f"Local, distributed or batched evolution differs in {key}")
        for name, options in (("idle", {"width": 4, "feedback": False}),
                              ("idle_feedback", {"width": 4}),
                              ("adaptive", {"adaptive": True})):
            left, right = root / f"{name}_local", root / f"{name}_remote"
            result = run(args, left, False, **options)
            run(args, right, True, **options)
            compare(args, left, right, int(result["steps"]))
        # A one-step transparent box measures the NormalStar normalization
        # independently from the first stellar mass loss, including RSLA.
        cold = run(args, root / "before", False, first_only=True, feedback=False)
        lit = run(args, root / "transparent", False, first_only=True, uv=True)
        formed = (float(cold["stellar_mass"]) - float(lit["stellar_mass"])) / 0.25
        expected = 4 * math.pi * 5e-14 * formed * (pc.SPEED_OF_LIGHT / 1e5) ** 2
        if (lit["steps"] != "1" or not math.isclose(float(lit["stellar_uv_energy"]),
                                                      expected, rel_tol=1e-7)):
            raise RuntimeError(f"Wrong stellar emission {lit}, expected {expected}")
        # The comparator checks every dataset including stellar_uv_moments.
        uv_local, uv_remote = root / "lit", root / "distributed_lit"
        ref_uv = run(args, uv_local, False, uv=True)
        full_uv = run(args, uv_remote, True, uv=True)
        if ref_uv["stellar_uv_energy"] != full_uv["stellar_uv_energy"]:
            raise RuntimeError("Different local and distributed stellar emission")
        cycles = int(ref_uv["steps"])
        compare(args, uv_local, uv_remote, cycles)
        for origin, distributed in ((uv_local, True), (uv_remote, False)):
            resumed = root / f"from_{origin.name}"
            run(args, resumed, distributed, restart=origin / seed, uv=True)
            compare(args, uv_local, resumed, cycles, start=1)
        run(args, root / "bad_uv", True, restart=uv_local / seed, reject=True, uv=True)
        for name, options in (("idle_uv", {"width": 4}), ("adaptive_uv", {"adaptive": True})):
            left, right = root / f"{name}_local", root / f"{name}_remote"
            result = run(args, left, False, uv=True, **options)
            run(args, right, True, uv=True, **options)
            compare(args, left, right, int(result["steps"]))
        # Live H I, H II, inert He and carbon share the transported mass
        # and modal tables. The comparison includes these and the M1 fluxes.
        gas, owners = root / "live", root / "live_owners"
        chemistry = run(args, gas, False, uv=True, live=True)
        run(args, owners, True, uv=True, live=True)
        count = int(chemistry["steps"])
        compare(args, gas, owners, count)
        for origin, distributed in ((gas, True), (owners, False)):
            resumed = root / f"from_{origin.name}"
            run(args, resumed, distributed, restart=origin / seed, uv=True, live=True)
            compare(args, gas, resumed, count, start=1)
        run(args, root / "bad_pressure", True, restart=gas / seed, reject=True, uv=True, live=True)
        passive = run(args, root / "no_kick", False, uv=True, live=True, pressure=False)
        if all(chemistry[key] == passive[key] for key in ("energy", "stellar_mass", "particle_kinetic")):
            raise RuntimeError("Pressure did not affect the gas or the subsequent stellar evolution")
        for name, adaptive in (("live_idle", False), ("live_adaptive", True)):
            left, right = root / f"{name}_local", root / f"{name}_remote"
            result = run(args, left, False, width=4, uv=True, live=True, adaptive=adaptive)
            run(args, right, True, width=4, uv=True, live=True, adaptive=adaptive)
            compare(args, left, right, int(result["steps"]))
        # No stars yet. The ionized gas must still react on idle owners.
        dark = run(args, root / "dark", True, uv=True, live=True, suppress=True, width=4)
        if float(dark["stellar_uv_energy"]) > 1.e-90:
            raise RuntimeError("Ionized gas without stars created UV photons")
        # Exercise a version 12 restart without feedback or a star_births dataset.
        empty = root / "empty"
        control = run(args, empty, True, suppress=True, feedback=False)
        resumed = root / "still_empty"
        run(args, resumed, True, suppress=True, feedback=False, restart=empty / seed)
        compare(args, empty, resumed, int(control["steps"]), start=1)
        if not math.isclose(float(control["mass"]), float(full["mass"]) + float(full["stellar_mass"]),
                            rel_tol=1e-12):
            raise RuntimeError("The gas deficit does not match the stellar mass")
        print(f"Matched {last} steps and {ref['stars']} stars, stellar mass loss, both restart directions, "
              "multi-cell and M1 feedback, live ionization and pressure, empty restart, batched evolution, "
              "idle owner and subcycled ADER")


if __name__ == "__main__":
    main()
