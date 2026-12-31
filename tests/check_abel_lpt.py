#!/usr/bin/env python3
"""Mixed 2LPT clocks, Abel source units and synchronized restart."""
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

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools import physical_constants as pc


LENGTH = 8.
INITIAL = .02
BARYON = .05
COLD = .25


def check(ok, details):
    if not ok:
        raise RuntimeError(details)


def near(x, y, tol=5.e-11):
    check(math.isfinite(x) and math.isclose(x, y, rel_tol=tol), (x, y))


def run(path, *, time=3., live=True, chemistry="modern", sigma=0., restart=None,
        distributed=False, reject=None, baryon=BARYON, cold=COLD, extra=()):
    path.mkdir()
    prefix = shlex.split(args.launcher) if distributed else []
    if any(Path(word).name == "hpxrun.py" for word in prefix):
        command = [*prefix, "-l", "2", "-t", "1", "--", args.driver]
    else:
        command = [*prefix, args.driver, "--hpx:threads=1"]
        if distributed:
            command.extend(["--hpx:localities=2", "--hpx:ini=hpx.parcel.mpi.enable=1"])
    command += ["--hpx:use-process-mask", "--run.problem=cosmology_3d", "--grid.cellsPerAxis=4",
                "--amr.blockSize=2", "--lpt.closePack=true", "--lpt.hubble=.7",
                f"--grid.scale.initial={INITIAL}", f"--grid.boxLength={LENGTH}",
                f"--lpt.omegaB={baryon}", f"--lpt.omegaC={cold}", f"--lpt.sigma8={sigma}",
                f"--run.finalTime={time}", "--output.enabled=true", "--output.interval=1",
                "--checkpoint.interval=1", *extra]
    if live:
        command.append("--lpt.live=true")
    if chemistry:
        command.extend(["--abel.hydro=true", f"--abel.model={chemistry}"])
    if distributed:
        command.extend(["--amr.distributed=true", "--amr.parallel=true"])
    if restart:
        # An invalid fresh lattice count catches accidental regeneration.
        command.extend([f"--checkpoint.restart={restart}", "--initial.particleCount=7"])
    else:
        command.append("--initial.particleCount=128")
    proc = subprocess.run(command, cwd=path, text=True, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, timeout=180,
                          env=dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0", OMP_NUM_THREADS="1"))
    if reject:
        check(proc.returncode and reject in proc.stdout, (command, proc.stdout))
        return
    check(proc.returncode == 0, (command, proc.stdout))
    row = {k: float(v) for k, v in re.findall(r"\b([a-z_]+)=([-+.0-9eE]+)\b", proc.stdout)}
    check(row["steps"] > 0 and row["particles"] == 128, proc.stdout)
    near(row["mass"] * (LENGTH * (1 if live else INITIAL))**3, row["particle_mass"] * baryon / cold)
    if distributed:
        check(row["localities"] == 2 and row["remote_poisson_cells"] > 0 and
              row["remote_particle_steps"] > 0, proc.stdout)
    if live:
        check(row["scale_factor"] > INITIAL and row["adot"] > 0, proc.stdout)
        if chemistry:
            near(row["abel_redshift"], 1 / row["scale_factor"] - 1)
    else:
        check("scale_factor" not in row, proc.stdout)
    if chemistry:
        check(row["abel_heat"] != 0, proc.stdout)
        near(row["total_energy_change"], row["abel_heat"] + row.get("expansion_work", 0), 5.e-6)
    return row


def clocks(a, elapsed):
    # Integrate the specified flat Friedmann model independently in physical
    # time, including photons and massless neutrinos. H0 is in c/Mpc.
    c = pc.SPEED_OF_LIGHT
    critical = 3 * (.7 * pc.HUBBLE_UNIT)**2 / (8 * math.pi * pc.GRAVITATIONAL_CONSTANT)
    photons = 4 * pc.STEFAN_BOLTZMANN * 2.7255**4 / (c**3 * critical)
    radiation = photons * (1 + 3.046 * 7 / 8 * (4 / 11)**(4 / 3))
    matter = BARYON + COLD

    def rates(x):
        speed = 7.e6 / c * math.sqrt(radiation / x**2 + matter / x + (1 - matter - radiation) * x**2)
        return speed, 1 / x, 1 / x**2

    h = elapsed / 64
    kick = drift = 0.
    for i in range(64):
        k1 = rates(a)
        k2 = rates(a + h * k1[0] / 2)
        k3 = rates(a + h * k2[0] / 2)
        k4 = rates(a + h * k3[0])
        da, dk, ds = (h / 6 * (x + 2 * y + 2 * z + w) for x, y, z, w in zip(k1, k2, k3, k4))
        a += da
        kick += dk
        drift += ds
        if i == 31:
            before = kick
    return a, before, kick - before, drift


def particles(path, n):
    with next(path.glob(f"*.{n}.csv")).open() as f:
        rows = [tuple(map(float, row)) for row in list(csv.reader(f))[1:]]
    check(len(rows) == 128 and all(row[0] == i for i, row in enumerate(rows)), n)
    return rows


def synchronized(path):
    # The two drift velocities bracketing a checkpoint must reconstruct
    # the same acceleration there, using the two different half kicks.
    x, y, z = (particles(path, n) for n in range(3))
    near(x[0][2], INITIAL)
    a, _, left, first = clocks(INITIAL, y[0][1])
    near(y[0][2], a)
    a, right, _, second = clocks(a, z[0][1] - y[0][1])
    near(z[0][2], a)
    errors, forces = [], []
    for s, t, u in zip(x, y, z):
        for d in range(4, 7):
            incoming = math.remainder(t[d] - s[d], LENGTH) / first
            outgoing = math.remainder(u[d] - t[d], LENGTH) / second
            g = (t[d + 3] - incoming) / left
            errors.append(abs(g - (outgoing - t[d + 3]) / right))
            forces.append(abs(g))
    check(max(forces) > 0 and max(errors) < 1.e-7 * max(forces), (max(errors), max(forces)))


def test(root):
    # Uniform matter has no peculiar gravity. The stored homogeneous gas
    # energy is constant in an adiabatic expansion. Verify physical units
    # separately using the same realization at a fixed epoch.
    fixed = run(root / "fixed", time=1.e-5, live=False, chemistry="abel97")
    live = run(root / "short", time=1.e-5, chemistry="abel97")
    near(live["gas_mass"], fixed["gas_mass"])
    near(live["gas_specific_internal"], INITIAL**2 * fixed["gas_specific_internal"])
    near(live["gas_density_min"], INITIAL**3 * fixed["gas_density_min"])
    near(live["abel_heat"], INITIAL**5 * fixed["abel_heat"], 1.e-4)
    gas = run(root / "adiabatic", chemistry=None)
    near(gas["energy"], gas["gas_energy"] / LENGTH**3)
    near(gas["scale_factor"], clocks(INITIAL, 3.)[0])
    check(gas["scale_factor"] > 1.1 * INITIAL, gas)

    full = root / "full"
    result = run(full, sigma=.02)
    near(result["scale_factor"], gas["scale_factor"])
    check(result["gas_density_min"] < result["gas_density_max"] and
          result["potential_energy"] < 0 and result["particle_kinetic"] > 0 and
          result["expansion_work"] < 0 and result["steps"] >= 2, result)
    synchronized(full)
    first = next(full.glob("*.1.chk.h5"))
    last = next(full.glob(f"*.{int(result['steps'])}.chk.h5"))
    for distributed in ([False, True] if args.launcher else [False]):
        path = root / ("owners" if distributed else "resumed")
        resumed = run(path, restart=first, distributed=distributed)
        check(resumed["steps"] == result["steps"], resumed)
        subprocess.run([args.compare, last, path / last.name], check=True, timeout=30)
        check(particles(full, int(result["steps"])) == particles(path, int(result["steps"])), path)
    run(root / "wrong-frame", restart=first, live=False, reject="Incompatible expanding gravity")
    run(root / "wrong-split", restart=first, baryon=.06, cold=.24, reject="Incompatible omega_baryon")
    legacy = next((root / "fixed").glob("*.1.chk.h5"))
    run(root / "old-frame", restart=legacy, chemistry="abel97", reject="Incompatible expanding gravity")
    run(root / "duplicate", extra=["--abel.redshift=49"], reject="CMB redshift")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=lambda p: str(Path(p).resolve()))
    parser.add_argument("--compare", type=Path, required=True)
    parser.add_argument("--launcher", help="optional two-site HPX launch prefix")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        test(Path(temp))
    print("Live 2LPT expansion, shared kicks, Abel units and mixed restart passed")
