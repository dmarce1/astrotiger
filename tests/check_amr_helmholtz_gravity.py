#!/usr/bin/env python3
"""Compare periodic RK Helmholtz self-gravity on one and two HPX localities.

Use an octoII build with Helmholtz, aprox13 and HDF5. For example,
python3 tests/check_amr_helmholtz_gravity.py ./octoII --launcher /path/to/hpxrun.py
"""

import argparse
import math
from pathlib import Path
import re
import shlex
import subprocess
import tempfile

try:
    import h5py
    import numpy as np
except ImportError as exc:
    print(f"Helmholtz gravity checkpoint comparison needs NumPy and h5py ({exc})")
    raise SystemExit(77)


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def launch(args, distributed):
    if not distributed:
        return [*args.single, args.driver, "--hpx:threads=1", "--hpx:use-process-mask"]
    if any(Path(word).name == "hpxrun.py" for word in args.launcher):
        return [*args.launcher, "-l", "2", "-t", "1", "--", args.driver]
    return [*args.launcher, args.driver, "--hpx:localities=2", "--hpx:threads=1",
            "--hpx:use-process-mask"]


def run(args, directory, distributed, burn, seed=None):
    directory.mkdir()
    flags = ["--run.problem=sod_3d", "--grid.cellsPerAxis=4", "--amr.layout=octree",
             "--amr.levels=1", "--amr.threshold=0.01", "--amr.regridInterval=1",
             "--amr.subcycle=true", "--gravity.selfGravity=true", f"--gravity.solver={args.solver}",
             "--hydro.eos=helmholtz", "--hydro.integrator=rk", "--output.enabled=true",
             "--checkpoint.interval=1", f"--run.finalTime={2e-5 if seed else 1e-5}"]
    if burn:
        flags += ["--burn.hydro=true", "--burn.fuel={{0.98,He-4},{0.02,C-12}}",
                  "--hydro.densityUnit=2e7", "--hydro.velocityUnit=4e8", "--burn.timeUnit=1e-6"]
    if distributed:
        flags += ["--amr.distributed=true", "--amr.parallel=true"]
    else:
        flags += ["--amr.parallel=false"]
    if seed:
        flags.append(f"--checkpoint.restart={seed}")
    process = subprocess.run([*launch(args, distributed), *flags], cwd=directory, text=True,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    output = process.stdout
    (directory / "run.log").write_text(output)
    require(process.returncode == 0, f"{directory} exited {process.returncode}\n{output[-3000:]}")

    def value(key):
        matches = re.findall(rf"(?<!\w){key}=([^\s]+)", output)
        require(matches, f"Missing {key} in {directory}")
        number = float(matches[-1])
        require(math.isfinite(number), f"Nonfinite {key} in {directory}")
        return number

    require("gravity=periodic" in output and "stepping=subcycle" in output and
            value("finest_level") == 1 and value("fine_steps") > 0, output)
    if distributed:
        require(value("localities") == 2 and 0 < value("remote_poisson_cells") < value("poisson_cells")
                and value("gravity_bytes") > 0 and value("halo_bytes") > 0, output)
    if burn:
        require("burn.network=aprox13 " in output and "composition=local" in output and
                1.33e-12 < value("gravity_constant") < 1.34e-12 and value("nuclear_heat") > 0, output)
    else:
        require("nuclear_heat=" not in output and value("gravity_constant") == 1, output)
    require(value("potential_energy") < 0 and math.isclose(value("mass"), 0.5625, rel_tol=2e-13)
            and abs(value("energy_balance_error")) <= 1.e-10 * max(1., abs(value("energy"))), output)
    step = int(value("steps"))
    checkpoint = directory / f"helmholtz_sod_3d_gravity.{step}.chk.h5"
    require(checkpoint.is_file(), f"Missing {checkpoint}")
    budget = [value(k) for k in ("mass", "energy", "potential_energy")]
    if burn:
        budget.append(value("nuclear_heat"))
    print(directory.name, "cycle", step, "budget", budget, flush=True)
    return checkpoint, budget


def isotopes(file):
    patches = file["patches"][:]
    lengths = np.prod(patches[:, 4:] - patches[:, 1:4], axis=1)
    volumes = (1. / (int(file.attrs["base_width"]) << patches[:, 0])) ** 3
    partial = file["species"][:]
    rho = file["rho"]
    modes = file["species_modes"]
    require(partial.shape == (13, lengths.sum()) and modes.shape == (13, len(rho) - 1, lengths.sum()),
            f"Unexpected aprox13 state in {file.filename}")
    for m, density in enumerate(rho):
        component = modes[:, m - 1] if m else partial
        np.testing.assert_allclose(component.sum(axis=0), density, rtol=2e-13, atol=3e-14,
                                   equal_nan=False, err_msg=f"Density mode {m} in {file.filename}")
    masses = np.add.reduceat(partial, lengths.cumsum() - lengths, axis=1) @ volumes
    np.testing.assert_allclose(masses.sum(), 0.5625, rtol=2e-13, atol=0.)
    return masses


def compare(local, remote, burn):
    # Binding is tiny in the reacting case. Compare it and the heat relatively.
    np.testing.assert_allclose(remote[1], local[1], rtol=2e-10, atol=0., equal_nan=False)
    with h5py.File(local[0]) as a, h5py.File(remote[0]) as b:
        require(set(a) == set(b) and set(a.attrs) == set(b.attrs), f"Schema mismatch in {remote[0]}")
        for key in a.attrs:
            np.testing.assert_array_equal(a.attrs[key], b.attrs[key], err_msg=key)
        for key in a:
            if a[key].dtype.kind != "f":
                np.testing.assert_array_equal(a[key][:], b[key][:], err_msg=key)
            else:
                np.testing.assert_allclose(a[key][:], b[key][:], rtol=3e-12, atol=3e-13,
                                           equal_nan=False, err_msg=key)
        if burn:
            np.testing.assert_allclose(isotopes(b), isotopes(a), rtol=3e-12, atol=3e-15)


def check(args, root):
    for burn, name in ((False, "passive"), (True, "aprox13")):
        local = run(args, root / f"{name}_1", False, burn)
        remote = run(args, root / f"{name}_2", True, burn)
        compare(local, remote, burn)
        if burn:
            serial = run(args, root / "resume_2_to_1", False, burn, remote[0])
            paired = run(args, root / "resume_1_to_2", True, burn, local[0])
            compare(serial, paired, burn)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--launcher", type=shlex.split, default="hpxrun.py",
                        help="hpxrun.py or an HPX launch prefix for two localities")
    parser.add_argument("--single", type=shlex.split, default="", help="one-locality launch prefix")
    parser.add_argument("--solver", choices=("multigrid", "fft", "p3m"), default="multigrid")
    parser.add_argument("--work", type=Path, help="retain logs and checkpoints under a new directory")
    args = parser.parse_args()
    args.driver = args.driver.resolve(strict=True)
    if not args.launcher:
        parser.error("Provide an HPX launcher")
    if args.work:
        args.work.mkdir()
        check(args, args.work.resolve())
    else:
        with tempfile.TemporaryDirectory(prefix="helmholtz_gravity_") as directory:
            check(args, Path(directory))
    print("Distributed periodic Helmholtz gas, binding, aprox13 and restart passed")


if __name__ == "__main__":
    main()
