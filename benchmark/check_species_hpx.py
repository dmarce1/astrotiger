#!/usr/bin/env python3
"""Compare serial CPU and distributed HPX species checkpoints.

python3 benchmark/check_species_hpx.py ./build/astrotiger --launcher /path/to/hpxrun.py
Add --cuda for distributed GPU owners or --case euler2_rk_subcycle for a restart and regrid.
"""

import argparse
import os
from pathlib import Path
import re
import shlex
import subprocess
import tempfile

try:
    import h5py
    import numpy as np
except ImportError as error:
    print(f"Species checkpoint comparison requires h5py and NumPy ({error})")
    raise SystemExit(77) from error

from check_hpx_patches import check_poisson, traffic


def cases():
    yield "single_species", ("rk", False, "sod")
    yield "idle_owner", ("ader", False, "sod")
    for method in ("rk", "ader"):
        for subcycle in (False, True):
            suffix = f"{method}_{'subcycle' if subcycle else 'sync'}"
            yield f"euler2_{suffix}", (method, subcycle, "sod")
            yield f"euler3_{suffix}", (method, subcycle, "sedov_3d")
            if subcycle == (method == "ader"):
                yield f"gravity3_{suffix}", (method, subcycle, "sedov_3d")


def run(command, directory, cuda=False):
    env = dict(os.environ, ASTROTIGER_CUDA=str(int(cuda)), APEX_DISABLE="1",
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    # Presence of the variable, even with a value of zero, turns profiling on.
    if cuda:
        env["ASTROTIGER_AMR_PROFILE"] = "1"
    else:
        env.pop("ASTROTIGER_AMR_PROFILE", None)
    directory.mkdir()
    result = subprocess.run(command, cwd=directory, env=env, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True, errors="replace")
    if result.returncode:
        raise RuntimeError(f"{' '.join(map(str, command))} exited {result.returncode}\n"
                           f"{result.stdout[-2500:]}")
    return result.stdout


def hpx_command(args):
    # hpxrun.py supplies the HPX runtime arguments and chooses its own parcelport.
    # A configured launcher prefix can instead delegate these options to the driver.
    if any(Path(word).name == "hpxrun.py" for word in args.launcher):
        return [*args.launcher, "-l", str(args.localities), "-t", str(args.distributed_threads),
                "--", args.driver]
    return [*args.launcher, args.driver, f"--hpx:localities={args.localities}",
            f"--hpx:threads={args.distributed_threads}"]


def require_cuda(output, localities):
    layout = re.search(r"^amr dimensions=.*\bpatches=(\d+)", output, re.MULTILINE)
    if not layout:
        raise RuntimeError(f"Missing AMR diagnostics\n{output[-1500:]}")
    owners = set(range(min(localities, int(layout[1]))))
    reports = re.findall(r"amr_cuda_species site=(\d+) owned=(\d+)(?: coupled=(\d+))?", output)
    species = set()
    for site, cells, coupled in reports:
        if not int(cells) or coupled != "1":
            raise RuntimeError(f"Expected coupled CUDA species on site {site}, "
                               f"owned={cells} coupled={coupled or 'missing'}")
        species.add(int(site))
    hydro = {int(site) for site, cells in
             re.findall(r"amr_cuda_hydro site=(\d+) owned=(\d+)", output) if int(cells) > 0}
    if species != owners or hydro != owners:
        raise RuntimeError(f"Expected coupled CUDA work on {sorted(owners)}, "
                           f"saw species on {sorted(species)} and hydro on {sorted(hydro)}")


def check_mixture(file, expected, idle=False):
    # Each patch occupies one contiguous range in the checkpoint's cell axis.
    patches = file["patches"][:]
    dim = int(file.attrs["dimensions"])
    levels = patches[:, 0]
    if idle:
        np.testing.assert_array_equal(levels, [0])
    elif set(levels) != {0, 1}:
        raise AssertionError(f"Expected coarse and fine leaves in {file.filename}")
    lengths = np.prod(patches[:, dim + 1:] - patches[:, 1:dim + 1], axis=1)
    volumes = (1. / (int(file.attrs["base_width"]) << levels)) ** dim
    cells = lengths.sum()
    n = len(expected)
    modes = file["rho"].shape[0]
    if n == 4 and file["species_composition"][:].tobytes() != b"H,He,H2,HD":
        raise AssertionError(f"Unexpected species identities in {file.filename}")
    if (file.attrs["species_count"] != n or file.attrs["species_mode_count"] != modes
            or file["species"].shape != (n, cells)
            or file["species_modes"].shape != (n, modes - 1, cells)):
        raise AssertionError(f"Invalid species layout in {file.filename}")
    partial = file["species"][:]
    if not np.isfinite(partial).all() or partial.min() < 0:
        raise AssertionError(f"Invalid partial densities in {file.filename}")
    # Integrate over active leaves only. The gas starts in a unit box with
    # equal-width composition stripes and no species sources or sinks.
    starts = lengths.cumsum() - lengths
    totals = (np.add.reduceat(partial, starts, axis=1) * volumes).sum(axis=1)
    np.testing.assert_allclose(totals, expected, rtol=2e-12, atol=1e-15,
                               err_msg=f"species masses in {file.filename}")
    for m in range(modes):
        values = partial if m == 0 else file["species_modes"][:, m - 1]
        np.testing.assert_allclose(values.sum(axis=0), file["rho"][m], equal_nan=False,
                                   rtol=2e-13, atol=3e-14,
                                   err_msg=f"density mode {m} in {file.filename}")
    return patches


def compare(reference, candidate, expected, cuda, idle):
    # Different face and reduction orders can change the last few bits.
    tol = 3e-11 if cuda else 3e-13
    with h5py.File(reference, "r") as a, h5py.File(candidate, "r") as b:
        if set(a) != set(b) or set(a.attrs) != set(b.attrs):
            raise AssertionError(f"Different checkpoint fields or attributes in {candidate}")
        for key in a.attrs:
            if key == "time":
                np.testing.assert_allclose(b.attrs[key], a.attrs[key], rtol=tol, atol=0.)
            elif a.attrs[key] != b.attrs[key]:
                raise AssertionError(f"Different {key} in {candidate}")
        check_mixture(a, expected, idle)
        patches = check_mixture(b, expected, idle)
        for key in a:
            if key in ("patches", "species_composition"):
                np.testing.assert_array_equal(b[key][:], a[key][:])
            else:
                np.testing.assert_allclose(b[key][:], a[key][:], rtol=tol, atol=tol,
                                           equal_nan=False, err_msg=f"{key} in {candidate}")
        return patches


def checkpoints(directory):
    files = {int(p.name.split(".")[-3]): p for p in directory.glob("*.chk.h5")}
    if not files:
        raise RuntimeError(f"Missing checkpoints in {directory}")
    return files


def check(args, root, name, method, subcycle, problem):
    restart = problem == "sod" and subcycle
    idle = name == "idle_owner"
    width = 4 if idle else 28 if problem == "sod" else 12
    if name == "single_species":
        expected = [9 / 16]
    elif problem == "sod":
        # Sod has density one in the outer quarters and 1/8 in the middle.
        expected = [1 / 4, 1 / 32, 1 / 32, 1 / 4] if restart else [25 / 96, 1 / 24, 25 / 96]
    else:
        expected = [1 / 5] * 5
    options = [f"--run.problem={problem}", f"--hydro.integrator={method}",
               f"--hydro.reconstruction={args.reconstruction}",
               "--hydro.composition=H,He,H2,HD" if restart else f"--hydro.species={len(expected)}",
               "--amr.layout=octree", f"--amr.levels={int(not idle)}",
               f"--amr.subcycle={str(subcycle).lower()}", "--amr.blockSize=4",
               f"--grid.cellsPerAxis={width}",
               "--output.enabled=true", "--output.interval=0"]
    if restart:
        # Each Sod jump starts one base cell from a block edge. Restart at
        # cycle two, then retag and redistribute the moving shocks at cycle four.
        options += ["--checkpoint.interval=2", "--run.finalTime=0.014",
                    "--amr.regridInterval=4", "--amr.threshold=0.001"]
    else:
        options += ["--checkpoint.interval=1", "--run.finalTime=0.00001"]
    if name.startswith("gravity"):
        options.append("--gravity.selfGravity=true")

    serial, distributed = root / "serial", root / "distributed"
    run([args.driver, "--hpx:threads=1", "--hpx:use-process-mask", "--amr.parallel=false",
         *options], serial)
    reference = checkpoints(serial)
    start = 0
    if restart:
        start = min(reference)
        seed = reference.pop(start)
        with h5py.File(seed, "r") as file:
            initial = check_mixture(file, expected)
        options.append(f"--checkpoint.restart={seed}")

    command = [*hpx_command(args), "--hpx:use-process-mask",
               "--amr.parallel=true", "--amr.distributed=true", *options]
    output = run(command, distributed, cuda=args.cuda)
    counters = traffic(output, args.localities, name, single_patch=idle)
    if name.startswith("gravity"):
        check_poisson(name, output, counters)
    if args.cuda and len(expected) > 1:
        require_cuda(output, args.localities)
    candidate = checkpoints(distributed)
    if candidate.keys() != reference.keys():
        raise AssertionError(f"Different cycles {sorted(candidate)} vs {sorted(reference)}")
    ticks = (max(candidate) - start) * (2 if subcycle else 1)
    if f"fine_steps={ticks}" not in output.split():
        raise AssertionError(f"Expected {ticks} fine steps after cycle {start}\n{output[-1500:]}")
    changed = False
    for cycle in sorted(candidate):
        patches = compare(reference[cycle], candidate[cycle], expected, args.cuda, idle)
        if restart and not np.array_equal(initial, patches):
            changed = True
    if restart and not changed:
        raise AssertionError("The restarted mesh never changed layout")
    print(f"{name} passed on {args.localities} HPX localities, cycles {sorted(candidate)}, "
          f"halo_bytes={counters['halo_bytes']} halo_buffers={counters['halo_buffers']}", flush=True)


def main():
    suite = dict(cases())
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--launcher", type=shlex.split, default="hpxrun.py",
                        help="hpxrun.py with optional flags, or a configured HPX launcher prefix")
    parser.add_argument("--localities", type=int, default=2)
    parser.add_argument("--distributed-threads", type=int, default=1)
    parser.add_argument("--reconstruction", choices=("modal", "weno"), default="modal")
    parser.add_argument("--cuda", action="store_true")
    parser.add_argument("--case", action="append", choices=suite)
    args = parser.parse_args()
    if not args.launcher or args.localities < 2 or args.distributed_threads < 1:
        parser.error("provide an HPX launcher, at least two localities and a positive thread count")
    args.driver = args.driver.resolve()
    for name in args.case or suite:
        with tempfile.TemporaryDirectory(prefix="astrotiger_species_hpx_") as root:
            check(args, Path(root).resolve(), name, *suite[name])


if __name__ == "__main__":
    main()
