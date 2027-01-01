#!/usr/bin/env python3
"""Exercise Abel on the production gravity driver and its scaled checkpoints."""
import argparse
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


def check(ok, detail):
    if not ok:
        raise RuntimeError(detail)


def run(directory, flags, *, reject=None, distributed=False, length=1., levels=0):
    directory.mkdir()
    prefix = shlex.split(args.launcher) if distributed else []
    if any(Path(word).name == "hpxrun.py" for word in prefix):
        launch = [*prefix, "-l", "2", "-t", "1", "--", args.driver]
    else:
        launch = [*prefix, args.driver, "--hpx:threads=1"]
        if distributed:
            launch.extend(["--hpx:localities=2", "--hpx:ini=hpx.parcel.mpi.enable=1"])
    time_unit = length * 1.e14
    density_unit = 1.e-22
    cmd = [*launch, "--hpx:use-process-mask", "--run.problem=sod_3d", "--amr.layout=octree", "--grid.cellsPerAxis=4",
           f"--amr.levels={levels}", "--gravity.selfGravity=true", "--abel.hydro=true",
           f"--abel.timeUnit={time_unit}", f"--hydro.densityUnit={density_unit}", "--hydro.velocityUnit=1e6",
           "--abel.spectrum=20:1e6", f"--run.finalTime={2.5e-7 / length}", *flags]
    if distributed:
        cmd += ["--amr.distributed=true", "--amr.parallel=true"]
    proc = subprocess.run(cmd, cwd=directory, env=dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0", OMP_NUM_THREADS="1"),
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=150)
    if reject:
        check(proc.returncode and reject in proc.stdout, (cmd, proc.stdout))
        return
    check(proc.returncode == 0, (cmd, proc.stdout))
    data = dict(re.findall(r"\b([a-z_]+)=([-+.0-9eE]+)\b", proc.stdout))
    def value(key):
        check(key in data and math.isfinite(float(data[key])), (key, proc.stdout))
        return float(data[key])
    check(value("steps") > 0 and value("abel_heat") != 0, proc.stdout)
    check(value("potential_energy") < 0, proc.stdout)
    gravity_unit = pc.GRAVITATIONAL_CONSTANT * density_unit * time_unit**2
    check(math.isclose(value("gravity_constant"), gravity_unit, rel_tol=1.e-13), proc.stdout)
    check(abs(value("energy_balance_error")) < 2.e-10, proc.stdout)
    if distributed:
        check(value("localities") == 2 and value("remote_poisson_cells") > 0, proc.stdout)
    return value


def scaled(directory, flags, **kwargs):
    value = run(directory, flags, **kwargs)
    check(math.isclose(value("scale_factor"), 0.875, abs_tol=1.e-14), directory)
    check(value("adot") == 500000 and value("expansion_work") < 0, directory)
    return value

def test(work):
    static = ["--abel.model=abel97", "--output.enabled=false"]
    run(work / "static", static)
    clock = ["--grid.scale.initial=.75", "--grid.scale.rate=500000"]
    run(work / "duplicate", [*static, *clock, "--abel.redshift=1"], reject="CMB redshift")
    scaled(work / "legacy", [*clock, *static, "--hydro.integrator=ader", "--amr.subcycle=true"], levels=1)
    future = run(work / "future", [*static, "--grid.scale.rate=500000"])
    check(math.isclose(future("scale_factor"), 1.125, abs_tol=1.e-14), "future scale")
    # At fixed a, the same physical problem fits in a stationary box with
    # time unit a times longer, hence G_code multiplied by a^2.
    a = .5
    fixed = run(work / "fixed", [*static, f"--grid.scale.initial={a}"])
    physical = run(work / "physical", [*static, "--abel.redshift=1"], length=a)
    check(abs(fixed("expansion_work")) < 1.e-15, "work at fixed scale")
    for key in ("mass", "energy", "potential_energy", "abel_heat"):
        expected = physical(key) * a**(3 if key == "mass" else 5)
        check(math.isclose(fixed(key), expected, rel_tol=1.e-10, abs_tol=1.e-15),
              (key, fixed(key), expected))
    output = ["--output.enabled=true", "--checkpoint.interval=1"]
    live = work / "live"
    # Only the ownership comparison and subcycled case need refined leaves.
    levels = int(bool(args.launcher))
    ref = scaled(live, [*clock, *output], levels=levels)
    check(ref("steps") >= 2, live)
    last = next(live.glob(f"*.{int(ref('steps'))}.chk.h5"))
    if args.launcher:
        remote = scaled(work / "remote", [*clock, *output], distributed=True, levels=levels)
        subprocess.run([args.compare, last, work / "remote" / last.name], check=True, timeout=30)
        for key in ("mass", "energy", "potential_energy", "abel_heat", "expansion_work"):
            check(math.isclose(remote(key), ref(key), abs_tol=1.e-11, rel_tol=1.e-10), key)
    first = next(live.glob("*.1.chk.h5"))
    resumed = work / "resumed"
    restart = "--checkpoint.restart=" + str(first)
    end = scaled(resumed, [*clock, *output, restart], levels=levels)
    check(ref("steps") == end("steps"), "wrong cycle after restart")
    subprocess.run([args.compare, last, resumed / last.name], check=True, timeout=30)
    run(work / "bad", [restart, "--output.enabled=false"], levels=levels, reject="Incompatible expanding gravity")
    run(work / "background", [clock[0], "--grid.scale.rate=499999", restart, "--output.enabled=false"],
        levels=levels, reject="Incompatible scale_rate")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=lambda x: str(Path(x).resolve()))
    parser.add_argument("--compare", type=Path, required=True)
    parser.add_argument("--launcher", help="optional two-site HPX launch prefix")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        test(Path(temp))
    print("Abel self-gravity, expansion and restart passed")
