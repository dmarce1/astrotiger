"""Exercise the main Euler CLI, including continuation from an accepted nodal step."""
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile


def check(ok, message):
    if not ok:
        raise RuntimeError(message)


def invoke(directory, *args, reject=None):
    cmd = [str(Path(sys.argv[1]).resolve()), "--hpx:threads=1", "--hpx:use-process-mask",
           "--hydro.reconstruction=nodal", *args]
    result = subprocess.run(cmd, text=True, capture_output=True, cwd=directory, timeout=45,
                            env=dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0"))
    log = result.stdout + result.stderr
    if reject:
        check(result.returncode == 1 and reject in log and "steps=" not in result.stdout,
              f"Expected rejection {reject!r} for {args}\n{log}")
        return
    check(result.returncode == 0, f"Failed {args}\n{log}")
    row = dict(re.findall(r"([.\w]+)=(\S+)", result.stdout))
    check(row["hydro.reconstruction"] == "nodal" and row["nodal_bounds"] == "cubic"
          and row["order"] == "4" and row["surface"] == "hllc" and row["subcell"] == "llf", log)
    return row


def check_steps(row, stages, start=0):
    count = int(row["steps"]) - start
    check(count > 0 and int(row["stages"]) == stages, row)
    # Four lines per axis, three internal interfaces per line.
    updates = int(row.get("cell_updates", int(row["width"])**2 * count))
    check(int(row["interfaces"]) == 24 * updates * stages, row)
    for key in ("min_density", "min_pressure", "min_tau", "min_fv_pressure"):
        check(0 < float(row[key]) < math.inf, row)


def check_sod(root, method, stages):
    direct, resumed = root / method, root / (method + "_restart")
    direct.mkdir()
    resumed.mkdir()
    args = ["--run.problem=sod", "--grid.cellsPerAxis=12", "--run.finalTime=0.06",
            f"--hydro.integrator={method}", "--checkpoint.interval=1", "--output.interval=2"]
    row = invoke(direct, *args)
    check_steps(row, stages)
    steps = int(row["steps"])
    check(steps > 2 and 0 < int(row["limited"]) < int(row["interfaces"]), row)
    check(abs(float(row["mass"]) - 0.5625) < 1.e-12 and
          abs(float(row["energy"]) - 0.825) < 1.e-12, row)
    for cycle in {0, 2, steps}:
        check((direct / f"X.{cycle}.silo").stat().st_size > 0, cycle)
    check(not (direct / "X.1.silo").exists(), "Ignored output.interval")
    first = direct / "X.1.chk.h5"
    restart = f"--checkpoint.restart={first}"
    again = invoke(resumed, *args, restart)
    check_steps(again, stages, start=1)
    for key in ("steps", "mass", "energy"):
        check(row[key] == again[key], (row, again))
    final = f"X.{steps}.chk.h5"
    check((resumed / final).is_file(), "Missing final checkpoint")
    subprocess.run([str(Path(sys.argv[2]).resolve()), str(steps), str(resumed)],
                   cwd=direct, check=True, timeout=20)
    invoke(resumed, restart, "--grid.cellsPerAxis=16", reject="Incompatible dataset")
    invoke(resumed, restart, "--grid.cellsPerAxis=12", "--hydro.dualEnergy.pressureSwitch=0",
           reject="pressure_switch")
    invoke(resumed, f"--checkpoint.restart={direct / 'invalid.h5'}", "--grid.cellsPerAxis=12",
           reject="Invalid nodal checkpoint state")


def check_amr(root, method, stages, subcycle=False):
    moving = method == "rk"
    layout, width, end = ("octree", 28, "0.025") if moving else ("patch", 40, "0.004")
    name = layout + ("_subcycle" if subcycle else "")
    direct, resumed = root / name, root / (name + "_restart")
    direct.mkdir()
    resumed.mkdir()
    args = ["--run.problem=sod", f"--grid.cellsPerAxis={width}", f"--run.finalTime={end}",
            f"--hydro.integrator={method}", "--checkpoint.interval=2", "--output.interval=0",
            "--amr.levels=1", f"--amr.layout={layout}"]
    if not subcycle:
        args.append("--amr.subcycle=false")
    if moving:
        args.extend(["--amr.blockSize=2", "--amr.regridInterval=1"])
    else:
        args.append("--amr.regridInterval=0")
    row = invoke(direct, *args)
    check_steps(row, stages)
    steps = int(row["steps"])
    check(steps > 2 and 0 < int(row["limited"]) < int(row["interfaces"]), row)
    mode = "subcycle" if subcycle else "synchronized"
    check(row["layout"] == layout and row["stepping"] == mode, row)
    check(int(row["fine_steps"]) == (2 if subcycle else 1) * steps, row)
    check(width**2 < int(row["cells"]) < 4 * width**2 and int(row["mixed_subfaces"]) > 0, row)
    check(int(row["finest_level"]) == 1 and (int(row["layout_changes"]) > 0) == moving, row)
    restart = f"--checkpoint.restart={direct / 'X.2.chk.h5'}"
    again = invoke(resumed, *args, restart)
    check_steps(again, stages, start=2)
    check(int(again["fine_steps"]) == (2 if subcycle else 1) * (steps - 2), again)
    for key in ("steps", "mass", "energy", "cells", "patches"):
        check(row[key] == again[key], (row, again))
    subprocess.run([str(Path(sys.argv[2]).resolve()), "amr", str(steps), str(resumed), end],
                   cwd=direct, check=True, timeout=30)
    invoke(resumed, *args, restart, "--amr.ratio=3", reject="checkpoint ratio")
    if subcycle:
        invoke(resumed, *args, restart, "--amr.subcycle=false", reject="checkpoint subcycle")
        changed = ["--amr.regridInterval=2" if a == "--amr.regridInterval=1" else a for a in args]
        invoke(resumed, *changed, restart, reject="checkpoint regrid_interval")


def check_subcycling(root):
    # With a frozen two-level layout, replacing one coarse cell adds r² - 1
    # leaves. Only the fine leaves are advanced r times per coarse cycle.
    width, ratio = 36, 3
    row = invoke(root, "--run.problem=sod", f"--grid.cellsPerAxis={width}",
                 "--hydro.integrator=ader", "--amr.layout=patch", "--amr.levels=1",
                 f"--amr.ratio={ratio}", "--amr.subcycle=true", "--amr.regridInterval=0",
                 "--output.enabled=false", "--run.finalTime=0.0001")
    check_steps(row, 1)
    cells, steps = int(row["cells"]), int(row["steps"])
    split, remainder = divmod(cells - width**2, ratio**2 - 1)
    check(row["stepping"] == "subcycle" and row["ratio"] == str(ratio), row)
    check(int(row["mixed_subfaces"]) > 0 and not remainder and 0 < split < width**2, row)
    check(int(row["fine_steps"]) == ratio * steps, row)
    check(int(row["cell_updates"]) == steps * (cells + (ratio - 1) * ratio**2 * split), row)

    # All three levels remain occupied on this octree. Leave the subcycle
    # option unspecified to verify the refined-grid default.
    row = invoke(root, "--run.problem=sod", "--grid.cellsPerAxis=20", "--amr.layout=octree",
                 "--amr.blockSize=2", "--amr.levels=2", "--amr.regridInterval=0",
                 "--output.enabled=false", "--run.finalTime=0.0001")
    check_steps(row, 10)
    cells, steps = int(row["cells"]), int(row["steps"])
    check(row["stepping"] == "subcycle" and int(row["finest_level"]) == 2, row)
    check(int(row["mixed_subfaces"]) > 0 and int(row["fine_steps"]) == 4 * steps, row)
    check(cells * steps < int(row["cell_updates"]) < 4 * cells * steps, row)

    # Restart at a common endpoint on a moving mesh and compare all nodal values.
    check_amr(root, "rk", 10, subcycle=True)


def main(root):
    for method, stages in (("rk", 10), ("ader", 1)):
        check_sod(root, method, stages)
        check_amr(root, method, stages)
    check_subcycling(root)
    base = invoke(root, "--amr.layout=octree", "--grid.cellsPerAxis=12", "--amr.subcycle=false",
                  "--output.enabled=false", "--run.finalTime=0.0001")
    check_steps(base, 10)
    check(base["cells"] == "144" and base["finest_level"] == base["mixed_subfaces"] == "0", base)
    for name in ("sedov", "kelvin_helmholtz", "gresho"):
        row = invoke(root, f"--run.problem={name}", "--grid.cellsPerAxis=12",
                     "--amr.layout=octree", "--amr.blockSize=2", "--amr.levels=1",
                     "--amr.ratio=3", "--amr.subcycle=false", "--output.enabled=false",
                     "--run.finalTime=0.0001")
        check_steps(row, 10)
        check(row["ratio"] == "3", row)
        if name == "sedov":
            check(int(row["mixed_subfaces"]) and abs(float(row["energy"]) - 1.00015) < 1.e-12, row)
    row = invoke(root, "--grid.cellsPerAxis=12", "--amr.layout=octree", "--amr.levels=2",
                 "--amr.blockSize=2", "--amr.subcycle=false", "--output.enabled=false",
                 "--run.finalTime=0.0001")
    check_steps(row, 10)
    check(row["finest_level"] == "2" and int(row["mixed_subfaces"]), row)
    for name, width in (("blast", 10), ("kelvin-helmholtz", 9), ("gresho", 9)):
        row = invoke(root, f"--run.problem={name}", f"--grid.cellsPerAxis={width}",
                     "--grid.order=4", "--output.enabled=false", "--run.finalTime=0.0001")
        check_steps(row, 10)
        if name == "blast":
            check(abs(float(row["energy"]) - 1.00015) < 1.e-12, row)
    for args, message in [
        (["--run.problem=noh"], "periodic 2D"),
        (["--run.problem=gravity"], "periodic 2D"),
        (["--run.problem=sod_3d"], "periodic 2D"),
        (["--run.mode=srhd"], "Newtonian"),
        (["--hydro.species=1"], "species"),
        (["--hydro.gamma=1.4"], "gamma=5/3"),
        (["--hydro.dualEnergy.pressureSwitch=1e308"], "pressureSwitch"),
        (["--hydro.dualEnergy.updateSwitch=0.25"], "updateSwitch"),
        (["--amr.subcycle=true"], "requires --amr.levels"),
        (["--amr.distributed=true"], "requires refinement or the octree layout"),
        (["--amr.levels=1", "--amr.distributed=true"], "at least two HPX localities"),
        (["--amr.layout=octree", "--amr.blockSize=3"], "block size"),
        (["--grid.order=3"], "grid.order=4"),
        (["--grid.cellsPerAxis=10"], "divisible by four"),
        (["--run.problem=sedov", "--grid.cellsPerAxis=9"], "even grid.cellsPerAxis"),
    ]:
        invoke(root, *args, reject=message)
    check(all(p.is_dir() for p in root.iterdir()), "Unexpected output from a disabled or rejected run")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as directory:
        main(Path(directory))
