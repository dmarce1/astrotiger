"""Add the observer to a private copy of the sweep driver and headers."""
import json
import shlex
import shutil
import subprocess
from pathlib import Path

here = Path(__file__).resolve().parent
work = Path.cwd()
base = work.parent
build = base / "build"

for name in ("sedov.cpp", "include/density_limiter.hpp", "include/hyper_subgrid.hpp"):
    shutil.copyfile(base / "src" / name, work / Path(name).name)
shutil.copyfile(here / "trace.hpp", work / "trace.hpp")
subprocess.run(["patch", "-p1", "-i", here / "instrument.patch"], check=True)

# Use the sweep's own compiler, library arguments and generated HPX definitions.
units = json.loads((build / "compile_commands.json").read_text())
unit, = [entry for entry in units if entry["file"].endswith("/sedov.cpp")]
args = shlex.split(unit["command"])
args[args.index("-o") + 1] = "diag.o"
args[args.index("-c") + 1] = "sedov.cpp"
args.insert(1, "-I" + str(work))
subprocess.run(args, check=True)
target = build / "CMakeFiles/sedov_density.dir"
link = shlex.split((target / "link.txt").read_text())
link[link.index("-o") + 1] = str(work / "diag")
obj, = [i for i, word in enumerate(link) if word.endswith("sedov.cpp.o")]
link[obj] = str(work / "diag.o")
subprocess.run(link, cwd=build, check=True)
