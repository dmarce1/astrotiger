"""Build a private benchmark using the completed sweep's CMake flags and libraries."""
import json
import shlex
import shutil
import subprocess
from pathlib import Path

here = Path(__file__).resolve().parent
work = Path.cwd()
build = work.parent / "build"
for source in ("sedov.cpp", "include/hyper_subgrid.hpp"):
    shutil.copyfile(work.parent / "src" / source, work / Path(source).name)
shutil.copyfile(here / "positivity.hpp", work / "positivity.hpp")
subprocess.run(["patch", "-p1", "-i", here / "repair.patch"], check=True)
units = json.loads((build / "compile_commands.json").read_text())
unit, = [entry for entry in units if entry["file"].endswith("/sedov.cpp")]
args = shlex.split(unit["command"])
args.insert(1, "-I" + str(work))
obj = args.index("-o") + 1
source = args.index("-c") + 1
check = args.copy()
check[obj] = "check"
check[source] = str(here / "check.cpp")
check.remove("-c")
subprocess.run(check, check=True)
subprocess.run(["./check"], check=True)
args[obj], args[source] = "scaled.o", "sedov.cpp"
subprocess.run(args, check=True)
target = build / "CMakeFiles/sedov_density.dir"
link = shlex.split((target / "link.txt").read_text())
link[link.index("-o") + 1] = str(work / "scaled")
obj, = [i for i, word in enumerate(link) if word.endswith("sedov.cpp.o")]
link[obj] = str(work / "scaled.o")
subprocess.run(link, cwd=build, check=True)
