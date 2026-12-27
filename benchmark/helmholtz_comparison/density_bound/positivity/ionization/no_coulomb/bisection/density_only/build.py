"""Enable symmetry accounting for the existing density-only branch of Sedov."""
from pathlib import Path
import hashlib
import json
import shlex
import shutil
import subprocess
import sys

work = Path.cwd()
root = work.parent
build = root / "build"
control = Path(sys.argv[1]).resolve()
study = root / "ionstudy"
if (work / "sedov").exists():
    raise FileExistsError("Use an empty trial directory")
shutil.copytree(study / "include", work / "include")
shutil.copyfile(study / "sedov.cpp", work / "sedov.cpp")
header = Path("include/density_limiter.hpp")
source = header.read_text()
gate = "if (smooth && first == 0)"
assert source.count(gate) == 1 and "visits++, swap" in source
assert "if (!common && !smooth && f != 2)" in source
header.write_text(source.replace(gate, "if (first == 0)"))

# Reuse both EOS objects from the completed bisection comparison unchanged.
objects = [control / name for name in ("helmholtz_eos.o", "saha.o")]
inputs = [control / "saha.cpp", *objects, study / header, header,
          Path("include/positivity.hpp"), Path("include/hyper_subgrid.hpp"), Path("sedov.cpp")]
digests = [hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs]
assert digests[0] == "54f1ecc0abd8e09e372859f288d33f0d14e185fb0a0fbf26b3b772fbf4ee0cee"
manifest = (control / "build.log").read_text().splitlines()
assert [manifest[i].split()[0] for i in (1, 4, 6)] == digests[:3]
for digest, path in zip(digests, inputs):
    print(digest, path, flush=True)

units = json.loads((build / "compile_commands.json").read_text())
unit, = [u for u in units if u["file"].endswith("/sedov.cpp")]
args = shlex.split(unit["command"])
args[args.index("-I" + str(root / "src/include"))] = "-I" + str(work / "include")
args[args.index("-c") + 1] = "sedov.cpp"
args[args.index("-o") + 1] = "sedov.o"
subprocess.run(args, check=True)
link = shlex.split((build / "CMakeFiles/sedov_density.dir/link.txt").read_text())
link[link.index("-o") + 1] = str(work / "sedov")
obj, = [i for i, word in enumerate(link) if word.endswith("sedov.cpp.o")]
link[obj] = str(work / "sedov.o")
index = link.index("libastro_helmholtz.a")
link[index:index+1] = list(map(str, objects))
subprocess.run(link, cwd=build, check=True)
for name in ("sedov.o", "sedov"):
    print(hashlib.sha256(Path(name).read_bytes()).hexdigest(), name)
