#!/usr/bin/env python3
"""Reuse a CUDA Release Makefiles build with cuda_gravity_hpx already linked."""
import concurrent.futures
from pathlib import Path
import shlex
import subprocess
import sys

build, source, experiment = (Path(a).resolve() for a in sys.argv[1:])
here = Path(__file__).resolve().parent
work = Path.cwd()
client = build / "CMakeFiles/cuda_gravity_hpx.dir"
device = build / "CMakeFiles/astro_cuda.dir"
link = shlex.split((client / "link.txt").read_text())
cache = dict(line.split("=", 1) for line in (build / "CMakeCache.txt").read_text().splitlines()
             if line.startswith("CMAKE_CUDA_COMPILER:"))
nvcc, = cache.values()


def flags(target, lang):
    result = ["-I" + str(source / "include"), "-I" + str(source / "src")]
    for line in (target / "flags.make").read_text().splitlines():
        if line.startswith(tuple(lang + "_" + field + " =" for field in ("DEFINES", "INCLUDES", "FLAGS"))):
            result.extend(shlex.split(line.split("=", 1)[1]))
    return result


def compile_unit(name, args):
    with (work / (name + ".log")).open("w") as log:
        subprocess.run([*args, "-c", "-o", str(work / (name + ".o"))], cwd=build,
                       stderr=log, check=True)
    print("Built", name, flush=True)


def pair():
    for name, path in (("base", source / "src/cuda_hydro.cu"), ("trial", experiment)):
        compile_unit(name, [nvcc, *flags(device, "CUDA"), "--ptxas-options=-v", str(path)])


with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
    job = pool.submit(pair)
    compile_unit("probe", [link[0], *flags(client, "CXX"), str(here / "probe.cpp")])
    job.result()

for name in ("base", "trial"):
    command = list(link)
    command[command.index("-o") + 1] = str(work / (name + '.exe'))
    i = command.index("CMakeFiles/cuda_gravity_hpx.dir/tests/cuda_gravity_hpx.cpp.o")
    command[i:i + 1] = [str(work / "probe.o"), str(work / (name + ".o"))]
    subprocess.run(command, cwd=build, check=True)
    print("Linked", name, flush=True)
