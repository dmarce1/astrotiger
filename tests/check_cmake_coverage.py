"""Check the generated C++ commands and gravity test binary in this configuration."""

import json
import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile


PACKET = "IsolatedPacketPreservesSignsCutsAndRepeatedTargets"


def main():
    database, config, compiler, tests = sys.argv[1:]
    profile = config.lower() == "profile"
    commands = {}
    for entry in json.loads(Path(database).read_text()):
        path = Path(entry["file"])
        if path.name not in {"gravity_fmm.cpp", "test_gravity_fmm.cpp", "chemistry.cpp", "constants.cpp"}:
            continue
        args = entry.get("arguments") or shlex.split(entry["command"])
        obj = Path(args[args.index("-o") + 1])
        target = next(part[:-4] for part in obj.parts if part.endswith(".dir"))
        commands[target, path.name] = args

    def options(target, file):
        args = commands[target, file]
        if profile:
            optimization = next((arg for arg in reversed(args) if arg.startswith("-O")), None)
            if optimization != "-O2" or not {"-g", "-pg", "-DNDEBUG"}.issubset(args):
                sys.exit(f"Missing Profile flags for {target}/{file}")
        return [arg for arg in args if arg.startswith("-m")]

    options("octoII", "constants.cpp")
    options("chemistry", "chemistry.cpp")
    cpu = options("gravity", "gravity_fmm.cpp")
    if cpu != options("gravity_tests", "test_gravity_fmm.cpp"):
        sys.exit("gravity and gravity_tests have different CPU flags")

    macros = subprocess.check_output(
        [compiler, *cpu, "-dM", "-E", "-x", "c++", "-"], input="", text=True)
    enabled = "__AVX2__" in macros or "__AVX512F__" in macros
    with tempfile.TemporaryDirectory() as directory:
        env = os.environ.copy()
        env.pop("GMON_OUT_PREFIX", None)
        listed = subprocess.check_output(
            [tests, "--gtest_list_tests", f"--gtest_filter=GravityFmm.{PACKET}"],
            cwd=directory, env=env, text=True)
        if listed.split().count(PACKET) != int(enabled):
            sys.exit("GravityFmm packet test does not match the gravity library ISA")
        if profile and sys.platform.startswith("linux"):
            output = Path(directory) / "gmon.out"
            if not output.exists() or not output.stat().st_size:
                sys.exit("Profile executable did not produce gmon.out")


if __name__ == "__main__":
    main()
