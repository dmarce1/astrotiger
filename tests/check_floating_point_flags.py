"""Check the actual compiler commands, including optional and excluded targets."""

import json
from pathlib import Path
import shlex
import sys


ROOT = Path(__file__).resolve().parents[1]
UNSAFE = {"-ffast-math", "-Ofast", "-funsafe-math-optimizations", "-fassociative-math",
          "-ffinite-math-only", "-fno-signed-zeros", "-freciprocal-math"}


def strict(options):
    # A toolchain may request fast math before the project's strict flags.
    # A later override (e.g. from a linked library) is a regression.
    contract = None
    for option in reversed(options):
        if option in UNSAFE:
            return False
        if contract is None and option.startswith("-ffp-contract="):
            contract = option
        if option == "-fno-fast-math":
            return contract == "-ffp-contract=off"
    return False


def nvcc_options(options):
    # NVCC accepts both --name=value and --name value, and forwards a
    # comma-separated list of host options with either spelling below.
    device, host = {}, []
    args = iter(options)
    for option in args:
        name, equals, value = option.lstrip("-").partition("=")
        if name in {"Xcompiler", "compiler-options"}:
            host.extend((value if equals else next(args, "")).split(","))
        elif name in {"fmad", "ftz", "prec-div", "prec-sqrt"}:
            device[name] = value if equals else next(args, "")
        elif name == "use_fast_math":
            return False
    return strict(host) and device == {
        "fmad": "false", "ftz": "false", "prec-div": "true", "prec-sqrt": "true"}


def check(options, source, cuda):
    if source.suffix == ".cu" and cuda == "NVIDIA":
        return nvcc_options(options)
    return strict(options)


def main():
    database, cuda = sys.argv[1:]
    count = failures = 0
    for command in json.loads(Path(database).read_text()):
        source = Path(command["directory"]) / command["file"]
        if source.suffix not in {".cpp", ".cc", ".cxx", ".cu", ".f90"}:
            continue
        options = command.get("arguments") or shlex.split(command["command"])
        try:
            path = source.resolve().relative_to(ROOT)
        except ValueError:
            path = source
        # The nuclear target also compiles generated net90 Fortran and
        # provider sources outside the project tree.
        if (path.parts[0] not in {"src", "benchmark", "tests"}
                and not any("CMakeFiles/astro_nuclear.dir/" in arg for arg in options)):
            continue
        count += 1
        if not check(options, path, cuda):
            print(f"Unexpected floating-point options for {path} ({command.get('output', '')})")
            failures += 1
    print(f"Checked {count} compile commands, {failures} failed.")
    return int(not count or failures != 0)


if __name__ == "__main__":
    raise SystemExit(main())
