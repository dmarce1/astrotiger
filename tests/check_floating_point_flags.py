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


def check(command, source, cuda):
    options = command.get("arguments") or shlex.split(command["command"])
    if source.suffix == ".cu" and cuda == "NVIDIA":
        required = {"--fmad=false", "--ftz=false", "--prec-div=true", "--prec-sqrt=true"}
        host = [flag for opt in options if opt.startswith("-Xcompiler=")
                for flag in opt.split("=", 1)[1].split(",")]
        return (strict(host) and required.issubset(options)
                and not any(opt.lstrip("-") in {"use_fast_math", "fmad=true", "ftz=true",
                                               "prec-div=false", "prec-sqrt=false"}
                            for opt in options))
    return strict(options)


def main():
    database, cuda = sys.argv[1:]
    count = failures = 0
    for command in json.loads(Path(database).read_text()):
        source = Path(command["directory"]) / command["file"]
        if source.suffix not in {".cpp", ".cc", ".cxx", ".cu", ".f90"}:
            continue
        try:
            path = source.resolve().relative_to(ROOT)
        except ValueError:
            continue
        if path.parts[0] not in {"src", "benchmark", "tests"}:
            continue
        count += 1
        if not check(command, path, cuda):
            print(f"Unexpected floating-point options for {path} ({command.get('output', '')})")
            failures += 1
    print(f"Checked {count} compile commands, {failures} failed.")
    return int(not count or failures != 0)


if __name__ == "__main__":
    raise SystemExit(main())
