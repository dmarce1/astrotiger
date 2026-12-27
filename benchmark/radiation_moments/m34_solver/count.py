"""Count axial Newton work on a scratch copy of a GCC Makefiles study build."""
import argparse
import json
import os
from pathlib import Path
import shlex
import subprocess
import tempfile


# One Gaussian solve per process. Keep counters out of the timed executables.
COUNTERS = r"""
inline bool const original = std::getenv("GRAY_ORIGINAL") != nullptr;
struct Counts {
    long calls{}, predicted{}, damped{}, corrected{}, direct{}, accepted[5]{};
    ~Counts() {
        std::fprintf(stderr, "calls=%ld predicted=%ld damped=%ld corrected=%ld direct=%ld",
            calls, predicted, damped, corrected, direct);
        for (int i = 0; i < 5; ++i) {
            std::fprintf(stderr, " pass%d=%ld", i + 1, accepted[i]);
        }
        std::fprintf(stderr, "\n");
    }
};
inline Counts counts;
"""


def insert(code, token, statement):
    if code.count(token) != 1:
        raise ValueError(f"Unexpected source at {token!r}")
    return code.replace(token, statement + "\n" + token)


def instrument(code):
    code = insert(code, '#include "gray_closure.hpp"', "#include <cstdio>\n#include <cstdlib>\n")
    code = insert(code, "// LDL", COUNTERS)
    code = insert(code, "    if (!initial", "    ++counts.calls;\n    if (original) return false;")
    code = insert(code, "        if (!(descent", "        ++counts.predicted;")
    code = insert(code, "            result = u[N];", "            ++counts.direct; ++counts.accepted[pass];")
    return insert(code, "                result = u[N] -",
                  "                ++counts.corrected; ++counts.accepted[pass];")


def build(out, tmp):
    link = shlex.split((out / "CMakeFiles/gray_study.dir/link.txt").read_text())
    link = [arg for arg in link if not arg.startswith("-Wl,--dependency-file=")]
    link[link.index("-o") + 1] = str(tmp / "count")
    db = json.loads((out / "compile_commands.json").read_text())
    for rank in (3, 4):
        name = f"m{rank}_slab.cpp"
        obj = next(arg for arg in link if arg.endswith("/" + name + ".o"))
        entry = next(c for c in db if obj in c["command"])
        src = Path(entry["file"])
        header = "gray_slab_correction.hpp"
        (tmp / header).write_text(instrument((src.parent / header).read_text()))
        source = insert(src.read_text(), "            if (!angular::slab",
                        "            ++predict::counts.damped;")
        (tmp / name).write_text(source)
        flags = shlex.split(entry["command"])
        flags[flags.index(str(src))] = str(tmp / name)
        flags[flags.index("-o") + 1] = str(tmp / (name + ".o"))
        subprocess.run(flags + ["-I" + str(src.parent)], cwd=out, check=True)
        link[link.index(obj)] = str(tmp / (name + ".o"))
    subprocess.run(link, cwd=out, check=True)


def compare(out, tmp, baseline, current):
    build(out, tmp)
    for rank in (3, 4):
        for label, binary in [("original", baseline), ("current", current)]:
            env = os.environ.copy()
            env.pop("GRAY_ORIGINAL", None)
            if label == "original":
                env["GRAY_ORIGINAL"] = "1"
            args = ["gaussian_pulse", str(rank), "256", ".2", "0"]
            csv = tmp / f"gaussian_pulse_m{rank}.csv"
            subprocess.run([binary, *args], cwd=tmp, check=True)
            expected = csv.read_bytes()
            print(f"M{rank} {label}", flush=True)
            subprocess.run([tmp / "count", *args], cwd=tmp, check=True, env=env)
            if expected != csv.read_bytes():
                raise ValueError("Instrumented and unmodified profiles differ")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path, help="current build directory")
    parser.add_argument("baseline", type=Path, help="original gray_study executable")
    parser.add_argument("current", type=Path, help="current gray_study executable")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        compare(args.build.resolve(), Path(temp), args.baseline.resolve(), args.current.resolve())
