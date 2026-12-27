"""Instrument the baseline study, leaving sources and existing objects untouched.

Run from an empty output directory. Use a GCC Makefiles build of gray_study
with -DCMAKE_EXPORT_COMPILE_COMMANDS=ON or the matching native release flags.
"""
import argparse
import json
import os
from pathlib import Path
import shlex
import subprocess

WATCH = r"""
    struct Counts {
        unsigned long long calls = 0, fallback = 0, checks = 0, checkFits = 0;
        unsigned long long onlyOdd = 0;
        double worst = 0;
        ~Counts() {
            if (calls)
                std::fprintf(stderr, "M@ closures=%llu general=%llu checks=%llu "
                    "general_checks=%llu odd_only=%llu max_error=%.17g\n",
                    calls, fallback, checks, checkFits, onlyOdd, worst);
        }
    } counts;
"""

DETAIL = r"""
        ++counts.fallback;
        auto const error = std::abs(u[12] / e - .5 * (u[1] / e - u[9] / e));
        counts.worst = std::max(counts.worst, error);
        auto copy = u;
        copy[12] = .5 * (u[1] - u[9]);
        Slab tmp;
        counts.onlyOdd += axial(copy, roundoff, tmp);
"""


def change(text, src, dst):
    if text.count(src) != 1:
        raise RuntimeError(f"Unexpected baseline code at {src!r}")
    return text.replace(src, dst)


def instrument(text, rank):
    m = f"M{rank}"
    text = change(text, "#include <cmath>", "#include <cmath>\n#include <cstdio>")
    text = change(text, "namespace {", "namespace {" + WATCH.replace("@", str(rank)))
    for name, counter in [(f"close{m}Slab", "calls"), (f"m{rank}Realizable", "checks")]:
        pos = text.index("{", text.index(name + "(")) + 1
        text = text[:pos] + "\n    ++counts." + counter + ";" + text[pos:]
    token = "        gray::fit" + m + "("
    text = change(text, token, "        ++counts.checkFits;\n" + token)
    if rank == 3:
        token = "    auto const rotated = closeM3("
        return change(text, token, "    ++counts.fallback;\n" + token)
    token = "    if (!axial(u, roundoff, moments)) {"
    text = change(text, token, token + DETAIL)
    return text


def build(source, out):
    # Link with -pg for periodic program-counter samples, without inserting
    # mcount calls into the small functions and changing inlining decisions.
    link = out / "CMakeFiles/gray_study.dir/link.txt"
    args = shlex.split(link.read_text())
    args[args.index("-o") + 1] = str(Path.cwd() / "sample")
    args[1:1] = ["-pg", "-no-pie"]
    for rank in (3, 4):
        name = f"m{rank}_slab.cpp"
        src = source / "src" / name
        path = Path.cwd() / name
        path.write_text(instrument(src.read_text(), rank))
        obj = str(path) + ".o"
        db = out / "compile_commands.json"
        if db.exists():
            cmd = next(shlex.split(c["command"]) for c in json.loads(db.read_text())
                       if c["file"] == str(src) and "gray_study.dir" in c["command"])
            cmd[cmd.index("-o")+1] = obj
            cmd[cmd.index(str(src))] = str(path)
        else:
            cmd = ["g++", "-std=c++23", "-O3", "-march=native", "-DNDEBUG",
                   "-fno-fast-math", "-ffp-contract=off",
                   "-I" + str(source / "include"), "-c", str(path), "-o", obj]
        subprocess.run(cmd + ["-I" + str(source / "src")], check=True, cwd=out)
        args[args.index(f"CMakeFiles/gray_study.dir/src/{name}.o")] = obj
    subprocess.run(args, cwd=out, check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("build", type=Path)
    parser.add_argument("--time", default="0.2")
    opt = parser.parse_args()
    build(opt.source.resolve(), opt.build.resolve())
    for rank in (3, 4):
        print("Profiling", rank, flush=True)
        subprocess.run(["./sample", "gaussian_pulse", str(rank), "256", opt.time, "0"], check=True)
        if Path("gmon.out").exists():
            os.replace("gmon.out", f"m{rank}.gmon")
            with open(f"m{rank}.flat", "w") as f:
                subprocess.run(["gprof", "-bp", "./sample", f"m{rank}.gmon"], stdout=f, check=True)
