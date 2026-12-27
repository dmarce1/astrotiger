"""Sample an unmodified gray_study build, then count work on a separate copy."""
import argparse
import json
from pathlib import Path
import shlex
import subprocess


COUNTERS = r"""
    struct Work {
        long calls{}, solves{}, trials{}, backtracks{}, corrections{};
        long attempts{}, accepted{};
        long hist[65]{};
        ~Work() {
            std::fprintf(stderr, "calls=%ld solves=%ld trials=%ld backtracks=%ld corrections=%ld\n",
                calls, solves, trials, backtracks, corrections);
            std::fprintf(stderr, "predictions=%ld accepted=%ld\n", attempts, accepted);
            for (int i = 0; i <= 64; ++i)
                if (hist[i]) std::fprintf(stderr, "%d:%ld ", i, hist[i]);
            std::fprintf(stderr, "\n");
        }
    } work;
"""


def instrument(code):
    def replace(old, new):
        nonlocal code
        if code.count(old) != 1:
            raise RuntimeError(f"Unexpected source at {old!r}")
        code = code.replace(old, new)

    replace("#include <cmath>", "#include <cmath>\n#include <cstdio>")
    replace("    using Slab = AxialM2;", "    using Slab = AxialM2;\n" + COUNTERS)
    replace("        if (std::abs(p - f * f) <= roundoff) {",
            "        ++work.calls;\n        if (std::abs(p - f * f) <= roundoff) {")
    replace("        Slab alpha{1, 0, 0};",
            "        ++work.solves;\n        Slab alpha{1, 0, 0};")
    replace("            std::array<double, 4> moments;",
            "            ++work.trials;\n            std::array<double, 4> moments;")
    replace("                fraction *= 0.5;\n                if (fraction < 1e-10) {\n                    throw",
            "                ++work.backtracks;\n                fraction *= 0.5;\n                if (fraction < 1e-10) {\n                    throw")
    replace("                return fit.third;",
            "                ++work.hist[iteration + 1];\n                return fit.third;")
    replace("            step = fit.residual;", "            ++work.corrections;\n            step = fit.residual;")
    if "bool correctedThird(" in code:
        replace("        if (!(descent >= 0) ||", "        ++work.attempts;\n        if (!(descent >= 0) ||")
        replace("        result = q - product(3);", "        ++work.accepted;\n        result = q - product(3);")
    return code


def prepare(out):
    target = "CMakeFiles/gray_study.dir"
    link = shlex.split((out / target / "link.txt").read_text())
    # A newer CMake may request a linker dependency file in the build tree.
    link = [arg for arg in link if not arg.startswith("-Wl,--dependency-file=")]
    db = json.loads((out / "compile_commands.json").read_text())
    entry = next(c for c in db if c["file"].endswith("/m2_closure.cpp") and target in c["command"])
    src = Path(entry["file"])
    link[link.index("-o") + 1] = str(Path("sample").resolve())
    subprocess.run(link + ["-pg", "-no-pie"], cwd=out, check=True)
    tmp = Path("count.cpp").resolve()
    tmp.write_text(instrument(src.read_text()))
    obj = str(tmp.with_suffix(".o"))
    compile_flags = shlex.split(entry["command"])
    compile_flags[compile_flags.index(str(src))] = str(tmp)
    compile_flags[compile_flags.index("-o") + 1] = obj
    subprocess.run(compile_flags + ["-I" + str(src.parent)], cwd=out, check=True)
    link[link.index(f"{target}/src/m2_closure.cpp.o")] = obj
    link[link.index("-o") + 1] = str(Path("count").resolve())
    subprocess.run(link, cwd=out, check=True)


def profile(end):
    pulse = ["gaussian_pulse", "2", "256", end, "0"]
    result = Path("gaussian_pulse_m2.csv")
    subprocess.run(["./sample", *pulse], check=True)
    original = result.read_bytes()
    with open("flat.txt", "w") as log:
        subprocess.run(["gprof", "-bp", "./sample", "gmon.out"], stdout=log, check=True)
    subprocess.run(["./count", *pulse], check=True)
    if original != result.read_bytes():
        raise RuntimeError("Instrumentation changed the pulse")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("--time", default=".2")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--prepare-only", action="store_true")
    mode.add_argument("--run-only", action="store_true")
    args = parser.parse_args()
    if not args.run_only:
        prepare(args.build.resolve())
    if not args.prepare_only:
        profile(args.time)
