"""Build four independent copies from one set of OctoII sources, outside the tree."""
import os
from pathlib import Path
import shutil
import subprocess
import sys

here = Path(__file__).resolve().parent
root = here.parents[2]
src = root / "src"
flags = ["-std=c++23", "-O3", "-DNDEBUG", "-march=native", "-fno-fast-math",
         "-ffp-contract=off", "-DOCTOII_M3_LATITUDES=64", "-DOCTOII_M4_LATITUDES=64",
         "-ffunction-sections", "-fdata-sections", "-fstack-usage"]
compiler = os.getenv("CXX", "g++")


def edit(source, old, new, count=1):
    if source.count(old) != count:
        raise RuntimeError(f"expected {count} occurrences of {old!r}")
    return source.replace(old, new)


def build(name):
    out = Path(name)
    out.mkdir(exist_ok=True)
    predictor = (src / "m34_predict.hpp").read_text()
    correction = (src / "gray_slab_correction.hpp").read_text()
    if name in ("powers", "both"):
        predictor = edit(predictor, "double y, double t, double z)",
                         "double y, std::array<double, 4> const &powers, double z)")
        predictor = edit(predictor, "    double power = t;\n", "")
        predictor = edit(predictor, "V(power)", "V(powers[b - 1])")
        predictor = edit(predictor, "        power *= t;\n", "")
        predictor = edit(predictor, "    auto even = polynomial", """\
    double const t2 = t * t, t3 = t2 * t;
    std::array const powers{t, t2, t3, t3 * t};
    auto even = polynomial""")
        predictor = edit(predictor, ", x, y, t, z);", ", x, y, powers, z);", 4)
    if name in ("stop", "both"):
        correction = edit(correction, "        // Try another full step.", """\
        if (pass == 4)
            return false;
        // Try another full step.""")
    if name == "counts":
        correction = edit(correction, "// LDL", """\
#define M34_COUNTS
inline unsigned long exhausted[2]{}, accepted[2]{};
// LDL""")
        correction = edit(correction, "        // Try another full step.", """\
        if (pass == 4) ++exhausted[N - 4];
        // Try another full step.""")
        correction = edit(correction, "result = u[N]",
                          "if (pass == 4) ++accepted[N - 4];\n            result = u[N]", 2)
    (out / "m34_predict.hpp").write_text(predictor)
    (out / "gray_slab_correction.hpp").write_text(correction)
    sources = ["m3_slab.cpp", "m4_slab.cpp"]
    for source in sources:
        shutil.copyfile(src / source, out / source)
    for source in [*sources, "probe.cpp"]:
        path = here / source if source == "probe.cpp" else out / source
        obj = out / source.replace(".cpp", ".o")
        subprocess.run([compiler, *flags, "-I" + name, "-I" + str(src),
                        "-I" + str(root / "include"), "-MMD", "-c", path, "-o", obj],
                       check=True)
    subprocess.run([compiler, "-Wl,--gc-sections", out / "probe.o", out / "m3_slab.o",
                    out / "m4_slab.o", "-o", out / "probe"], check=True)


if __name__ == "__main__":
    for variant in sys.argv[1:] or ["base", "powers", "stop", "both", "counts"]:
        if variant not in ("base", "powers", "stop", "both", "counts"):
            raise ValueError(variant)
        print("building", variant, flush=True)
        build(variant)
