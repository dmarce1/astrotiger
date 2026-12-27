"""Add the opt-in Saha adapter to a private copy of the scaled Sedov sweep."""
import hashlib
import json
from pathlib import Path
import shlex
import shutil
import subprocess
import sys

work = Path.cwd()
root = work.parent
build = root / "build"
scaled = root / "positivity"
source = Path(sys.argv[1]).resolve()
inputs = ["include/options.hpp", "include/saha.hpp", "src/saha.cpp",
          "src/saha_data.hpp", "src/helmholtz_eos.cpp"]
for name in inputs:
    print(name, hashlib.sha256((source / name).read_bytes()).hexdigest(), flush=True)


def replace(path, before, after):
    file = Path(path)
    text = file.read_text()
    if text.count(before) != 1:
        raise ValueError((path, before))
    file.write_text(text.replace(before, after))


def section(path, start, stop):
    text = Path(path).read_text()
    return text[text.index(start):text.index(stop, text.index(start))]


# Keep all the measured DG and flux code at the original sweep revision.
shutil.copytree(root / "src/include", "include")
for name in ["hyper_subgrid.hpp", "positivity.hpp"]:
    shutil.copyfile(scaled / name, Path("include", name))
shutil.copyfile(scaled / "sedov.cpp", "sedov.cpp")
shutil.copyfile(source / "include/saha.hpp", "include/saha.hpp")
for name in inputs[2:]:
    shutil.copyfile(source / name, Path(name).name)

# Insert the new composition member into the old Options::Hydro layout.
replace("include/options.hpp", "#include <string>", "#include <string>\n#include <vector>")
replace("include/options.hpp", "        double abar = 12;",
        section(source / "include/options.hpp", "        struct Nucleus", "        double abar") +
        "        double abar = 12;")

# Preserve the sweep's exact-input cache. Each process has one fixed EOS.
old = root / "src/src/helmholtz_eos.cpp"
adapter = "helmholtz_eos.cpp"
begin, end = "Thermal fromEnergy(", "Thermal fromPressure("
replace(adapter, section(adapter, begin, end), section(old, begin, end))
replace(adapter, "#include <cfenv>", "#include <bit>\n#include <cfenv>")
replace(adapter, "#include <vector>", "#include <cstdint>\n#include <vector>")
replace(adapter, "        std::vector<Saved> values;",
        "        std::vector<Options::Hydro::Nucleus> mixture;\n        std::vector<Saved> values;")
replace(adapter, "cache.speedUnit != h.velocityUnit) {",
        "cache.speedUnit != h.velocityUnit ||\n        cache.mixture != h.sahaMixture) {\n"
        "        cache.mixture = h.sahaMixture;")

# Keep visit IDs independent of the checked-cell count if a step is rejected
# part way through a grid. This leaves the pre-existing no-retry IDs unchanged.
replace("include/density_limiter.hpp", "inline double worst = 0;",
        "inline std::size_t visits = 0;\ninline double worst = 0;")
replace("include/density_limiter.hpp", "checked / (width * width), swap", "visits++, swap")
replace("include/positivity.hpp", "(checked - 1) / (width * width)", "visits - 1")
replace("sedov.cpp", "#include <stdexcept>",
        "#include <cstdlib>\n#include <stdexcept>\n#include <string_view>")
replace("sedov.cpp", "    Grid grid;", r'''    auto& h = globalOptions.hydro;
    std::string_view const gas = std::getenv("SEDOV_GAS") ? std::getenv("SEDOV_GAS") : "";
    if (gas == "carbon_saha" || gas == "carbon_full") {
        h.sahaMixture = {{1, 12, 6}};
    } else if (gas == "mix_saha" || gas == "mix_full") {
        h.sahaMixture = {{0.75, 1, 1}, {0.23, 4, 2}, {0.02, 12, 6}};
    } else {
        throw std::invalid_argument("Specify SEDOV_GAS");
    }
    double ions = 0, electrons = 0;
    for (auto const& n : h.sahaMixture) {
        ions += n.fraction / n.mass;
        electrons += n.charge * (n.fraction / n.mass);
    }
    h.abar = 1 / ions;
    h.zbar = electrons / ions;
    if (gas.ends_with("_full")) {
        h.sahaMixture.clear();
    }
    std::printf("gas=%s\nabar=%.17g\nzbar=%.17g\ndensityUnit=%.17g\nvelocityUnit=%.17g\n",
        gas.data(), h.abar, h.zbar, h.densityUnit, h.velocityUnit);
    Grid grid;''')
replace("sedov.cpp", "    auto blast = ambient;", r'''    auto const a = stellar_eos::fromEnergy(1, ambient.getEnergy());
    std::printf("ambient,%.17g,%.17g,%.17g,%.17g\n",
        a.pressure, a.energy, a.temperature, a.sound);
    auto blast = ambient;''')

units = json.loads((build / "compile_commands.json").read_text())
for name in ("saha", "helmholtz_eos", "sedov"):
    base = "helmholtz_eos" if name == "saha" else name
    unit, = [u for u in units if u["file"].endswith("/" + base + ".cpp")]
    args = shlex.split(unit["command"])
    args[args.index("-I" + str(root / "src/include"))] = "-I" + str(work / "include")
    args[args.index("-c") + 1] = name + ".cpp"
    args[args.index("-o") + 1] = name + ".o"
    subprocess.run(args, check=True)

link = shlex.split((build / "CMakeFiles/sedov_density.dir/link.txt").read_text())
link[link.index("-o") + 1] = str(work / "sedov")
obj, = [i for i, word in enumerate(link) if word.endswith("sedov.cpp.o")]
link[obj] = str(work / "sedov.o")
index = link.index("libastro_helmholtz.a")
link[index:index+1] = [str(work / "helmholtz_eos.o"), str(work / "saha.o")]
subprocess.run(link, cwd=build, check=True)
