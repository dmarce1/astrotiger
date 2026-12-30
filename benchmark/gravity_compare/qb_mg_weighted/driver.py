"""Reuse the distributed driver, timing, field digest and reference norms."""
from pathlib import Path
import sys

source, output = map(Path, sys.argv[1:])
text = source.read_text()


def replace(old, new):
    global text
    if text.count(old) != 1:
        raise ValueError(old)
    text = text.replace(old, new)


replace('#include "../problem.hpp"', '#include "sources.hpp"')
replace('#include <string>', '#include <string>\n#include <string_view>')
replace("    bool periodic;", "    bool periodic;\n    int id;")
start = text.index("        return periodic ? problems::gravityWave")
end = text.index("\n    }", start)
text = text[:start] + "        return analytic(periodic, id, x);" + text[end:]
start = text.index("    void run([[maybe_unused]]")
end = text.index("\n};", start)
text = text[:start] + r"""
    void run(int mode) const {
        std::string const prefix = std::string(family(periodic, id)) + "_";
        auto const mg = [&](std::string_view name, bool weighted, bool parallel, bool defer,
                            bool wide = false, bool color = false) {
            if (!dist::rank()) {
                setenv("OCTOII_POISSON_START", weighted ? "weighted" : "fmg", 1);
                setenv("OCTOII_POISSON_NORM", "prefix", 1);
                setenv("OCTOII_POISSON_PACK", parallel ? "parallel" : "serial", 1);
                setenv("OCTOII_POISSON_CHECK", defer ? "defer" : "each", 1);
                setenv("OCTOII_POISSON_SLAB", wide ? "wide" : "paired", 1);
            }
            auto const method = prefix + std::string(name);
            multigrid(16, method.c_str(), "tree", "spaced", color ? "color" : "paired",
                periodic || weighted ? "fine" : "one");
        };
        if (!id)
            mg("prime", false, false, false);
        if (!mode) {
            mg("original", false, false, false);
            measure<gravity::DistributedFft>((prefix + "fft4").c_str(), 0,
                periodic ? Boundary::periodic : Boundary::multipole, 3, 4);
        } else {
            if (mode >= 2) {
                mg("control", false, false, false);
                mg("weighted", true, false, false);
                mg("faces", true, true, false);
                mg("deferred", true, false, true);
                mg("wide", true, true, true, true);
                if (mode == 3)
                    mg("color", true, false, false, false, true);
            }
            mg("combined", true, true, true);
        }
    }""" + text[end:]
replace("for (int width : {64, 128, 256})", "for (int width : {8, 64, 128, 256})")
replace("            Field{int(settings[0]), width, periodic}.run(int(settings[2]));",
        """            for (int i = 0; i < (width == 8 || setting("MG_SINGLE") ? 1 : 4); ++i) {
                int const id = setting("MG_REVERSE") && i ? 4 - i : i;
                Field{int(settings[0]), width, periodic, id}.run(setting("MG_ROLE"));
            }""")
output.write_text(text)
