"""Add phase clocks and exact work counters to a scratch copy of the CPU FMM."""

from pathlib import Path
import sys


def instrument(source):
    def change(marker, replacement):
        nonlocal source
        if source.count(marker) != 1:
            raise ValueError(f"Review solver marker {marker!r}")
        source = source.replace(marker, replacement)

    change('#include "gravity_boundary.hpp"',
           '#include "diagnostic.hpp"\n#include "gravity_boundary.hpp"')
    change("upward(rho);", """auto const t = diagnostic::cpu();
            upward(rho);
            diagnostic::data.upward += diagnostic::cpu() - t;""")
    change("Tensor root{};", "auto const tr = diagnostic::cpu();\n                Tensor root{};")
    change("downward(mesh, rho, 0, {}, root);", """diagnostic::data.root += diagnostic::cpu() - tr;
                downward(mesh, rho, 0, {}, root);
                auto const tg = diagnostic::cpu();""")
    change("            } else {\n                cube<D>(-1, 2,",
           """                diagnostic::data.gauge += diagnostic::cpu() - tg;
            } else {
                cube<D>(-1, 2,""")
    change("Green const parent = Basis::expand(local);",
           "auto const ts = diagnostic::cpu();\n            Green const parent = Basis::expand(local);")
    change("if (periodic && level.dense)", """auto const tm = diagnostic::cpu();
                    diagnostic::data.shift += tm - ts;
                    diagnostic::current = &diagnostic::data.levels.at(depth);
                    if (periodic && level.dense)""")
    change("sparseM2L(level, target, valid, field);", """sparseM2L(level, target, valid, field);
                    diagnostic::current->translations += diagnostic::cpu() - tm;""")
    change("packet(green[entry.kernel], w);", """++diagnostic::current->packets;
                        diagnostic::current->occupied += lanes;
                        packet(green[entry.kernel], w);""")
    change("if (live < lanes / 4 + 1) {", """if (live < lanes / 4 + 1) {
                diagnostic::current->scalar += live;""")
    change("packet(green, w);", """++diagnostic::current->packets;
            diagnostic::current->occupied += live;
            packet(green, w);""")
    change("auto const& leaf = levels.back();\n            std::array<double, volume<D>(B)>",
           """auto const td = diagnostic::cpu();
            auto const& leaf = levels.back();
            std::array<double, volume<D>(B)>""")
    change("auto const* weights = direct.data()", """diagnostic::data.directPairs += volume<D>(B);
                    auto const* weights = direct.data()""")
    change("cube<D>(0, B, [&](Index cell) {\n                Index x{};", """auto const te = diagnostic::cpu();
            diagnostic::data.direct += te - td;
            cube<D>(0, B, [&](Index cell) {
                Index x{};""")
    change("values[i] + (D == 3 ? far / B : far);\n            });", """values[i] + (D == 3 ? far / B : far);
            });
            diagnostic::data.evaluate += diagnostic::cpu() - te;""")
    # All profiled inputs hit the packed path (including dense folded levels).
    change("auto field = Basis::shiftLocal(parent, table.shift[c]);",
           """throw std::runtime_error("Unsupported scalar traversal in diagnostic");
                auto field = Basis::shiftLocal(parent, table.shift[c]);""")
    return source


if __name__ == "__main__":
    print(instrument(Path(sys.argv[1]).read_text()))
