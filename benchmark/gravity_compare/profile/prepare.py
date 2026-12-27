"""Build diagnostic copies in the working directory. Never edit the solver."""

from pathlib import Path
import sys


def instrument(original):
    code = original

    def replace(needle, new):
        nonlocal code
        if code.count(needle) != 1:
            raise ValueError(f"Review profiling markers for {needle!r}")
        code = code.replace(needle, new)

    replace('#include "gravity_boundary.hpp"', '''#include "gravity_boundary.hpp"
#include "profile.hpp"

#ifdef FIXED_SLOTS
using Packet = double __attribute__((vector_size(64)));
void fixedSlots(double const *, Packet const *, Packet *);
#endif''')
    replace("        // Depth-first traversal", '''#ifdef SIBLINGS
#include "siblings.inc"
#endif
        // Depth-first traversal''')
    replace("                if (side == block)", '''                auto const eval = profile::now();
                if (side == block)''')
    replace("evaluate<2>(mesh, rho, box, local);\n                return;",
            """evaluate<2>(mesh, rho, box, local);
                profile::totals.evaluate += profile::ms(eval);
                return;""")
    replace("auto const& level = levels[depth + 1];", """auto const& level = levels[depth + 1];
#ifdef SIBLINGS
            // Isolated exterior parents can have fewer than eight valid children.
            if constexpr (D == 3) {
                if (sourceBox(levels[depth], box) < levels[depth].moments.size()) {
                    siblings(mesh, rho, depth, box, parent, level);
                    return;
                }
            }
#endif""")
    replace("auto field = Basis::shiftLocal(parent, table.shift[c]);", """auto const localStart = profile::now();
                auto field = Basis::shiftLocal(parent, table.shift[c]);
                profile::totals.local += profile::ms(localStart);
                auto const farStart = profile::now();""")
    replace("Tensor source;", "++profile::totals.calls[depth];\n                        Tensor source;")
    replace("downward(mesh, rho, depth + 1, target, field);",
            """profile::totals.m2l[depth] += profile::ms(farStart);
                downward(mesh, rho, depth + 1, target, field);""")
    replace("upward(rho);", """auto const start = profile::now();
            upward(rho);
            profile::totals.upward += profile::ms(start);""")
    replace("Tensor root{};", "auto const rootStart = profile::now();\n                Tensor root{};")
    replace("downward(mesh, rho, 0, {}, root);", """profile::totals.root += profile::ms(rootStart);
                downward(mesh, rho, 0, {}, root);""")
    return code


def generate(out):
    """Emit 3D p=12 constant Green slots in the same per-output source order."""
    full = [(x, n - z - x, z) for n in range(13)
            for z in range(n + 1) for x in range(n - z + 1)]
    index = {a: i for i, a in enumerate(full)}
    slots = [a for a in full if a[2] < 2 or sum(a) == 2]
    assert len(slots) == 170 and len(full) == 455
    print("using Packet = double __attribute__((vector_size(64)));", file=out)
    parts = []
    total = 0
    # Keep each function small enough to bound GCC compile-time memory.
    for start in range(0, len(slots), 8):
        name = f"part{start}"
        parts.append(name)
        print(f"[[gnu::noinline]] static void {name}(double const *__restrict__ g, "
              "Packet const *__restrict__ m, Packet *__restrict__ p) {", file=out)
        stop = min(len(slots), start + 8)
        for j, b in enumerate(slots):
            for i in range(start, stop):
                a = slots[i]
                if sum(a) + sum(b) <= 12:
                    k = index[tuple(x + y for x, y in zip(a, b))]
                    print(f"    p[{i}] += g[{k}] * m[{j}];", file=out)
                    total += 1
        print("}", file=out)
    assert total == 5794
    print("void fixedSlots(double const *g, Packet const *m, Packet *p) {", file=out)
    for name in parts:
        print(f"    {name}(g, m, p);", file=out)
    print("}", file=out)


if __name__ == "__main__":
    source = Path(sys.argv[1]).read_text()
    Path("instrumented.cpp").write_text(instrument(source))
    with Path("slots.cpp").open("w") as output:
        generate(output)
