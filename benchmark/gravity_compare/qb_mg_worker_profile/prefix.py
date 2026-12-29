"""Add the exact early-rejection diagnostic to a separate generated solver."""
from pathlib import Path
import sys

base = Path(sys.argv[1])
out = base / "prefix"
out.mkdir(exist_ok=True)


def replace(text, old, new):
    if text.count(old) != 1:
        raise ValueError(old)
    return text.replace(old, new)


level = (base / "level.ipp").read_text()
level = replace(level, "double residual(Write coarse = {}, double sum = 0.) const",
                "double residual(Write coarse = {}, double sum = 0., double limit = 0.) const")
level = replace(level, """            for (int i = 0; i < x.size(); i += 2)
                restrictRows(i / 2, 0, n);""", """            for (int i = 0; i < x.size(); i += 2) {
                if (!limit) {
                    restrictRows(i / 2, 0, n);
                    continue;
                }
                // The squared terms are nonnegative. A prefix over the
                // global cutoff is sufficient for the existing max vote
                // to reject this cycle. Always finish a possible success.
                for (int j = 0; j < n; j += 8) {
                    restrictRows(i / 2, j, std::min(j + 8, n));
                    if (std::sqrt(sum) > limit)
                        return sum;
                }
            }""")
(out / "level.ipp").write_text(level)
code = (base / "probe.cpp").read_text()
code = replace(code, "deviceFailure ? 0. : fine.residual<isolated>()",
               "deviceFailure ? 0. : fine.residual<isolated>({}, 0., wp::prefix ? tolerance : 0.)")
code = replace(code, '#include "trace.hpp"', '#include "trace.hpp"\nnamespace wp { inline bool prefix; }')
(out / "solver.cpp").write_text(code)

driver = (base / "worker.cpp").read_text()
driver = replace(driver, '#include "trace.hpp"', '#include "trace.hpp"\nnamespace wp { inline bool prefix; }')
driver = replace(driver, 'variant == "split" || variant == "both"',
                 'variant == "parallel"')
driver = replace(driver, 'wp::defer = variant == "late" || variant == "both";',
                 '''wp::defer = variant == "late";
        wp::prefix = variant == "prefix" || variant == "parallel";''')
driver = replace(driver, 'test("trace");', '')
driver = replace(driver, '{"late", "small", "large", "split", "both"}',
                 '{"prefix", "parallel", "late"}')
driver = replace(driver, '{"both", "split", "large", "small", "late"}',
                 '{"late", "parallel", "prefix"}')
(out / "run.cpp").write_text(driver)
