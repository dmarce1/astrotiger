#!/usr/bin/env python3
"""Generate a private copy for synchronized W8 DG3 CT stage observations."""

from pathlib import Path
import argparse


def replace_once(source, before, after):
    if source.count(before) != 1:
        raise ValueError(f"expected one occurrence of {before!r}")
    return source.replace(before, after)


def generate(root, output):
    # Only write new files in a separate build directory.
    src = root / "src"
    if output == root or any(output.is_relative_to(root / part)
                             for part in ("tests", "include", "src", "benchmark")):
        raise ValueError("use a separate build directory")
    unit = (src / "amr_mhd.cpp").read_text()
    stages = (src / "amr_mhd/stepping.ipp").read_text()
    test = (root / "tests/check_amr_mhd_volume.cpp").read_text()
    unit = replace_once(unit, '#include "amr_mhd.hpp"',
                        '#include "amr_mhd.hpp"\n#include "amr_mhd_stage.hpp"')
    unit = replace_once(unit, '#include "amr_mhd/stepping.ipp"',
                        '#include "observed_steps.ipp"')

    start = "    for (int attempt = 0; attempt < 12 && time + dt > time; ++attempt) {"
    observer = """    auto const initial = totals();
    auto const observe = [&](char event, int attempt) {
        if constexpr (D == 3 && N == 3) {
            if (local || ader || !ct_ || baseWidth() != 8 || maxLevel() != 1)
                throw std::runtime_error("expected synchronized DG3 CT sheet");
            if (event == 'R')
                sheet_stage::restored(*this, saved_, savedA_);
            sheet_stage::Observation row;
            for (int p = 0; p < int(size()); ++p)
                for (int c = 0; c < region(p).box.volume(); ++c)
                    row.volume.add(p, c, nodes({p, c}));
            // tracesOnly visits each fine-facing trace of the coarse cell.
            visitFluxNodes(-1, [&](Cell c, auto const &values) {
                row.trace.add(c.patch, c.index, values);
            }, true);
            row.record(*this, event, attempt, time, dt, initial);
        }
    };
    observe('E', 0);
"""
    stages = replace_once(stages, start, observer + start)
    for i, weight in enumerate(("1", "0.25", "2. / 3"), 1):
        indent = " " * (12 if i == 1 else 16)
        call = indent + f"stage(work, dt, {weight});"
        stages = replace_once(stages, call, call + f"\n{indent}observe('{i}', attempt);")
    stages = replace_once(stages, "        // HPX can suspend during restoration.",
                          "        if (!error)\n            observe('V', attempt);\n"
                          "        // HPX can suspend during restoration.")
    rollback = "        a_ = savedA_;\n        projectMagnetic();"
    stages = replace_once(stages, rollback, rollback + "\n        observe('R', attempt);")

    # Preserve the t=10 step calculation. Stop only after an accepted step.
    # The unmodified control uses --sheet-checkpoint with the resulting count.
    test = replace_once(test, "        while (time < end && (!checkpoint || step < checkpoint)) {",
                        "        while (time < end && time < .1 && (!checkpoint || step < checkpoint)) {")
    test = replace_once(test, "        require(step == checkpoint && grid.coarseFineFaces(),",
                        "        require((step == checkpoint || time >= .1) && grid.coarseFineFaces(),")
    output.mkdir(parents=True, exist_ok=False)
    for name, text in (("observed_mhd.cpp", unit), ("observed_steps.ipp", stages),
                       ("observed_volume.cpp", test)):
        (output / name).write_text(text)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    generate(Path(__file__).resolve().parents[1], args.output.resolve())
