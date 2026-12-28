#!/usr/bin/env python3
"""Generate the private pressure experiment for a saved step-201 sheet."""

import argparse
from pathlib import Path

import amr_mhd_continue
from amr_mhd_stages import replace_once


def generate(root, output):
    amr_mhd_continue.generate(root, output, extended=True)
    target = output / "continuation.cpp"
    text = replace_once(target.read_text(), '#include "amr_mhd_projection.hpp"',
                        '#include "amr_mhd_projection.hpp"\n#include "amr_mhd_projection_balance.hpp"\n'
                        '#include "amr_mhd_stage_seed.hpp"')
    text = replace_once(text, "namespace d = amr::distributed;",
                        "namespace d = amr::distributed;\nbool patchTransfer = false;")
    text = replace_once(text, "d::sites() == 2 && mixed && checkpoint > 171",
                        "d::sites() <= 2 && mixed && checkpoint > 201")
    text = replace_once(text, "projection replay requires two sites and mixed checkpoint beyond 171",
                        "expected one or two sites and a mixed checkpoint beyond 201")
    text = replace_once(text, "            if (step == 171) {\n                serial.emplace(grid);"
                        "\n                reference = actual;\n            }\n", "")
    text = replace_once(text, "    double const end = sustain ? data.endTime() : 1.e-5;", """
    sheet_pressure::control();
    time = sheet_seed::load(grid);
    step = 201;
    if (d::sites() == 2)
        serial.emplace(grid);
    check();
    double const end = sustain ? data.endTime() : 1.e-5;""")
    text = replace_once(text, "        if (serial)\n            identical(*serial, grid, &mesh",
                        """        double const extra = sheet_pressure::retry(mesh, report, failed,
            patchTransfer, stepOnce, [&] {
                if (serial && &mesh == &*serial)
                    identical(*serial, grid, &reprojection);
            });
        if (extra > 0)
            return extra;
        require(mesh.lastFineSteps() == fineSteps && mesh.lastCellUpdates() == updates,
            "changed accepted clock on pressure retry");
        if (serial)
            identical(*serial, grid, &mesh""")
    text = replace_once(text, '        ("mixed-retry",', '        ("patch-transfer", '
                        '"Permit a bounded same-patch energy transfer")\n        ("mixed-retry",')
    text = replace_once(text, '            if (vm.count("sustain")) {',
                        '            patchTransfer = vm.count("patch-transfer") != 0;\n'
                        '            if (vm.count("sustain")) {')
    target.write_text(text)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    generate(Path(__file__).resolve().parents[1], args.output.resolve())
