#!/usr/bin/env python3
"""Generate a private CT donor probe and a post-step-334 continuation."""

import argparse
from pathlib import Path

import amr_mhd_neighbors
from amr_mhd_stages import replace_once


def generate(root, output, mode):
    amr_mhd_neighbors.generate(root, output)
    target = output / "continuation.cpp"
    text = replace_once(target.read_text(), "time < .1 && step < checkpoint",
                        "time < .105 && step < checkpoint")
    text = replace_once(text, "step == checkpoint || time >= .1",
                        "step == checkpoint || time >= .105")
    seed = 'sheet_seed::Snapshot{"sheet334.bin", 0.10001099685663899}'
    if mode == "capture":
        mark = "            double referenceDt = 0;"
        text = replace_once(text, mark, f"""            if (step == 334)
                sheet_seed::save(grid, time, {seed});
""" + mark)
    else:
        # The oracle retains the original pressure plan. Only the actual
        # two-locality mesh inside this private executable uses the vote.
        text = replace_once(text, '#include "amr_mhd_projection_neighbors.hpp"',
                            '#include "amr_mhd_projection_owners.hpp"')
        text = replace_once(text, "bool patchTransfer = false;",
                            "bool patchTransfer = false, post = false;")
        text = replace_once(text, '        ("patch-transfer",',
                            '        ("post", "Resume after step 334")\n        ("patch-transfer",')
        text = replace_once(text, '            patchTransfer = vm.count("patch-transfer") != 0;',
                            '            post = vm.count("post") != 0;\n'
                            '            patchTransfer = vm.count("patch-transfer") != 0;')
        text = replace_once(text, "time = sheet_seed::load(grid, sheet_seed::transferred);",
                            f"time = sheet_seed::load(grid, post ? {seed} : sheet_seed::transferred);")
        text = replace_once(text, "step = 237;", "step = post ? 334 : 237;")
        text = replace_once(text, "checkpoint > 237", "checkpoint > (post ? 334u : 237u)")
        text = replace_once(text, "checkpoint beyond 237", "checkpoint beyond the selected seed")
        mark = "        failed = {};"
        text = replace_once(text, mark, mark + """
        bool const peer = &mesh == &grid && serial.has_value();
        if (peer)
            sheet_owner::begin(mesh, step + 1);""")
        text = replace_once(text, "sheet_pressure::retry<sheet_pressure::Adjacent<true>>(mesh,",
                            "sheet_owner::retry(peer, mesh,")
        worker(root, output)
    target.write_text(text)


def worker(root, output):
    unit = output / "observed_mhd.cpp"
    source = replace_once(unit.read_text(), '#include "amr_mhd_stage_work.hpp"',
                          '#include "amr_mhd_stage_work.hpp"\n#include "amr_mhd_stage_donors.hpp"')
    unit.write_text(replace_once(source, '#include "amr_mhd/patch_terms.ipp"',
                                 '#include "observed_patches.ipp"'))
    patch = (root / "src/amr_mhd/patch_terms.ipp").read_text()
    mark = "    std::span<double const> input(job.data);"
    patch = replace_once(patch, mark, """    if constexpr (D == 3 && N == 3)
        sheet_owner::receive(job);
""" + mark)
    (output / "observed_patches.ipp").write_text(patch)
    steps = output / "observed_steps.ipp"
    text = replace_once(steps.read_text(),
                        "            owners_ = distributed::partition<D, std::uint32_t>(layout_, "
                        "levels_, sites, weighted);",
                        """            owners_.resize(size());
            for (size_t p = 0; p < size(); ++p)
                owners_[p] = region(p).level == 0;""")
    steps.write_text(text)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("mode", choices=["capture", "probe"])
    args = parser.parse_args()
    generate(Path(__file__).resolve().parents[1], args.output.resolve(), args.mode)
