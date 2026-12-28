#!/usr/bin/env python3
"""Extend the paired projection replay to the first accepted step at t >= 0.1."""

import argparse
from pathlib import Path

import amr_mhd_projection
import amr_mhd_stages
from amr_mhd_stages import replace_once


def generate(root, output, extended=False):
    # The observation generator creates a fresh directory and rejects
    # existing paths. Only the private copies below are instrumented.
    amr_mhd_stages.generate(root, output)
    test = output / "continuation.cpp"
    amr_mhd_projection.generate(root / "tests/check_amr_mhd_volume.cpp", test)
    text = test.read_text()
    if extended:
        # Preserve the original probe through the 183rd accepted step.
        text = replace_once(text, "sheet_probe::retry(mesh, report, failed, stepOnce);",
                            "sheet_probe::retry(mesh, report, failed, stepOnce, step >= 183);")
    # Keep the original endpoint in timeStep(). Stop at a whole interval.
    text = replace_once(text, "        while (time < end && (!checkpoint || step < checkpoint)) {",
                        "        while (time < end && time < .1 && step < checkpoint) {")
    text = replace_once(text, "        require(step == checkpoint && grid.coarseFineFaces(),",
                        "        require((step == checkpoint || time >= .1) && grid.coarseFineFaces(),")
    test.write_text(text)

    source = output / "observed_mhd.cpp"
    source.write_text(replace_once(source.read_text(), '#include "amr_mhd_stage.hpp"',
                                   '#include "amr_mhd_stage_work.hpp"'))
    steps = output / "observed_steps.ipp"
    text = replace_once(steps.read_text(), "    auto const initial = totals();",
                        "    sheet_stage::Work cost;\n    auto const initial = totals();")
    call = "            row.record(*this, event, attempt, time, dt, initial);"
    text = replace_once(text, call, call + """
            if (!owners_.empty()) {
                if (event == 'E')
                    cost.plan(*this, owners_, plan_.interfaces, edges_);
                else if (event != 'R')
                    cost.record(event, traffic_);
            }""")
    steps.write_text(text)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--extended", action="store_true", help="allow 32 blocks from step 184")
    args = parser.parse_args()
    generate(Path(__file__).resolve().parents[1], args.output.resolve(), args.extended)
