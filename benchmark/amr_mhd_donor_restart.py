#!/usr/bin/env python3
"""Generate the private W8 CT restart and locality-exchange diagnostic."""

import argparse
from pathlib import Path

import amr_mhd_donors
from amr_mhd_stages import replace_once


def actions(root, output):
    # Reverse the location of the driver, not the deterministic logical
    # patch order. Both magnetic and electric batches address the peer.
    launch = (root / "src/amr_magnetic_launch.cpp").read_text()
    launch = replace_once(launch, "sites.at(i), std::move(jobs[i])",
                          "sites.at(i ^ rank()), std::move(jobs[i])")
    (output / "observed_launch.cpp").write_text(launch)

    donors = (root / "tests/amr_mhd_stage_donors.hpp").read_text()
    mark = "inline Slot slot;"
    donors = replace_once(donors, mark, mark + "\ninline unsigned fineSite = 0;")
    donors = replace_once(donors, "hpx::get_locality_id() == 1",
                          "hpx::get_locality_id() == 1 - fineSite")
    donors = replace_once(donors, "    if (slot.initial.empty()) {", """
    require(hpx::get_locality_id() == 1 - fineSite, "wrong coarse stage locality");
    if (slot.initial.empty()) {""")
    (output / "amr_mhd_stage_donors.hpp").write_text(donors)
    owners = (root / "tests/amr_mhd_projection_owners.hpp").read_text()
    owners = replace_once(owners, "workerTargets().at(1)", "workerTargets().at(1 - fineSite)")
    owners = replace_once(owners, "hpx::get_locality_id() == 0", "hpx::get_locality_id() == fineSite")
    (output / "amr_mhd_projection_owners.hpp").write_text(owners)


def faces(root, output):
    # Validate the reply before either lift. Discard each recomputation
    # immediately. There is no second face array over the hierarchy.
    unit = output / "observed_mhd.cpp"
    text = replace_once(unit.read_text(), '#include "amr_mhd/flux.ipp"',
                        '#include "observed_flux.ipp"')
    mark = '#include "amr_mhd_stage_donors.hpp"'
    unit.write_text(replace_once(text, mark, mark + '\n#include "amr_mhd_stage_restart.hpp"'))
    flux = (root / "src/amr_mhd/flux.ipp").read_text()
    mark = "        applyFlux<true>(f, receiveFlux(*plan, owner, f.axis), reg, weight, leftActive, rightActive, span);"
    flux = replace_once(flux, mark, """        auto const received = receiveFlux(*plan, owner, f.axis);
        if constexpr (D == 3 && N == 3 && !ader) {
            auto const local = faceFlux<false>(f, span, tick);
            sheet_restart::compare(received, local, f.axis, f.half);
        }
        applyFlux<true>(f, received, reg, weight, leftActive, rightActive, span);""")
    (output / "observed_flux.ipp").write_text(flux)


def generate(root, output):
    amr_mhd_donors.generate(root, output, "probe")
    actions(root, output)
    faces(root, output)
    file = output / "continuation.cpp"
    mark = '#include "amr_mhd_projection_owners.hpp"'
    text = replace_once(file.read_text(), mark, mark + '\n#include "amr_mhd_stage_restart.hpp"')
    text = replace_once(text, "d::workerTargets()[i]", "d::workerTargets()[i ^ sheet_owner::fineSite]")
    text = replace_once(text, "step = post ? 334 : 237;", "step = post ? 340 : 334;")
    text = replace_once(text, "checkpoint > (post ? 334u : 237u)", "checkpoint > 340 && checkpoint <= 356")
    text = replace_once(text, 'post ? sheet_seed::Snapshot{"sheet334.bin", 0.10001099685663899} : '
                        'sheet_seed::transferred', 'post ? sheet_restart::split : sheet_restart::start')
    text = replace_once(text, '            double referenceDt = 0;', """            if (!post && step == 340)
                sheet_seed::save(grid, time, sheet_restart::split);
            double referenceDt = 0;""")
    text = replace_once(text, "time < end && time < .105 && step < checkpoint",
                        "time < end && step < checkpoint")
    text = replace_once(text, "step == checkpoint || time >= .105", "step == checkpoint")
    text = replace_once(text, '        summary("CHECKPOINT");', """        sheet_restart::audit(step, time, grid, actual, post);
        summary("CHECKPOINT");""")

    # Keep one entry point on each locality. The original console waits
    # cooperatively for the restarted driver and services its coarse jobs.
    mark = "int main(int argc, char **argv) {"
    text = replace_once(text, mark, """void runSheet(bool resume, unsigned checkpoint) {
    post = resume;
    patchTransfer = true;
    sheet_owner::fineSite = hpx::get_locality_id();
    std::fprintf(stderr, "Driver fine=%u coarse=%u first=%d\\n", sheet_owner::fineSite,
        1 - sheet_owner::fineSite, post ? 341 : 335);
    verify("current_sheet_3d", true, false, false, 356, false, false, true, checkpoint);
}

HPX_PLAIN_ACTION(runSheet, restartSheet_action);

""" + mark)
    text = replace_once(text, '("post", "Resume after step 334")',
                        '("post", "Restore step 340")\n'
                        '        ("reverse", "Move the restarted fine driver to locality one")')
    first = text.index("            post = vm.count")
    last = text.index("        } catch (std::exception const &error)", first)
    text = text[:first] + """            require(vm.count("sustain") && vm["sustain"].as<std::string>() == "current_sheet_3d" &&
                vm["solver"].as<std::string>() == "hlld" && vm.count("mixed-retry") &&
                vm.count("patch-transfer") && vm.count("sheet-checkpoint") &&
                !vm.count("subcycle") && !vm.count("retry-ct") && !vm.count("sheet-retry"),
                "expected synchronized private sheet");
            unsigned const checkpoint = vm["sheet-checkpoint"].as<unsigned>();
            require(checkpoint <= vm["steps"].as<unsigned>(), "checkpoint beyond step limit");
            if (vm.count("reverse")) {
                require(vm.count("post") && d::sites() == 2, "reverse needs a two-site restart");
                sheet_owner::fineSite = 1;
                hpx::async<restartSheet_action>(d::workerTargets().at(1), true, checkpoint).get();
            } else {
                runSheet(vm.count("post") != 0, checkpoint);
            }
""" + text[last:]
    file.write_text(text)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    generate(Path(__file__).resolve().parents[1], args.output.resolve())
