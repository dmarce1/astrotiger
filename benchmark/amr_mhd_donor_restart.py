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


def window(text, resize):
    # Keep the original 334–356 diagnostic reproducible. The second
    # window loads its split and saves a new one at the old endpoint.
    first, split, stop = (340, 356, 372) if resize else (334, 340, 356)
    seed = "sheet_restart::split" if resize else "sheet_restart::start"
    saved = ('sheet_seed::Snapshot{"sheet356.bin", 0.10395451763721365}'
             if resize else "sheet_restart::split")
    text = replace_once(text, "step = post ? 334 : 237;", f"step = post ? {split} : {first};")
    text = replace_once(text, "checkpoint > (post ? 334u : 237u)",
                        f"checkpoint > {split} && checkpoint <= {stop}")
    text = replace_once(text, 'post ? sheet_seed::Snapshot{"sheet334.bin", 0.10001099685663899} : '
                        'sheet_seed::transferred', f'post ? {saved} : {seed}')
    text = replace_once(text, '            double referenceDt = 0;', f"""            if (!post && step == {split})
                sheet_seed::save(grid, time, {saved});
            double referenceDt = 0;""")
    return text, f"post ? {split + 1} : {first + 1}", stop, f"Restore step {split}"


def chain(text, root, output):
    name = "amr_mhd_donor_chain.hpp"
    (output / name).write_bytes((root / "benchmark" / name).read_bytes())
    mark = '#include "amr_mhd_stage_restart.hpp"'
    text = replace_once(text, mark, mark + '\n#include "' + name + '"')
    text = replace_once(text, "checkpoint > (post ? 334u : 237u)",
                        "checkpoint > sheet_chain::first && checkpoint <= 388")
    text = replace_once(text, 'post ? sheet_seed::Snapshot{"sheet334.bin", 0.10001099685663899} : '
                        'sheet_seed::transferred', 'sheet_chain::input')
    text = replace_once(text, "step = post ? 334 : 237;", """step = sheet_chain::first;
    sheet_chain::checkLoaded(grid);""")
    text = replace_once(text, '            double referenceDt = 0;', """            if (!post && step == 378)
                sheet_seed::save(grid, time, {"sheet378.bin", time});
            if (!post && step == 382)
                sheet_seed::save(grid, time, {"sheet382.bin", time});
            double referenceDt = 0;""")
    return text, "int(sheet_chain::first + 1)", 388, "Continue the preceding leg"


def generate(root, output, resize=False, chained=False):
    amr_mhd_donors.generate(root, output, "probe")
    actions(root, output)
    faces(root, output)
    file = output / "continuation.cpp"
    mark = '#include "amr_mhd_projection_owners.hpp"'
    text = replace_once(file.read_text(), mark, mark + '\n#include "amr_mhd_stage_restart.hpp"')
    text = replace_once(text, "d::workerTargets()[i]", "d::workerTargets()[i ^ sheet_owner::fineSite]")
    if chained:
        text, entry, stop, help_text = chain(text, root, output)
    else:
        text, entry, stop, help_text = window(text, resize)
    text = replace_once(text, "time < end && time < .105 && step < checkpoint",
                        "time < end && step < checkpoint")
    text = replace_once(text, "step == checkpoint || time >= .105", "step == checkpoint")
    text = replace_once(text, '        summary("CHECKPOINT");', """        sheet_restart::audit(step, time, grid, actual, post);
        summary("CHECKPOINT");""")

    # Keep one entry point on each locality. The original console waits
    # cooperatively for the restarted driver and services its coarse jobs.
    mark = "int main(int argc, char **argv) {"
    coarse = "1 - sheet_owner::fineSite"
    if resize or chained:
        coarse = "d::sites() == 1 ? 0u : 1 - sheet_owner::fineSite"
    clock = ", double clock" if chained else ""
    setup = ""
    if chained:
        setup = "\n    sheet_chain::configure(resume, checkpoint, clock, sheet_owner::fineSite);"
    driver = f"""void runSheet(bool resume, unsigned checkpoint{clock}) {{
    post = resume;
    patchTransfer = true;
    sheet_owner::fineSite = hpx::get_locality_id();{setup}
    std::fprintf(stderr, "Driver fine=%u coarse=%u first=%d\\n", sheet_owner::fineSite,
        {coarse}, {entry});
    verify("current_sheet_3d", true, false, false, {stop}, false, false, true, checkpoint);
}}

HPX_PLAIN_ACTION(runSheet, restartSheet_action);

"""
    text = replace_once(text, mark, driver + mark)
    text = replace_once(text, '("post", "Resume after step 334")',
                        f'("post", "{help_text}")\n'
                        '        ("reverse", "Move the restarted fine driver to locality one")')
    begin = text.index("            post = vm.count")
    last = text.index("        } catch (std::exception const &error)", begin)
    text = text[:begin] + """            require(vm.count("sustain") && vm["sustain"].as<std::string>() == "current_sheet_3d" &&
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
    if chained:
        mark = '        ("sheet-checkpoint",'
        text = replace_once(text, mark,
                            '        ("seed-clock", po::value<double>(), "Accepted input time")\n' + mark)
        mark = '            if (vm.count("reverse")) {'
        text = replace_once(text, mark, """            require(vm.count("seed-clock"), "missing seed clock");
            double const clock = vm["seed-clock"].as<double>();
""" + mark)
        text = replace_once(text, "true, checkpoint).get();", "true, checkpoint, clock).get();")
        text = replace_once(text, 'runSheet(vm.count("post") != 0, checkpoint);',
                            'runSheet(vm.count("post") != 0, checkpoint, clock);')
    if resize or chained:
        mark = '            require(vm.count("sustain")'
        text = replace_once(text, mark,
                            '            require(d::sites() <= 2, "expected one or two sites");\n' + mark)
    file.write_text(text)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--chain", action="store_true", help="Use steps 372–388 and two handoffs")
    modes.add_argument("--resize", action="store_true", help="Use steps 340–372 and split at 356")
    args = parser.parse_args()
    generate(Path(__file__).resolve().parents[1], args.output.resolve(), args.resize, args.chain)
