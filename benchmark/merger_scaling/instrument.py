"""Emit a small, build-only overlay for a frozen DWD source export."""
import argparse
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def overlay(screen, compact):
    files = {"include/merger_probe.hpp": (HERE / "probe.hpp").read_text()}

    def replace(old, new):
        nonlocal text
        if text.count(old) != 1:
            raise ValueError(f"Review changed DWD source at {old!r}")
        text = text.replace(old, new)

    def before(old, new):
        replace(old, new + "\n" + old)

    header = '#include "merger_probe.hpp"'
    text = (ROOT / "include/nuclear_dg.hpp").read_text()
    before('#include "nuclear_hydro.hpp"', header)
    if not screen:
        replace("bool ScreenCold = true", "bool ScreenCold = false")
    before("    HydroBurnStep const step", "    merger_probe::Source source{device};")
    before("        try {\n#ifdef OCTOII_NUCLEAR_CUDA", "        source.points += points;")
    files["include/nuclear_dg.hpp"] = text

    text = (ROOT / "src/gravity.cpp").read_text()
    before('#include "gravity.hpp"', header)
    # Preserve the exact scalar/Hermite selection in the generated TU.
    solve = "return impl_->opts.hermiteDegree ? impl_->solveHermite(density) : impl_->solveScalar(density);"
    replace(solve, "return merger_probe::gravity([&] { " + solve + " });")
    files["src/gravity.cpp"] = text

    text = (ROOT / "src/amr_hydro.cpp").read_text()
    before('#include "amr_parallel.hpp"', header)
    if not compact:
        replace("if (reactions && !partition_ && !weno)", "if (false && reactions && !partition_ && !weno)")
    before("            grids_[p].species_.begin(D, 0, region(p).box.volume(), plan);",
           "            if (plan != Scratch::full)\n"
           "                merger_probe::compactPatches.fetch_add(1, std::memory_order_relaxed);")
    before("            replayCpu = true;", "            ++merger_probe::fallbacks;")
    before("            if (reactions && ++reactionRetries", "            ++merger_probe::retries;")
    files["src/amr_hydro.cpp"] = text

    text = (ROOT / "src/dwd_distributed.cpp").read_text()
    before('#include "nuclear.hpp"', header)
    replace("    struct DeviceWork {", "    struct DeviceWork {\n        merger_probe::Owner watch;")
    before("            if (!dist::profile::enabled) return;", "            watch.finish(dist::rank());")
    files["src/dwd_distributed.cpp"] = text

    text = (ROOT / "src/dwd_merger.cpp").read_text()
    before('#include "nuclear_hydro.hpp"', header)
    before('#include "detonation_amr.hpp"', '#include "amr_partition.hpp"')
    before("            auto const interval = dwd::advance",
           r"""            if (std::getenv("OCTOII_MERGER_AUDIT") && amr::distributed::sites() == 2) {
                auto const owners = amr::distributed::partition<3>(mesh.layout(), s.levels, 2, true);
                std::ofstream outMap;
                outMap.exceptions(std::ios::failbit | std::ios::badbit);
                outMap.open(dir / ("owners_" + std::to_string(e.cycle) + ".txt"), std::ios::noreplace);
                outMap << s.width << ' ' << mesh.blockSize() << ' ' << std::setprecision(17) << s.length << '\n';
                for (std::size_t p = 0; p < mesh.size(); ++p) {
                    auto const &[level, box] = mesh.region(p);
                    outMap << level;
                    for (int d = 0; d < 3; ++d) outMap << ' ' << box.lowerBound(d) / mesh.blockSize();
                    outMap << ' ' << owners[p] << '\n';
                }
                outMap.close();
            }
            merger_probe::Interval probe;""")
    before("            auto const &step = interval.evolution;",
           "            probe.advanced = merger_probe::Clock::now();")
    replace("                if (!next.empty()) field.regrid(next);",
            """                if (!next.empty()) {
                    merger_probe::Phase const phase{"regrid"};
                    field.regrid(next);
                    phase.finish();
                    probe.changed = true;
                    probe.regridHwm = merger_probe::highWater();
                }""")
    before("            updateOrbit(e.orbit, mesh, field, e.time, dt,",
           "            probe.adapted = merger_probe::Clock::now();")
    before("            supernova::captureHydro(history, mesh, field, e.time,",
           "            probe.diagnosed = merger_probe::Clock::now();")
    replace("""            if (e.cycle % s.checkpoint == 0 || !advancing())
                save(mesh, s, e, history.size(), gravity);""",
            """            probe.traced = merger_probe::Clock::now();
            bool const saved = e.cycle % s.checkpoint == 0 || !advancing();
            if (saved) save(mesh, s, e, history.size(), gravity);
            probe.finish(e.cycle, mesh, step, dir, saved, SCREEN, COMPACT);
            if (std::getenv("OCTOII_MERGER_AUDIT"))
                merger_probe::snapshot(mesh, detonation::crossingRates(std::as_const(mesh)),
                    dir / ("audit_" + std::to_string(e.cycle) + ".bin"));"""
            .replace("SCREEN", str(screen).lower()).replace("COMPACT", str(compact).lower()))
    files["src/dwd_merger.cpp"] = text
    return files


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path, help="new overlay directory outside the checkout")
    parser.add_argument("--screen", choices=("on", "off"), required=True)
    parser.add_argument("--storage", choices=("full", "compact"), required=True)
    args = parser.parse_args()
    if args.destination.resolve().is_relative_to(ROOT):
        parser.error("use a fresh external scratch directory")
    files = overlay(args.screen == "on", args.storage == "compact")
    args.destination.mkdir()
    for name, data in files.items():
        path = args.destination / name
        path.parent.mkdir(exist_ok=True)
        path.write_text(data)
    print(json.dumps({k: hashlib.sha256(v.encode()).hexdigest() for k, v in files.items()}, indent=2))


if __name__ == "__main__":
    main()
