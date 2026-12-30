"""Generate benchmark-only copies. Refuse stale or ambiguous instrumentation."""
from pathlib import Path
import sys

src, compare, out = map(Path, sys.argv[1:])


def edit(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f"Expected one occurrence of {old!r}")
    return text.replace(old, new)


def enter(text, signature, statement):
    if text.count(signature) != 1:
        raise ValueError(signature)
    at = text.index("{", text.index(signature)) + 1
    return text[:at] + "\n        " + statement + text[at:]


def scoped(text, statement, label):
    return edit(text, statement, "{ wp::Timer clock(" + label + "); " + statement + " }")


code = (src / "amr_poisson.cpp").read_text()
code = edit(code, '#include "amr_poisson.hpp"', '#include "amr_poisson.hpp"\n#include "variants.hpp"')
parts = {}
for part in ("channels", "isolated", "level", "paired", "fmg"):
    name = f"amr_poisson_{part}.ipp"
    code = edit(code, f'#include "{name}"', f'#include "{part}.ipp"')
    parts[part] = (src / name).read_text()

code = enter(code, "void smooth(Level", "wp::Timer smoothing(wp::smooth, level.slabs.n);")
code = enter(code, "void cycle(size_t", "wp::Timer overhead(wp::control, levels[depth].slabs.n);")
code = enter(code, "double solve(Result", "wp::Timer driver(wp::control);")
code = enter(code, "double normalize(long double", "wp::Timer prep(wp::prepare);")
code = enter(code, "void restore(long double", "wp::Timer finish(wp::restore);")
code = enter(code, "double residual(double tolerance, bool final)", """wp::Timer collective(wp::vote);
        if (wp::enabled)
            ++wp::rows[0].count[wp::checks];""")
code = edit(code, "deviceFailure ? 0. : fine.residual<isolated>({}, 0., limit)",
            """[&] {
            wp::Timer localNorm(wp::check);
            return deviceFailure ? 0. : fine.residual<isolated>({}, 0., limit);
        }()""")

code = scoped(code, "level.residual<isolated>(output, 0., 0., factor);", "wp::restrictOp, level.slabs.n")
for coarse in ("coarse.phi", "scratch"):
    code = scoped(code, f"level.prolong<isolated>({coarse}, coarse.reflection);",
                  "wp::interpolate, level.slabs.n")

iso = enter(parts["isolated"], "void boundaries(", "wp::Timer wireTimer(wp::momentComm);")
iso = scoped(iso, "Expansion::appendSlab(n, fine.x.first, fine.rhs, degree, wire);", "wp::moments")
iso = edit(iso, "outside = Expansion::fillSlab", "wp::Timer fill(wp::faces);\n        outside = Expansion::fillSlab")

# Charge source/return waits separately, excluding the received slice copy.
ch = enter(parts["channels"], "hpx::future<void> send(", "wp::sent(me, peer, data.size() * sizeof(double));")
ch = enter(ch, "void redistribute(Level", """int const width = 2 * coarse.slabs.n;
        wp::Timer setup(returning ? wp::up : wp::down, width);
        auto const delay = !returning ? wp::downWait : (coarse.x.size() ? wp::upWait : wp::parked);""")
ch = edit(ch, "auto const data = incoming[next++].get();", """auto const data = [&] {
                wp::Timer waiting(delay, width);
                return incoming[next++].get();
            }();""")
ch = scoped(ch, "sent.get();", "delay, width")
ch = enter(ch, "Faces exchangeFaces(", """wp::Timer postage(wp::post, level.slabs.n);
        if (wp::enabled && level.x.size())
            ++wp::rows[wp::bin(level.slabs.n)].count[wp::rounds];""")
ch = scoped(ch, "interior();", "wp::smooth, level.slabs.n")
ch = scoped(ch, "result[d] = gets[d].get();\n                sets[d].get();", "wp::haloWait, level.slabs.n")

level = parts["level"]
level = edit(level, "if (tasks < 2)", "wp::Work profile(tasks, n);\n        if (tasks < 2)")
level = edit(level, "size_t row = task * count / tasks;", """profile.begin(task);
            size_t row = task * count / tasks;""")
level = edit(level, "row += length;\n            }", "row += length;\n            }\n            profile.finish(task);")

# Both algorithms share this timer. Include both owned black boundary
# updates here even when their schedule is separate in the older solver.
paired = edit(parts["paired"], "        level.refresh = false;", """        level.refresh = false;
        wp::Timer unpack(wp::replay, m);""")
level = edit(level, "bool refresh = true, weighted = false;",
             "bool refresh = true, weighted = false;\n    double omega = 1.15;")
level = edit(level, "old + 1.15 * (value - old)", "old + omega * (value - old)")
code = edit(code, "        smooth<isolated>(level, sweeps);", """        auto const &opts = trial::opt;
        int const turns = int(depth) >= opts.taper ? 1 : sweeps;
        level.omega = depth ? opts.intermediate : opts.pre;
        smooth<isolated>(level, depth && opts.fewerPre ? 1 : turns);""")
code = edit(code, "        smooth<isolated>(level, sweeps, fixed != 0);",
            """        level.omega = depth ? opts.intermediate : opts.post;
        smooth<isolated>(level, depth && opts.fewerPost ? 1 : turns, fixed != 0);""")
code = edit(code, "weighted && !isolated && !depth ? .55 : .5",
            "weighted ? .5 * (depth == 0 ? opts.finest : depth == 1 ? opts.next : 1.) : .5")
code = edit(code, "1.e-11 * norm;", "trial::opt.tolerance * norm;")
level = edit(level, "if (std::sqrt(sum) > limit)", """if (wp::enabled)
                        trial::scanned += double(std::min(8, n - j)) * n * 2;
                    if (std::sqrt(sum) > limit)""")
code = edit(code, """        if (nested && n > 2)
            initialize<isolated>(0);""", """        if (nested && n > 2) {
            auto const start = wp::enabled ? wp::Clock::now() : wp::Clock::time_point{};
            auto const sentBefore = bytes;
            initialize<isolated>(0);
            if (wp::enabled) {
                trial::startup = wp::elapsed(start);
                trial::firstBytes = double(bytes - sentBefore);
                trial::firstRounds = 0.;
                for (auto const &row : wp::rows)
                    trial::firstRounds += row.count[wp::rounds];
            }
        }
        if (trial::collect) trial::record<isolated>(fine, norm);""")
code = edit(code, "            if (step < fixed || step < firstCheck) {",
            """            if (trial::collect) trial::record<isolated>(fine, norm);
            if (step < fixed || step < std::max(firstCheck, trial::opt.check)) {""")


# Tomida & Stone, Eq. 18. Only change FMG full-solution interpolation.
# Use one extra coarse neighbor along each axis. Linear extrapolation
# at physical y/z boundaries is inherited from the production seed.
level = edit(level, "int const begin = isolated && !x.first ? 0 : -1;",
             """bool const higher = physical && trial::opt.quadratic;
        int const begin = higher || (isolated && !x.first) ? 0 : -1;""")
level = edit(level, "x.size() + int(!isolated || x.end < n);",
             "x.size() + int(!higher && (!isolated || x.end < n));")
level = edit(level, "                    return (9 * get(a, c)", """                    if (higher) {
                        auto const axis = [&](int y) {
                            return 30 * get(a, y) + 5 * get(b, y) - 3 * get(2 * a - b, y);
                        };
                        return (30 * axis(c) + 5 * axis(d) - 3 * axis(2 * c - d)) / 32768.;
                    }
                    return (9 * get(a, c)""")
level = edit(level, """                    phi[p++] += 3 * middle + left;
                    phi[p++] += 3 * middle + right;""", """                    if (higher) {
                        phi[p++] += 30 * middle + 5 * left - 3 * right;
                        phi[p++] += 30 * middle + 5 * right - 3 * left;
                    } else {
                        phi[p++] += 3 * middle + left;
                        phi[p++] += 3 * middle + right;
                    }""")
fmg = edit(parts["fmg"], "        cycle<isolated>(depth + 1);",
           """        cycle<isolated>(depth + 1);
        if (trial::opt.extra && depth == 0)
            cycle<isolated>(depth + 1);""")
# Do not interpolate ghost plane i=-1 from a nonexistent second coarse
# ghost. Exchange the result once per seed level and count its traffic.
fmg = edit(fmg, "        if constexpr (isolated) {\n            // The next visit",
           """        if (trial::opt.quadratic) {
            halos<isolated>(level, 0, [] {});
            halos<isolated>(level, 1, [] {});
        }
        if constexpr (isolated) {
            // The next visit""")
for name, text in (("probe.cpp", code), ("fmg.ipp", fmg), ("channels.ipp", ch), ("isolated.ipp", iso),
                   ("level.ipp", level), ("paired.ipp", paired)):
    (out / name).write_text(text)

# Reuse production problem generation, slowest-locality timing, field
# digests, analytic errors, worker-count checks and launch CPU masks.
driver = compare.read_text()
driver = edit(driver, '#include "distributed_fft.hpp"', '#include "distributed_fft.hpp"\n#include "variants.hpp"')
driver = edit(driver, "#include <string>", "#include <sstream>\n#include <string>\n#include <string_view>")
driver = edit(driver, '#include "../problem.hpp"', '#include "sources.hpp"')
driver = edit(driver, "    bool periodic;", "    bool periodic;\n    int id;")
start = driver.index("        return periodic ? problems::gravityWave")
end = driver.index("\n    }", start)
driver = driver[:start] + "        return analytic(periodic, id, x);" + driver[end:]
driver = edit(driver, "residual <= 1.e-11", "residual <= trial::opt.tolerance")
driver = edit(driver, "        double residual = 0;", """        double residual = 0;
        std::string_view const variant = std::string_view(method).substr(1);
        bool const profile = variant.starts_with("trace");
        wp::perNode = int(dist::sites()) / nodes;
        wp::Packet samples, meta;""")
driver = edit(driver, "            auto const start = Clock::now();", """            wp::rows = {};
            trial::scanned = 0.;
            wp::enabled = profile && sample;
            gravity::DistributedFft::Timings part{};
            auto const start = Clock::now();""")
driver = edit(driver, "                solver.solve();", "                solver.solve(&part);")
driver = edit(driver, "            bool valid = std::isfinite(norm);", """            wp::enabled = false;
            if ((profile || fft) && sample) {
                samples.insert(samples.end(), {ms, part.transforms, part.redistribute});
                if (profile) {
                    meta.insert(meta.end(), {trial::startup, trial::firstBytes, trial::firstRounds,
                        trial::scanned});
                    for (auto const &level : wp::rows) {
                        samples.insert(samples.end(), level.ms.begin(), level.ms.end());
                        samples.insert(samples.end(), level.count.begin(), level.count.end());
                    }
                }
            }
            bool valid = std::isfinite(norm);""")
driver = edit(driver, "        auto const rows = dist::exchange", """        trial::defects.clear();
        if constexpr (!fft) {
            if (profile || (setting("MG_HISTORY") && variant != "prime")) {
                auto next = solver.scalarSource().begin();
                each([&](int i, int j, int k) { *next++ = exact(i, j, k).density; });
                trial::collect = true;
                dist::Result proof{};
                auto const error = solver.solve(proof);
                trial::collect = false;
                if (dist::maximum({double(error != residual || proof.poissonCycles != cycles ||
                    trial::defects.size() != 4 * (cycles + 1)), 0, 0, 0})[0])
                    throw std::runtime_error("Untimed history changed the solution");
            }
        }
        for (auto const &extra : {&samples, &meta, &trial::defects})
            to[0].insert(to[0].end(), extra->begin(), extra->end());
        auto const rows = dist::exchange""")
driver = edit(driver, "        std::fflush(stdout);", r"""        if (fft || profile || !trial::defects.empty()) {
            for (size_t rank = 0; rank < rows.size(); ++rank) {
                auto const &row = rows[rank];
                size_t i = 8;
                auto const print = [&](char type, size_t count) {
                    if (!count) return;
                    std::printf("%c,%s,%s,%zu", type, periodic ? "periodic" : "isolated", method, rank);
                    for (size_t k = 0; k < count; ++k)
                        std::printf(",%.12g", row.at(i++));
                    std::putchar('\n');
                };
                print('P', samples.size());
                print('M', meta.size());
                print('H', trial::defects.size());
            }
        }
        std::fflush(stdout);""")
driver = edit(driver, "workers != size_t(setting", "workers > 4 || workers != size_t(setting")
start = driver.index("    void run([[maybe_unused]]")
end = driver.index("\n};", start)
driver = driver[:start] + r"""    void run(int) const {
        auto const test = [&](std::string name) {
            trial::select(name, periodic);
            std::string const label = std::to_string(id) + name;
            if (name == "fft4") {
                measure<gravity::DistributedFft>(label.c_str(), 0,
                    periodic ? Boundary::periodic : Boundary::multipole, 3, 4);
                return;
            }
            bool const old = name == "old" || name == "traceOld";
            bool const serial = old || name == "serial";
            if (!dist::rank()) {
                setenv("OCTOII_POISSON_START", old ? "fmg" : "weighted", 1);
                setenv("OCTOII_POISSON_NORM", "prefix", 1);
                setenv("OCTOII_POISSON_PACK", serial ? "serial" : "parallel", 1);
                setenv("OCTOII_POISSON_CHECK", old || name == "each" ? "each" : "defer", 1);
                setenv("OCTOII_POISSON_SLAB", name == "thick" ? "wide" : "paired", 1);
            }
            multigrid(name == "cut32" ? 32 : 16, label.c_str(), "tree", "spaced",
                setting("MG_COLOR") ? "color" : "paired", old && !periodic ? "one" : "fine");
        };
        if (!id)
            test("prime");
        auto const *list = std::getenv(periodic ? "MG_PER" : "MG_ISO");
        if (!list)
            throw std::runtime_error("Specify MG_PER and MG_ISO");
        std::istringstream stream(list);
        for (std::string name; stream >> name;)
            test(name);
    }""" + driver[end:]
driver = edit(driver, "            Field{int(settings[0]), width, periodic}.run(int(settings[2]));",
              """            for (int id = 0; id < (setting("MG_ALL") ? 4 : 1); ++id)
                Field{int(settings[0]), width, periodic, id}.run(int(settings[2]));""")
(out / "worker.cpp").write_text(driver)
