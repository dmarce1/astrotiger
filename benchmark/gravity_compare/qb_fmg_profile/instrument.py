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
code = edit(code, '#include "amr_poisson.hpp"', '#include "amr_poisson.hpp"\n#include "trial.hpp"')
parts = {}
for part in ("channels", "isolated", "level", "paired"):
    name = f"amr_poisson_{part}.ipp"
    code = edit(code, f'#include "{name}"', f'#include "{part}.ipp"')
    parts[part] = (src / name).read_text()

code = enter(code, "void smooth(Level", "wp::Timer smoothing(wp::smooth, level.slabs.n);")
code = enter(code, "void cycle(size_t", "wp::Timer overhead(wp::control, levels[depth].slabs.n);")
code = enter(code, "double solve(Result", "wp::Timer driver(wp::control);")
code = enter(code, "double normalize(double", "wp::Timer prep(wp::prepare);")
code = enter(code, "void restore(double", "wp::Timer finish(wp::restore);")
code = enter(code, "double residual(double tolerance, bool final)", """wp::Timer collective(wp::vote);
        if (wp::enabled)
            ++wp::rows[0].count[wp::checks];""")
code = edit(code, "deviceFailure ? 0. : fine.residual<isolated>({}, 0., limit)",
            """[&] {
            wp::Timer localNorm(wp::check);
            return deviceFailure ? 0. : fine.residual<isolated>({}, 0., limit);
        }()""")

code = scoped(code, "level.residual<isolated>(output);", "wp::restrictOp, level.slabs.n")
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

# Keep paired reconstruction consistent with the weighted black update.
paired = edit(parts["paired"], "        level.refresh = false;", """        level.refresh = false;
        {
        wp::Timer unpack(wp::replay, m);""")
paired = edit(paired, "        level.relax<isolated>(-1, 1, 1);",
              "        }\n        level.relax<isolated>(-1, 1, 1);")
paired = edit(paired, "ghost[p] = (cache[q + r] + ((dx + dy) + dz)) * (1. / 6.);",
              """double const value = (cache[q + r] + ((dx + dy) + dz)) * (1. / 6.);
                    ghost[p] = trial::relax(ghost[p], value, level.omega);""")
level = edit(level, "bool refresh = true;", """bool refresh = true;
    double omega = 1., weight = 1.;""")
level = edit(level, "phi[p] = stencil<isolated>(i, j, k, p) * (1. / 6.);",
             """double const value = stencil<isolated>(i, j, k, p) * (1. / 6.);
                    phi[p] = trial::relax(phi[p], value, omega);""")
level = edit(level, "coarse[out++] = 0.5 * block;",
             "coarse[out++] = (sourceOnly ? 0.5 : 0.5 * weight) * block;")
level = edit(level, "if (std::sqrt(sum) > limit)", """if (wp::enabled)
                        trial::scanned += double(std::min(8, n - j)) * n * 2;
                    if (std::sqrt(sum) > limit)""")
code = edit(code, "        smooth<isolated>(level, sweeps);",
            """        level.omega = level.slabs.n >= 16 ? trial::before : 1.;
        level.weight = depth ? 1. : trial::scale;
        smooth<isolated>(level, sweeps);""")
code = edit(code, "        smooth<isolated>(level, sweeps, fixed != 0);",
            """        level.omega = level.slabs.n >= 16 ? trial::after : 1.;
        smooth<isolated>(level, sweeps, fixed != 0);""")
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
code = edit(code, "            if (step < fixed) {",
            """            if (trial::collect) trial::record<isolated>(fine, norm);
            if (step < fixed) {""")

for name, text in (("probe.cpp", code), ("channels.ipp", ch), ("isolated.ipp", iso),
                   ("level.ipp", level), ("paired.ipp", paired)):
    (out / name).write_text(text)

# Reuse production problem generation, slowest-locality timing, field
# digests, analytic errors, worker-count checks and launch CPU masks.
driver = compare.read_text()
driver = edit(driver, '#include "distributed_fft.hpp"', '#include "distributed_fft.hpp"\n#include "trial.hpp"')
driver = edit(driver, "#include <string>", "#include <sstream>\n#include <string>\n#include <string_view>")
driver = edit(driver, "        double residual = 0;", """        double residual = 0;
        std::string_view const variant(method);
        bool const profile = variant == "trace";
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
            if (profile || variant.starts_with("w")) {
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
driver = driver[:start] + """    void run(int) const {
        int const group = setting("MG_GROUP");
        auto const test = [&](std::string const &name) {
            char const *smooth = periodic ? "fine" : "one";
            int pre = 100, post = 100, weight = 100;
            char mode = 'd';
            if (name.starts_with("w") && std::sscanf(name.c_str(),
                "w%d_%d_%d_%c", &pre, &post, &weight, &mode) != 4)
                throw std::runtime_error("Invalid weight code");
            trial::before = pre / 100.;
            trial::after = post / 100.;
            trial::scale = weight / 100.;
            if (!dist::rank()) {
                setenv("OCTOII_POISSON_START", "fmg", 1);
                setenv("OCTOII_POISSON_NORM", "prefix", 1);
            }
            if (mode == 'o') smooth = "one";
            if (mode == 'f') smooth = "fine";
            if (mode == 't') smooth = "full";
            auto const *exchange = setting("MG_COLOR") ? "color" : "paired";
            multigrid(16, name.c_str(), "tree", "spaced", exchange, smooth);
        };
        test("prime");
        if (!group) {
            test("production");
            measure<gravity::DistributedFft>("fft4", 0,
                periodic ? Boundary::periodic : Boundary::multipole, 3, 4);
        } else {
            test("base");
            if (group != 2) test("trace");
            if (auto const *list = std::getenv("MG_LIST")) {
                std::istringstream stream(list);
                for (std::string item; stream >> item;) test(item);
            }
            test("repeat");
        }
    }""" + driver[end:]
(out / "worker.cpp").write_text(driver)
