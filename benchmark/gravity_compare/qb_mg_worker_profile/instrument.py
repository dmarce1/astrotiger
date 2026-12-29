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
code = edit(code, '#include "amr_poisson.hpp"', '#include "amr_poisson.hpp"\n#include "trace.hpp"')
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
code = enter(code, "double residual(double tolerance)", """wp::Timer collective(wp::vote);
        if (wp::enabled)
            ++wp::rows[0].count[wp::checks];""")
code = edit(code, "deviceFailure ? 0. : fine.residual<isolated>()",
            """[&] {
            wp::Timer localNorm(wp::check);
            return deviceFailure ? 0. : fine.residual<isolated>();
        }()""")
code = edit(code, "if (step < fixed) {", "if (step < fixed || (wp::defer && step < 10)) {")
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

level = edit(parts["level"], "count * n * stride / 16384", "count * n * stride / wp::grain")
level = edit(level, "if (tasks < 2)", "wp::Work profile(tasks, n);\n        if (tasks < 2)")
level = edit(level, "size_t row = task * count / tasks;", """profile.begin(task);
            size_t row = task * count / tasks;""")
level = edit(level, "row += length;\n            }", "row += length;\n            }\n            profile.finish(task);")

# Optional parallel replay. Preserve the serial version for the base profile.
paired = edit(parts["paired"], "        level.refresh = false;", """        level.refresh = false;
        {
        wp::Timer unpack(wp::replay, m);""")
paired = edit(paired, "        if (size) {\n            level.relax<isolated>(-1",
              "        }\n        if (size) {\n            level.relax<isolated>(-1")
paired = edit(paired, "            q = 0;\n            visit(i, 1, [&](int j, int k, size_t p) {",
              "            auto const black = [&](int j, int k, size_t p, size_t q) {")
paired = edit(paired, """v[p] = (cache[q++] + ((dx + dy) + dz)) * (1. / 6.);
            });""", """v[p] = (cache[q] + ((dx + dy) + dz)) * (1. / 6.);
            };
            if (wp::split && m >= 128 && level.workers > 1) {
                level.rows(1, [&](int, int begin, int end) {
                    size_t index = size_t(begin) * (m / 2);
                    for (int j = begin; j < end; ++j)
                        for (int k = (i + j + 1) & 1; k < m; k += 2)
                            black(j, k, level.at(i, j, k), index++);
                });
            } else {
                q = 0;
                visit(i, 1, [&](int j, int k, size_t p) { black(j, k, p, q++); });
            }""")

for name, text in (("probe.cpp", code), ("channels.ipp", ch), ("isolated.ipp", iso),
                   ("level.ipp", level), ("paired.ipp", paired)):
    (out / name).write_text(text)

# Reuse production problem generation, slowest-locality timing, field
# digests, analytic errors, worker-count checks and launch CPU masks.
driver = compare.read_text()
driver = edit(driver, '#include "distributed_fft.hpp"', '#include "distributed_fft.hpp"\n#include "trace.hpp"')
driver = edit(driver, "#include <string>", "#include <string>\n#include <string_view>")
driver = edit(driver, "        double residual = 0;", """        double residual = 0;
        std::string_view const variant(method);
        bool const profile = variant == "trace";
        wp::grain = variant == "small" ? 4096 : variant == "large" ? 65536 : 16384;
        wp::split = variant == "split" || variant == "both";
        wp::defer = variant == "late" || variant == "both";
        wp::perNode = int(dist::sites()) / nodes;
        wp::Packet samples;""")
driver = edit(driver, "            auto const start = Clock::now();", """            wp::rows = {};
            wp::enabled = profile && sample;
            gravity::DistributedFft::Timings part{};
            auto const start = Clock::now();""")
driver = edit(driver, "                solver.solve();", "                solver.solve(&part);")
driver = edit(driver, "            bool valid = std::isfinite(norm);", """            wp::enabled = false;
            if ((profile || fft) && sample) {
                samples.insert(samples.end(), {ms, part.transforms, part.redistribute});
                if (profile) {
                    for (auto const &level : wp::rows) {
                        samples.insert(samples.end(), level.ms.begin(), level.ms.end());
                        samples.insert(samples.end(), level.count.begin(), level.count.end());
                    }
                }
            }
            bool valid = std::isfinite(norm);""")
driver = edit(driver, "        auto const rows = dist::exchange", """        to[0].insert(to[0].end(), samples.begin(), samples.end());
        auto const rows = dist::exchange""")
driver = edit(driver, "        std::fflush(stdout);", r"""        if (fft || profile) {
            for (size_t rank = 0; rank < rows.size(); ++rank) {
                auto const &row = rows[rank];
                std::printf("P,%s,%s,%zu", periodic ? "periodic" : "isolated", method, rank);
                for (size_t i = 8; i < row.size(); ++i)
                    std::printf(",%.9g", row[i]);
                std::putchar('\n');
            }
        }
        std::fflush(stdout);""")
driver = edit(driver, "    if (settings[0] < 1 || settings[1] != dist::sites())",
              "    if (settings[0] < 1 || settings[1] != dist::sites() || settings[2] != 3)")
driver = edit(driver, "workers != size_t(setting", "workers > 4 || workers != size_t(setting")
start = driver.index("    void run([[maybe_unused]]")
end = driver.index("\n};", start)
driver = driver[:start] + """    void run(int) const {
        int const group = setting("MG_GROUP");
        auto const test = [&](char const *name) {
            multigrid(16, name, "tree", "spaced", "paired", periodic ? "fine" : "one");
        };
        if (!group) {
            test("production");
            measure<gravity::DistributedFft>("fft4", 0,
                periodic ? Boundary::periodic : Boundary::multipole, 3, 4);
        } else {
            test("base");
            test("trace");
            if (group >= 2) {
                if (group == 2) {
                    for (auto name : {"late", "small", "large", "split", "both"})
                        test(name);
                } else {
                    for (auto name : {"both", "split", "large", "small", "late"})
                        test(name);
                }
                test("repeat");
            }
        }
    }""" + driver[end:]
(out / "worker.cpp").write_text(driver)
