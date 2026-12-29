"""Instrument private build-tree copies of the distributed CPU multigrid code."""
from pathlib import Path
import subprocess
import sys

src, out = map(Path, sys.argv[1:3])


def original(name):
    # This study injects its own tree and strided owners. Instrument the
    # pre-production implementation, including its matching packet format.
    if len(sys.argv) == 4:
        return (Path(sys.argv[3]) / name).read_text()
    revision = "fae2fb6576bf4d939ab35c866b3f124a5be8aec3"
    return subprocess.check_output(
        ["git", "-C", str(src), "show", f"{revision}:src/{name}"], text=True)


def edit(s, a, b):
    if s.count(a) != 1:
        raise ValueError(f"Expected one site for {a!r}, found {s.count(a)}")
    return s.replace(a, b)


def enter(s, signature, statement):
    i = s.index("{", s.index(signature)) + 1
    return s[:i] + "\n        " + statement + s[i:]


code = original("amr_poisson.cpp")
level = original("amr_poisson_level.ipp")
access = original("amr_poisson_access.ipp")
faces = original("amr_poisson_isolated.ipp")
channel = original("amr_poisson_channels.ipp")

# Link the MG-only probe independently of the uninstrumented FFT comparison.
flag = "#ifdef OCTOII_DISTRIBUTED_GRAVITY"
last = access.rindex(flag)
access = access[:last].replace(flag, "#if 0") + access[last:]
for a, b in (("access", "access"), ("isolated", "faces"), ("level", "level"), ("channels", "channels")):
    code = edit(code, f'"amr_poisson_{a}.ipp"', f'"{b}.ipp"')
code = edit(code, '#include "distributed_fft.hpp"', '#include "trace.hpp"')
code = edit(code, '    std::optional<gravity::DistributedFft> fft;', '')
code = edit(code, flag + '\n        if (method == gravity::Method::fft)',
            '#if 0\n        if (method == gravity::Method::fft)')
code = edit(code, '#include "channels.ipp"', '#include "channels.ipp"\n#include "controls.ipp"')

# Keep logical coordinates unchanged. Select nested sets of physical
# owners instead of repeatedly contracting the ranks toward locality 0.
code = edit(code, "    int n, active;", "    int n, active, stride = 1;")
code = enter(code, "Range range(int site)", """if (site % stride)
            return {n, n};
        site /= stride;""")
code = code.replace(", active] = ", ", active, stride] = ")
level = edit(level, "bool host = true)", "bool host = true, int stride = 1)")
level = edit(level, "slabs{n, sites}", "slabs{n, sites, stride}")
code = edit(code, """            int const active = m <= threshold ? 1 : std::min(count, m / 2);
            levels.emplace_back(m, active, me, !gpu);""",
            """            int const cap = mg::mode == mg::fewer ? m / 4 : m / 2;
            int const active = m <= threshold ? 1 : std::min(count, cap);
            int const spacing = mg::spaced() ? levels.front().slabs.active / active : 1;
            levels.emplace_back(m, active, me, !gpu, spacing);""")
channel = edit(channel, "auto const [m, active]", "auto const [m, active, stride]")
channel = edit(channel, "int peer = me +", "int peer = me / level.slabs.stride +")
channel = edit(channel, "            gets[d] =", "            peer *= level.slabs.stride;\n            gets[d] =")

# Diagnostic controls. The delayed check deliberately uses foreknowledge of
# the test fields. It is only a bound on the benefit of fewer checks.
code = edit(code, "if (step < fixed)", "if (step < fixed || (mg::mode == mg::delayed && step < 12))")
code = edit(code, "        chain(wire, [&] {", """        if (mg::enabled)
            ++mg::sample.sums;
        if (mg::sums()) {
            if (me < active) {
                sum = fold(sum);
                invalid = !std::isfinite(sum);
            }
            pairwise(sum, wire);
        } else chain(wire, [&] {
            mg::Timer local(mg::fold);""")
code = edit(code, "return me ? levels.front().residual", "return me && !mg::sums() ? levels.front().residual")
faces = edit(faces, "        chain(wire, [&] { Expansion::appendSlab(n, fine.x.first, fine.rhs, degree, wire); });",
             """        auto const append = [&] {
            mg::Timer local(mg::moment);
            Expansion::appendSlab(n, fine.x.first, fine.rhs, degree, wire);
        };
        {
            mg::Timer links(mg::momentLink);
            if (mg::expansion()) {
                if (me <= last)
                    append();
                tree(wire, [&](Read data) {
                    wire.front() = std::max(wire.front(), data.front());
                    for (size_t i = 1; i < data.size(); ++i)
                        wire[i] += data[i];
                });
            } else {
                chain(wire, append);
            }
        }""")

# Nested timers record exclusive wall time on the driver. Post and wait do
# not include overlapped interior arithmetic. Remap bins use the fine width.
for signature, phase in [
    ("void smooth(Level", "smooth"), ("double ordered(", "fold"),
    ("double residual(double", "residual"), ("double normalize(", "source"),
    ("void restore(double", "restore")]:
    code = enter(code, signature, f"mg::Timer scope(mg::{phase});")
code = edit(code, "        } else chain(wire, [&] {", """        } else {
            mg::Timer links(mg::scalarLink);
            chain(wire, [&] {""")
code = edit(code, "        });\n        if constexpr (mean)", "            });\n        }\n        if constexpr (mean)")
code = edit(code, '            auto const interior = [&] {',
            '            auto const interior = [&] {\n                mg::Timer compute(mg::interior);')
code = edit(code, "            level.residual<isolated>(output);",
            "            mg::Timer defect(mg::restrictDefect);\n            level.residual<isolated>(output);")
for arg in ("coarse.phi", "scratch"):
    p = f"            level.prolong<isolated>({arg}, coarse.reflection);"
    code = edit(code, p, "            mg::Timer interp(mg::prolong);\n" + p)
faces = enter(faces, "void boundaries(double", "mg::Timer boundary(mg::boundary);")
faces = edit(faces, "        if (count > 1) {", "        if (count > 1) {\n            mg::Timer cast(mg::broadcast);")
channel = enter(channel, "hpx::future<void> send(", "mg::account(me, peer, data.size() * sizeof(double));")
channel = enter(channel, "void redistribute(Level", "mg::Timer work(mg::remap, 2 * coarse.slabs.n);")
channel = edit(channel, "        size_t next = 0;", "        mg::Timer wait(mg::remapWait, 2 * coarse.slabs.n);\n        size_t next = 0;")
channel = edit(channel, "        auto const faces = exchangeFaces", "        mg::Timer halo(mg::halo, m);\n        auto const faces = exchangeFaces")
channel = edit(channel, "        Faces result;", "        mg::Timer wait(mg::haloWait, level.slabs.n);\n        Faces result;")
for name, source in (("probe.cpp", code), ("access.ipp", access), ("faces.ipp", faces),
                     ("level.ipp", level), ("channels.ipp", channel)):
    (out / name).write_text(source)
