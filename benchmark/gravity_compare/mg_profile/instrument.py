"""Build a private MG-only profile translation unit, never edit the source tree."""
from pathlib import Path
import sys

src = Path(sys.argv[1]) / "src"
out = Path(sys.argv[2])
code = (src / "amr_poisson.cpp").read_text()
faces = (src / "amr_poisson_isolated.ipp").read_text()
access = (src / "amr_poisson_access.ipp").read_text()


def edit(s, a, b):
    if s.count(a) != 1:
        raise ValueError(f"Expected one site for {a!r}, found {s.count(a)}")
    return s.replace(a, b)


def enter(s, start, body):
    i = s.index("{", s.index(start)) + 1
    return s[:i] + "\n        " + body + s[i:]


# This benchmark links only the CPU MG and multipole objects. Retain both
# multigrid accessors but compile out the unrelated optional FFT dispatch.
flag = "#ifdef OCTOII_DISTRIBUTED_GRAVITY"
last = access.rindex(flag)
access = access[:last].replace(flag, "#if 0") + access[last:]
(out / "access.ipp").write_text(access)
code = edit(code, '#include "amr_poisson_access.ipp"', '#include "access.ipp"')
code = edit(code, '#include "distributed_fft.hpp"', '#include "trace.hpp"')
code = edit(code, '    std::optional<gravity::DistributedFft> fft;', '')
code = edit(code, flag + '\n        if (method == gravity::Method::fft)',
            '#if 0\n        if (method == gravity::Method::fft)')

# Reuse isolated channel initialization, sequence and slice routing.
faces = edit(faces, "        if (count > 1) {\n            static size_t id = 0;", """        startChannels();
    }
    void startChannels() {
        if (count > 1) {
            static size_t id = 0;""")
code = edit(code, '        sends.resize(count);',
            '        if (mg::direct)\n            startChannels();\n        sends.resize(count);')
code = edit(code, '        if (degree >= 0)', '        if (degree >= 0 || mg::direct == 2)')
code = edit(code, '        auto const incoming = x.size() > 2 ?',
            '        auto const incoming = mg::direct ? periodicDirect(std::move(outgoing), interior) :\n'
            '            x.size() > 2 ?')
code = edit(code, '#include "amr_poisson_isolated.ipp"',
            '#include "faces.ipp"\n#include "channel.ipp"')

# The halo timer excludes the overlapping update in the interior lambda.
faces = edit(faces, '        std::array<hpx::future<Packet>, 2> incoming;',
             '        mg::Halo measure(level.slabs.n, bytes, packets);\n'
             '        std::array<hpx::future<Packet>, 2> incoming;')
code = edit(code, '        // Pack directly into HPX',
            '        mg::Halo measure(m, bytes, packets);\n        // Pack directly into HPX')
code = edit(code, '            auto const interior = [&] {',
            '            auto const interior = [&] {\n                mg::Timer compute(mg::smooth);')
for signature, phase in [
    ("void smooth(Level", "smooth"), ("void redistribute(Level", "remap"),
    ("double ordered(", "fold"), ("double residual(double", "residual"),
    ("double normalize(", "source"), ("void restore(double", "restore")]:
    code = enter(code, signature, f"mg::Timer scope(mg::{phase});")
faces = enter(faces, "void boundaries(double", "mg::Timer scope(mg::boundary);")
code = enter(code, "void transfer()", "if (mg::enabled) ++mg::sample.transfers;")
code = edit(code, "            level.residual<isolated>(output);",
            "            mg::Timer defect(mg::restrictDefect);\n            level.residual<isolated>(output);")
for arg in ["coarse.phi", "scratch"]:
    p = f"            level.prolong<isolated>({arg}, coarse.reflection);"
    code = edit(code, p, "            mg::Timer interp(mg::prolong);\n" + p)
code = edit(code, "            transfer();\n        }\n        if constexpr (mean)",
            "            mg::Timer link(mg::chain);\n            transfer();\n        }\n        if constexpr (mean)")
code = edit(code, "    void transfer() {", """    std::array<double, 4> maximum(std::array<double, 4> values) {
        mg::Timer reduce(mg::vote);
        if (mg::enabled) ++mg::sample.reductions;
        return amr::distributed::maximum(values);
    }

    void transfer() {""")
(out / "faces.ipp").write_text(faces)
(out / "probe.cpp").write_text(code)
