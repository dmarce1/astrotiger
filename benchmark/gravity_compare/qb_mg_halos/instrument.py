"""Prepare an uninstrumented MG reference and an independent diagnostic copy."""
from pathlib import Path
import sys

src, out = map(Path, sys.argv[1:])


def edit(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f"Expected one match for {old!r}")
    return text.replace(old, new)


def enter(text, signature, code):
    if text.count(signature) != 1:
        raise ValueError(signature)
    pos = text.index("{", text.index(signature)) + 1
    return text[:pos] + "\n        " + code + text[pos:]


# Both builds keep the distributed multipole solver and omit FFT dispatch.
flag = "#ifdef OCTOII_DISTRIBUTED_GRAVITY"
access = (src / "amr_poisson_access.ipp").read_text()
last = access.rindex(flag)
(out / "access.ipp").write_text(access[:last].replace(flag, "#if 0") + access[last:])
code = (src / "amr_poisson.cpp").read_text()
code = edit(code, '#include "amr_poisson_access.ipp"', '#include "access.ipp"')
code = edit(code, '#include "distributed_fft.hpp"', '#include "trace.hpp"')
code = edit(code, '    std::optional<gravity::DistributedFft> fft;', '')
code = edit(code, flag + '\n        if (method == gravity::Method::fft)',
            '#if 0\n        if (method == gravity::Method::fft)')
(out / "plain.cpp").write_text(code)

level = (src / "amr_poisson_level.ipp").read_text()
channel = (src / "amr_poisson_channels.ipp").read_text()
code = edit(code, '#include "amr_poisson_level.ipp"', '#include "level.ipp"')
code = edit(code, '#include "amr_poisson_channels.ipp"', '#include "channels.ipp"\n#include "paired.ipp"')
level = edit(level, '    Slabs slabs;', '''    Slabs slabs;
    std::array<std::vector<double>, 2> black;
    bool refresh = true;''')
code = edit(code, '        double const tolerance = 1.e-11 * norm;',
            '        fine.refresh = true;\n        double const tolerance = 1.e-11 * norm;')
code = edit(code, '        smooth<isolated>(level, 2);',
            '''        if (depth)
            level.refresh = true;
        smooth<isolated>(level, halo::sweeps(level.slabs.n, level.slabs.active, n, false));''')
code = edit(code, 'smooth<isolated>(level, 2, fixed != 0);',
            'smooth<isolated>(level, halo::sweeps(level.slabs.n, level.slabs.active, n, true), fixed != 0);')
code = edit(code, 'm <= threshold ? 1 : std::min(count, m / 2)',
            'm <= threshold ? 1 : std::min(count, m / (halo::mode == halo::four ? 4 : 2))')
code = enter(code, "void smooth(Level", """bool const small = halo::mode == halo::small || halo::mode == halo::small32;
        if (!fixed && level.slabs.active > 2 &&
            (halo::mode == halo::pair || (small && level.slabs.n <= 64))) {
            for (int sweep = 0; sweep < sweeps; ++sweep)
                paired<isolated>(level);
            return;
        }""")

# Charge only exclusive driver time. Inactive coarse ranks can post their
# return receive before the coarse solve even starts on the other ranks.
code = edit(code, '            auto const interior = [&] {',
            '            auto const interior = [&] {\n                halo::Timer compute(halo::other);')
channel = enter(channel, "hpx::future<void> send(", "halo::count(me, peer, data.size() * sizeof(double));")
channel = enter(channel, "void redistribute(Level",
                "halo::Timer work(returning ? halo::up : halo::down, 2 * coarse.slabs.n);")
channel = edit(channel, '        size_t next = 0;', '''        halo::Timer wait(!returning ? halo::waitDown :
            (coarse.x.size() ? halo::waitUp : halo::waitingForReturn), 2 * coarse.slabs.n);
        size_t next = 0;''')
channel = edit(channel, '        auto const faces = exchangeFaces',
               '        halo::Timer messages(halo::faces, m);\n        auto const faces = exchangeFaces')
channel = edit(channel, '        Faces result;', '''        halo::Timer wait(halo::waitFaces, level.slabs.n);
        Faces result;''')
channel = edit(channel, '        bool const pair = !isolated && active == 2;\n        size_t const size',
               '''        if (halo::trace)
            ++halo::rows[halo::bin(level.slabs.n)].rounds;
        bool const pair = !isolated && active == 2;
        size_t const size''')
for name, text in (("probe.cpp", code), ("level.ipp", level), ("channels.ipp", channel)):
    (out / name).write_text(text)
