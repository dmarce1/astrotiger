#!/usr/bin/env python3
"""Generate a test-only launcher in the build directory, leaving production untouched."""
from pathlib import Path
import sys

text = Path("src/amr_magnetic_launch.cpp").read_text()


def insert(anchor, addition, before=False):
    global text
    if text.count(anchor) != 1:
        raise ValueError(anchor)
    text = text.replace(anchor, addition + anchor if before else anchor + addition)


insert("#include <cstddef>", "#include <chrono>\n", True)
insert('#include "amr_magnetic_launch.hpp"', '#include "amr_collectives.hpp"\n', True)
insert('#include "amr_workers.hpp"', """

namespace fault {
extern bool attach, drained, truncate, reject;
extern int injected;
}
""")
insert("std::vector<double> magneticWorker(MagneticJob job) {", """
    if (job.dimensions == -1) {
        if (job.width == 1) {
            hpx::this_thread::sleep_for(std::chrono::milliseconds(120));
        }
        if (job.order == 1) {
            throw std::runtime_error("remote failure");
        }
        if (job.order == 2) {
            return {};
        }
        return {double(job.width)};
    }""")
insert("            auto const bytes = job.bytes();", """
            if (fault::reject && job.tick == 1 && i == 1) {
                // First 2D order-three CT patch, density mode zero.
                job.data.at(3 * kModeSize<2, 3> * job.shape.at(1) * job.shape.at(2)) = -1.;
                fault::reject = false;
                ++fault::injected;
            }""")
insert("                pending[i] = reply.then", """                if (fault::attach && i + 1 == count) {
                    throw std::runtime_error("attachment failure");
                }
""", True)
insert("                reply.wait();", """
                fault::drained = reply.is_ready();""")
insert("                        unpack(i, data);", """                        if (i == 1 && fault::truncate) {
                            fault::truncate = false;
                            unpack(i, std::span<double const>(data).subspan(1));
                        }
""", True)
Path(sys.argv[1]).write_text(text)
