#!/usr/bin/env python3
"""Apply the same two clock reads to each distributed MHD patch stage."""
from pathlib import Path
import sys

file = Path(sys.argv[1])
source = file.read_text()
anchor = "void MHD<D, N>::patchTerms(int first, int last, int tick, double fineDt) {"
if source.count(anchor) != 1 or "terms_ns=" in source:
    raise ValueError("Expected one uninstrumented patchTerms implementation")
source = source.replace("#include <cmath>", "#include <chrono>\n#include <cmath>\n#include <cstdio>\n#include <cstdlib>")
source = source.replace('#include "amr_collectives.hpp"', '#include <sys/resource.h>\n\n#include "amr_collectives.hpp"')
insert = r"""
    using Clock = std::chrono::steady_clock;
    bool const timing = std::getenv("ASTROTIGER_TIME_PROBLEM") != nullptr;
    struct Totals {
        Clock::duration elapsed{};
        int stages = 0;
        ~Totals() {
            if (!stages) return;
            rusage usage{};
            getrusage(RUSAGE_SELF, &usage);
            auto const ns = std::chrono::duration_cast<std::chrono::nanoseconds>(elapsed).count();
            std::fprintf(stderr, "terms_ns=%lld peak_kib=%ld stages=%d\n",
                static_cast<long long>(ns), usage.ru_maxrss, stages);
        }
    };
    static Totals total;
    struct Sample {
        Clock::time_point start;
        ~Sample() {
            if (start == Clock::time_point{}) return;
            total.elapsed += Clock::now() - start;
            ++total.stages;
        }
    } sample{timing ? Clock::now() : Clock::time_point{}};
"""
source = source.replace(anchor, anchor + insert)
memory = r"""
    if (std::getenv("MHD_ACCOUNT")) {
        struct Owner {
            size_t words = 0, cells = 0, patches = 0;
        };
        std::vector<Owner> owners(ownerSites_);
        size_t waitingCells = 0;
        for (size_t p = 0; p < size(); ++p) {
            if (owners_[p] && active(p)) {
                auto &owner = owners[owners_[p]];
                bool const wait = tick >= 0 && tick % ticks(p) != 0;
                size_t const cells = region(p).box.volume();
                owner.cells += cells;
                ++owner.patches;
                owner.words += cells * termStride(wait);
                if (wait) waitingCells += cells;
            }
        }
        size_t in = 0, out = 0, largestIn = 0, largestOut = 0;
        size_t activePeers = 0, descriptor = 0, largestDescriptor = 0;
        for (auto const &owner : owners) {
            if (!owner.patches) continue;
            ++activePeers;
            size_t const request = owner.words * sizeof(double);
            size_t const reply = owner.cells * termStride(false) * sizeof(double);
            size_t const shape = (D + 1) * owner.patches * sizeof(int);
            in += request;
            out += reply;
            largestIn = std::max(largestIn, request + shape);
            largestOut = std::max(largestOut, reply);
            descriptor += shape;
            largestDescriptor = std::max(largestDescriptor, shape);
        }
        std::fprintf(stderr, "account patches=%zu sites=%zu peers=%zu waiting=%zu request=%zu "
            "shapes=%zu response=%zu max_request_with_shape=%zu max_response=%zu max_shape=%zu "
            "job_size=%zu vector_size=%zu index_size=%zu\n", size(), ownerSites_, activePeers,
            waitingCells, in, descriptor, out, largestIn, largestOut, largestDescriptor,
            sizeof(distributed::MagneticJob), sizeof(std::vector<double>), sizeof(int));
    }
"""
marker = "    // Morton ownership" if "    // Morton ownership" in source else "    auto const count = ownerSites_;"
if source.count(marker) != 1:
    raise ValueError(marker)
file.write_text(source.replace(marker, memory + marker))
