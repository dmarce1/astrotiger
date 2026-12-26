#pragma once

#include <algorithm>
#include <cstddef>
#include <vector>

#include "amr_exchange.hpp"
#include "amr_parallel.hpp"

namespace amr {

// A face can run as soon as all earlier contributions to either cell have
// been lifted. Each wave visits a destination cell at most once. Retain
// the original index of the coarse/fine correction through the permutation.
class FaceSchedule {
    struct Work {
        size_t face, mixed;
    };
    std::vector<std::vector<Work>> waves_;

    void schedule(auto const &layout, std::vector<Interface> const &interfaces) {
        std::vector<size_t> offsets(layout.size());
        size_t n = 0;
        for (size_t p = 0; p < layout.size(); ++p) {
            offsets[p] = n;
            n += layout[p].box.volume();
        }
        std::vector<unsigned> next(n);
        size_t mixed = 0;
        for (size_t i = 0; i < interfaces.size(); ++i) {
            auto const &face = interfaces[i];
            auto &left = next[offsets[face.left.patch] + face.left.index];
            auto &right = next[offsets[face.right.patch] + face.right.index];
            unsigned const wave = std::max(left, right);
            if (waves_.size() == wave) {
                waves_.emplace_back();
            }
            waves_[wave].push_back({i, mixed});
            mixed += face.half >= 0;
            left = wave + 1;
            right = wave + 1;
        }
    }

public:
    void clear() {
        waves_.clear();
    }

    void forFaces(auto const &layout, std::vector<Interface> const &interfaces,
        auto const &solve) {
        if (!getOptions().amr.parallel || layout.size() < 2 || patchWorkers() < 2) {
            size_t mixed = 0;
            for (auto const &face : interfaces) {
                solve(face, mixed);
                mixed += face.half >= 0;
            }
            return;
        }
        if (waves_.empty()) {
            schedule(layout, interfaces);
        }
        for (auto const &wave : waves_) {
            forPatches(wave.size(), [&](size_t i) {
                auto const &work = wave[i];
                solve(interfaces[work.face], work.mixed);
            });
        }
    }
};

}    // namespace amr
