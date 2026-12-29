#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

#include "amr_exchange.hpp"
#include "amr_parallel.hpp"

namespace amr {

// A face can run as soon as all earlier contributions to either cell have
// been lifted. Each wave visits a destination cell at most once. Retain
// the original index of the coarse/fine correction through the permutation.
class FaceSchedule {
    struct Work {
        std::uint32_t face, mixed;
    };
    std::vector<std::vector<Work>> waves_;

    using Solve = void (*)(void const *, Interface const &, size_t);
    void dispatch(std::vector<Interface> const &interfaces, bool parallel,
        void const *context, Solve solve) const;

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
            waves_[wave].push_back({std::uint32_t(i), std::uint32_t(mixed)});
            mixed += face.half >= 0;
            left = wave + 1;
            right = wave + 1;
        }
    }

public:
    void clear() {
        waves_.clear();
    }

    template <typename Layout, typename F>
    void forFaces(Layout const &layout, std::vector<Interface> const &interfaces, F const &solve) {
        // The number of earlier mixed faces cannot exceed the current
        // face index. Use the original size_t serial walk for larger lists.
        bool const parallel = getOptions().amr.parallel && layout.size() > 1 &&
            interfaces.size() <= std::numeric_limits<std::uint32_t>::max() && patchWorkers() > 1;
        if (parallel && waves_.empty()) {
            schedule(layout, interfaces);
        }
        dispatch(interfaces, parallel, &solve, [](void const *context, Interface const &face, size_t mixed) {
            (*static_cast<F const *>(context))(face, mixed);
        });
    }
};

}    // namespace amr
