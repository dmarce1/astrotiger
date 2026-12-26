#pragma once

#include <algorithm>
#include <array>
#include <unordered_map>
#include <vector>

#include "cuda_mhd.hpp"

namespace astro_cuda::mhd {

// Different hanging faces can write the same edge, and a fine trace can
// also feed a deeper level. Preserve the host order of conflicting accesses
// while processing independent faces and siblings in parallel. All axial
// moments of one slot move together, so only the first offset is needed.
template <int N>
void scheduleTraces(StagePlan &plan) {
    auto &faces = plan.hanging;
    if (faces.empty())
        return;
    struct Access {
        int nextRead = 0, nextWrite = 0;
    };
    std::vector<int> pass(faces.size());
    auto &end = plan.hangingEnds;
    {
        std::unordered_map<int, Access> slots;
        for (int i = 0; i < int(faces.size()); ++i) {
            auto const &f = faces[i];
            std::array<Access *, N + 1> src, dst;
            int &p = pass[i];
            for (int m = 0; m <= N; ++m) {
                src[m] = &slots[f.from + m * f.stride];
                dst[m] = &slots[f.to + m * f.stride];
                p = std::max({p, src[m]->nextRead, dst[m]->nextWrite});
            }
            for (int m = 0; m <= N; ++m) {
                src[m]->nextWrite = std::max(src[m]->nextWrite, p + 1);
                *dst[m] = {p + 1, p + 1};
            }
            if (p == int(end.size()))
                end.push_back(0);
            ++end[p];
        }
    }
    if (end.size() == 1)
        return;
    std::vector<int> next(end.size());
    for (int p = 1; p < int(end.size()); ++p) {
        next[p] = end[p - 1];
        end[p] += end[p - 1];
    }
    std::vector<StagePlan::Hanging> ordered(faces.size());
    for (int i = 0; i < int(faces.size()); ++i)
        ordered[next[pass[i]]++] = faces[i];
    faces.swap(ordered);
}

}    // namespace astro_cuda::mhd
