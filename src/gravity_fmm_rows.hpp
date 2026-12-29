#pragma once

#include <bit>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

namespace gravity::detail::fmm_kernel {

// One mask per 32 boxes. Every occupied box has its original FP64 tensor,
// including a zero monopole with nonzero higher moments. Prefix counts are
// size_t so the global tensor count is independent of the mask width.
template <class Tensor>
class MomentRows {
    struct Group {
        std::size_t first;
        std::uint32_t mask;
    };

    std::size_t boxes_, used_ = 0;
    std::vector<Group> groups_;
    std::unique_ptr<Tensor[]> rows_;

    static std::uint32_t bit(std::size_t i) {
        return std::uint32_t{1} << (i % 32);
    }

    std::size_t index(std::size_t i) const {
        if (dense())
            return i;
        auto const& group = groups_[i / 32];
        return group.first + std::popcount(group.mask & (bit(i) - 1));
    }

public:
    explicit MomentRows(std::size_t boxes)
      : boxes_(boxes)
      , groups_((boxes + 31) / 32) {}

    void clear() {
        for (auto& group : groups_)
            group.mask = 0;
    }

    void mark(std::size_t i) {
        groups_[i / 32].mask |= bit(i);
    }

    void prepare(bool all = false) {
        std::size_t count = 0;
        if (all) {
            count = boxes_;
        } else {
            for (auto& group : groups_) {
                group.first = count;
                count += std::popcount(group.mask);
            }
        }
        if (count != used_) {
            // No values survive a rebuild. Release the previous allocation
            // first, including when occupancy falls after a dense solve.
            rows_.reset();
            used_ = 0;
            if (count)
                rows_ = std::make_unique_for_overwrite<Tensor[]>(count);
            used_ = count;
        }
    }

    std::size_t size() const { return boxes_; }
    bool dense() const { return used_ == boxes_; }
    bool active(std::size_t i) const { return dense() || (groups_[i / 32].mask & bit(i)); }

    // Dense SIMD traversals can access data() directly.
    Tensor const* data() const { return rows_.get(); }
    Tensor& operator[](std::size_t i) { return rows_[index(i)]; }
    Tensor const& operator[](std::size_t i) const { return rows_[index(i)]; }
    std::size_t bytes() const {
        return groups_.capacity() * sizeof(Group) + used_ * sizeof(Tensor);
    }
};

}    // namespace gravity::detail::fmm_kernel
