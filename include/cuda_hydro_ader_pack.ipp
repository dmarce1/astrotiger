// The serial path needs room for a whole state. A two-pass pack knows
// its final size, including all literals, before writing any of them.
void reserveEdits(std::size_t words) {
    if (words <= editWords_) return;
    edits_.reset();
    editWords_ = 0;
    edits_ = std::make_unique_for_overwrite<std::uint64_t[]>(words);
    editWords_ = words;
}

// Inside Batch. A local ADER tick owns the whole active prefix and
// reserveLimited() has already made room for the larger endpoint packet.
void packAder(auto &grids, bool first) requires(!relativistic) {
    using Edit = Change<D>;
    using Mask = typename Edit::Mask;
    constexpr int modes = Basis<D>::modes;
    constexpr int width = State::fields * modes;
    static_assert(width <= 8 * sizeof(Mask));
    static_assert(sizeof(Edit) <= sizeof(LimiterLoss<D>));

    bool const compare = std::exchange(mirror_, false);
    int const begin = first || !compare ? 0 : State::fields - 1;
    struct Range {
        std::size_t cells = 0, values = 0;
    };
    std::vector<Range> ranges(compare ? grids.size() : 0);
    // Stash masks in the dead limiter output, never over the state mirror.
    auto *scratch = reinterpret_cast<unsigned char *>(packed_.get() + count_);
    amr::forPatches(grids.size(), [&](std::size_t p) {
        int const base = offset_[p];
        if (base < 0 || base >= step_.active) return;
        auto const &fields = grids[p].state();
        auto *out = packed_.get() + base;
        Range r;
        for (std::size_t i = 0; i < fields[0][0].size(); ++i) {
            Mask changed = 0, nonzero = 0;
            for (int f = begin; f < State::fields; ++f) {
                auto &row = out[i].value[f];
                for (int m = 0; m < modes; ++m) {
                    double const x = fields[f][m][i];
                    if (compare) {
                        auto const bits = std::bit_cast<std::uint64_t>(x);
                        if (bits == std::bit_cast<std::uint64_t>(row[m])) continue;
                        Mask const bit = Mask(1) << (f * modes + m);
                        changed |= bit;
                        if (bits) nonzero |= bit;  // Preserve negative zero.
                    }
                    row[m] = x;
                }
            }
            if (changed) {
                Edit const edit{base + int(i), 0, changed, nonzero};
                std::memcpy(scratch + (base + r.cells) * sizeof(Edit), &edit, sizeof(Edit));
                ++r.cells;
                r.values += std::popcount(nonzero);
            }
        }
        if (compare) ranges[p] = r;
    });

    // Only the scan over patches is serial. Compact changed cells and
    // nonzero literals into disjoint spans of a single transfer.
    Range total;
    for (auto &r : ranges) {
        auto const n = std::exchange(r, total);
        total.cells += n.cells;
        total.values += n.values;
    }
    auto const bytes = total.cells * sizeof(Edit) + total.values * sizeof(double);
    if (!compare || total.values > std::numeric_limits<std::uint32_t>::max() ||
        bytes > std::size_t(step_.active) * sizeof(State)) {
        device_->sync(packed_.get(), nullptr, 0, 0, -1);
        return;
    }
    if (!total.cells) {
        device_->sync(nullptr, nullptr, 0, 0, -1);
        return;
    }
    // Reuse the rest of the endpoint buffer until sync consumes the
    // packet. Leave the active masks intact through the second pass.
    constexpr auto word = sizeof(std::uint64_t);
    static_assert(sizeof(Edit) % word == 0);
    auto const masks = std::size_t(step_.active) * sizeof(Edit);
    auto *packet = scratch + masks;
    if (masks + bytes > limitedStorageBytes() - count_ * sizeof(State)) {
        auto const words = bytes / word;
        if (words > editWords_) {
            // Allow small changes in the edit count across adjacent steps.
            reserveEdits(std::min(count_ * width, words + words / 16));
        }
        packet = reinterpret_cast<unsigned char *>(edits_.get());
    }
    auto *values = packet + total.cells * sizeof(Edit);
    amr::forPatches(grids.size(), [&](std::size_t p) {
        auto const end = p + 1 == ranges.size() ? total.cells : ranges[p + 1].cells;
        auto j = ranges[p].values;
        for (auto i = ranges[p].cells; i < end; ++i) {
            Edit edit;
            auto const slot = offset_[p] + (i - ranges[p].cells);
            std::memcpy(&edit, scratch + slot * sizeof(Edit), sizeof(Edit));
            edit.offset = std::uint32_t(j);
            std::memcpy(packet + i * sizeof(Edit), &edit, sizeof(Edit));
            auto const &u = packed_[edit.cell].value;
            for (auto bits = edit.nonzero; bits; bits &= bits - 1) {
                int const k = std::countr_zero(bits);
                std::memcpy(values + j++ * word, &u[k / modes][k % modes], word);
            }
        }
    });
    device_->sync(nullptr, reinterpret_cast<Edit const *>(packet), int(total.cells), bytes, -1);
}
