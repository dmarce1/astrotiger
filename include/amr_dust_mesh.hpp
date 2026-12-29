// Owner-local leaves shared by pressureless transport and drag.
#pragma once

#include <cstddef>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_collectives.hpp"
#include "amr_partition.hpp"
#include "dust_transport.hpp"

namespace dust {

class LeafMesh {
    friend class LeafTransport;

    int width_, levels_;
    bool reversed_;
    std::size_t bins_;
    std::vector<amr::PatchBox<3>> layout_;
    amr::LayoutIndex<3> index_;
    std::vector<std::size_t> owners_;
    std::vector<std::vector<State>> states_;

public:
    LeafMesh(int width, int levels, std::vector<amr::PatchBox<3>> layout, bool reversed = false,
        std::size_t bins = 1)
      : width_(width), levels_(levels), reversed_(reversed), bins_(bins),
        layout_(std::move(layout)), index_(amr::validateLayout(layout_, width, levels)) {
        // Both face and drag plans store patch-local cell indices as int.
        // Reject the same layout on every owner before allocating any fields.
        if (!bins_) throw std::invalid_argument("Dust requires at least one grain size");
        auto const maxCells = std::vector<State>().max_size() / bins_;
        for (auto const &patch : layout_) {
            amr::layout_detail::checkPatchSize(patch.box);
            if (std::size_t(patch.box.volume()) > maxCells)
                throw std::length_error("Dust patch is too large for this grain count");
        }
        auto const sites = amr::distributed::sites();
        owners_ = amr::distributed::partition(layout_, levels, sites, false);
        if (reversed_)
            for (auto &site : owners_) site = sites - 1 - site;
        states_.resize(layout_.size());
        for (std::size_t p = 0; p < size(); ++p)
            if (owns(p)) states_[p].resize(region(p).box.volume() * bins_);
    }

    std::size_t bins() const { return bins_; }
    bool reversed() const { return reversed_; }
    int baseWidth() const { return width_; }
    int maxLevel() const { return levels_; }
    std::size_t size() const { return layout_.size(); }
    auto const &layout() const { return layout_; }
    auto const &spatialIndex() const { return index_; }
    amr::PatchBox<3> const &region(std::size_t p) const { return layout_[p]; }
    std::size_t owner(std::size_t p) const { return owners_[p]; }
    bool owns(std::size_t p) const { return owner(p) == amr::distributed::rank(); }

    // Store all bins of each cell together in the patch and in peer packets.
    std::span<State> state(std::size_t p) { return states_[p]; }
    std::span<State const> state(std::size_t p) const { return states_[p]; }
    std::span<State> cell(std::size_t p, std::size_t i) {
        return state(p).subspan(i * bins_, bins_);
    }
    std::span<State const> cell(std::size_t p, std::size_t i) const {
        return state(p).subspan(i * bins_, bins_);
    }
};

}    // namespace dust
