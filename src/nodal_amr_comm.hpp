// Peer buffers follow the canonical patch interface order, without cell IDs.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <exception>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_collectives.hpp"
#include "nodal_amr.hpp"

namespace nodal::adaptive {

using Buffers = std::vector<std::vector<double>>;
using Vote = std::array<double, 4>;

struct Serial {
    static constexpr std::size_t size = 1;
    static Vote maximum(Vote v) { return v; }
    static Buffers exchange(Buffers out) { return out; }
};

struct Communication {
    std::size_t const size = amr::distributed::sites();
    std::size_t bytes = 0, packets = 0;

    Vote maximum(Vote v) const {
        return size == 1 ? v : amr::distributed::maximum(v);
    }

    Buffers exchange(Buffers out) {
        if (size == 1) return out;
        for (auto const &row : out) {
            bytes += sizeof(double) * row.size();
            packets += !row.empty();
        }
        return amr::distributed::exchange(std::move(out));
    }
};

// Everyone completes the same phase before any owner can retry a full cycle.
// In particular, never suspend an HPX task inside a C++ exception handler.
inline Vote checked(auto &comm, auto work, Vote local = {}) {
    if (comm.size == 1) {
        work();
        return local;
    }
    double failure = 0;
    std::exception_ptr fatal;
    try {
        work();
    } catch (std::domain_error const &) {
        failure = 1;
    } catch (...) {
        fatal = std::current_exception();
        failure = 2;
    }
    local[3] = failure;
    auto const global = comm.maximum(local);
    auto const status = global[3];
    if (fatal) std::rethrow_exception(fatal);
    if (status == 2) throw std::runtime_error("Another nodal AMR owner failed");
    if (status) throw std::domain_error("Rejected nodal AMR step");
    return global;
}

inline void appendFace(std::vector<double> &row, Face const &face) {
    for (auto const &v : face) row.insert(row.end(), v.begin(), v.end());
}

class FaceExchange {
    Buffers buffers_;
    std::vector<std::size_t> offset_;
    std::exception_ptr error_;

    void attempt(auto work) {
        if (error_) return;
        try {
            work();
        } catch (...) {
            error_ = std::current_exception();
        }
    }

public:
    // Allocate the outer rows before the CFL vote. Even on a local packing
    // failure we can enter the collective with empty rows. Defer exceptions
    // until all sites are at the same acceptance vote.
    void resize(std::size_t n) {
        buffers_.resize(n);
        offset_.resize(n);
    }

    void transfer(auto &comm, auto pack, auto consume) {
        for (auto &row : buffers_) row.clear();
        attempt([&] { pack(buffers_); });
        if (error_)
            for (auto &row : buffers_) row.clear();
        buffers_ = comm.exchange(std::move(buffers_));
        std::fill(offset_.begin(), offset_.end(), 0);
        attempt([&] {
            if (buffers_.size() != offset_.size())
                throw std::runtime_error("Wrong nodal AMR peer count");
            consume(*this);
            finish();
        });
    }

    void check() {
        if (error_) std::rethrow_exception(std::exchange(error_, {}));
    }

    std::span<double const> read(std::size_t peer, std::size_t count) {
        auto const row = std::span(buffers_[peer]).subspan(offset_[peer]);
        if (row.size() < count) throw std::runtime_error("Short nodal AMR face payload");
        offset_[peer] += count;
        return row.first(count);
    }

    Face face(std::size_t peer) {
        Face result;
        auto row = read(peer, order * Gas::kFields);
        for (auto &v : result) {
            std::copy_n(row.begin(), Gas::kFields, v.begin());
            row = row.subspan(Gas::kFields);
        }
        return result;
    }

    void finish() const {
        for (std::size_t p = 0; p < buffers_.size(); ++p)
            if (offset_[p] != buffers_[p].size())
                throw std::runtime_error("Excess nodal AMR face payload");
    }
};

}    // namespace nodal::adaptive
