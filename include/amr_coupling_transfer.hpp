// Transfer the coarse inputs to the finer patch owners and return the
// restricted solved states. Both ends derive packet order from CouplingPlan.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <exception>
#include <optional>
#include <span>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

#include <hpx/collectives/channel_communicator.hpp>
#include <hpx/hpx.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_coupling.hpp"

namespace amr::distributed {

struct CouplingTraffic {
    std::size_t bytes = 0, packets = 0, inputs = 0, replies = 0;
    std::size_t gasFiner = 0, lightFiner = 0;
};

class CouplingLinks {
    using Row = std::span<double>;
    using Values = std::span<double const>;
    using Packet = std::vector<double>;
    using Buffers = std::vector<Packet>;
    using Key = std::tuple<bool, int, int>;

    struct Cursor {
        Key last{false, -1, -1};
        std::size_t offset = 0;
        bool first(CouplingTile const &tile) {
            if (last == tile.donor()) return false;
            last = tile.donor();
            return true;
        }
    };

    std::size_t me_ = rank(), count_ = sites();
    std::optional<hpx::collectives::channel_communicator> channel_;

    // Finish each local phase before deciding whether the next communication
    // can begin. Empty owners take part in the vote, never in a data gather.
    static void checked(auto const &work) {
        std::exception_ptr error;
        try {
            work();
        } catch (...) {
            error = std::current_exception();
        }
        if (maximum({double(bool(error)), 0., 0., 0.})[0]) {
            if (error) std::rethrow_exception(error);
            throw std::runtime_error("A peer rejected the gas-radiation exchange");
        }
    }

    static Row append(Packet &data, std::size_t n) {
        auto const start = data.size();
        data.resize(start + n);
        return Row(data).subspan(start);
    }

    // Channels carry no headers or cell coordinates. A previous phase is
    // completely drained before its tag can be reused, including on a veto.
    void transfer(Buffers &out, std::vector<std::size_t> const &expected,
        std::size_t tag, CouplingTraffic &traffic) const {
        if (count_ == 1) return;
        namespace c = hpx::collectives;
        std::vector<hpx::future<void>> sent;
        for (std::size_t i = 0; i < count_; ++i) {
            if (out[i].empty()) continue;
            ++traffic.packets;
            traffic.bytes += out[i].size() * sizeof(double);
            sent.push_back(c::set(*channel_, c::that_site_arg{i}, std::move(out[i]),
                c::tag_arg{tag}));
        }
        std::exception_ptr failure;
        for (std::size_t i = 0; i < count_; ++i) {
            if (!expected[i]) continue;
            try {
                out[i] = c::get<Packet>(*channel_, c::that_site_arg{i}, c::tag_arg{tag}).get();
                if (out[i].size() != expected[i])
                    throw std::runtime_error("Wrong gas-radiation packet length");
            } catch (...) {
                if (!failure) failure = std::current_exception();
            }
        }
        for (auto &send : sent) {
            try {
                send.get();
            } catch (...) {
                if (!failure) failure = std::current_exception();
            }
        }
        if (failure) std::rethrow_exception(failure);
    }

public:
    // One coordinated source stream per driver. Reuse across regrids.
    CouplingLinks() {
        if (count_ == 1) return;
        namespace c = hpx::collectives;
        channel_.emplace(c::create_channel_communicator("/octoII/coupling/fields/",
            c::num_sites_arg{count_}, c::this_site_arg{me_}).get());
    }

    // Gas packets contain six DG fields in and five out (no density
    // update). Light packets are always Hx, Hy, Hz, Er. The source writes
    // *only* scratch through solve/store. A single nonthrowing publication
    // follows every owner's final validation, including idle localities.
    template <std::size_t Modes>
    CouplingTraffic exchange(CouplingPlan const &plan, auto const &gas, MeshStamp g,
        auto const &light, MeshStamp l, auto &source) const {
        static_assert(Modes > 0 && noexcept(source.publish()));
        auto const visit = [&](auto const &apply) { plan.visit(gas, g, light, l, apply); };
        auto const inputs = [](CouplingTile const &t) { return t.gasCoarse ? 6 * Modes : 4; };
        auto const outputs = [](CouplingTile const &t) { return t.gasCoarse ? 5 * Modes : 4; };

        CouplingTraffic traffic;
        Buffers requests(count_), replies(count_);
        std::vector<std::size_t> required(count_), returned(count_);
        std::vector<Cursor> sent(count_), received(count_);
        checked([&] {
            if (!plan.matches(g, l)) throw std::logic_error("Stale AMR coupling plan");
            source.prepare();
            visit([&](CouplingTile const &tile, std::size_t src, std::size_t dst) {
                if (src == dst) return;
                if (src == me_) {
                    if (sent.at(dst).first(tile)) {
                        source.read(tile, append(requests[dst], inputs(tile)));
                        ++traffic.inputs;
                    }
                    returned[dst] += outputs(tile);
                } else {
                    if (received.at(src).first(tile)) required[src] += inputs(tile);
                    received[src].offset += outputs(tile);
                }
            });
            for (std::size_t i = 0; i < count_; ++i) {
                replies[i].reserve(received[i].offset);
                received[i] = {};
            }
        });
        checked([&] {
            transfer(requests, required, 0, traffic);
            visit([&](CouplingTile const &tile, std::size_t src, std::size_t dst) {
                if (src == dst || dst != me_) return;
                auto &cursor = received[src];
                auto const n = inputs(tile);
                if (cursor.first(tile)) cursor.offset += n;
                auto const in = Values(requests[src]).subspan(cursor.offset - n, n);
                source.solve(tile, in, append(replies[src], outputs(tile)));
                ++traffic.replies;
                // Count completed remote fine leaves at the solver only. Ties
                // need an exchange too, but are neither refinement direction.
                if (tile.depth || tile.levels) {
                    auto &count = tile.gasCoarse ? traffic.lightFiner : traffic.gasFiner;
                    count += tile.leaves().volume();
                }
            });
        });
        requests.clear();
        checked([&] {
            transfer(replies, returned, 1, traffic);
            // Only a partially covered coarse cell needs a stack. Consume
            // complete sibling groups as in RadiationHydro::visit, without
            // allocating a scratch field on the common finest grid.
            using Result = std::array<double, 5 * Modes>;
            std::vector<Result> sums;
            std::array<double, 6 * Modes> local;
            Result answer;
            visit([&](CouplingTile const &tile, std::size_t src, std::size_t dst) {
                if (src != me_) return;
                std::size_t const n = outputs(tile);
                Values value;
                if (dst == me_) {
                    Row const input = Row(local).first(inputs(tile));
                    source.read(tile, input);
                    source.solve(tile, input, Row(answer).first(n));
                    value = Values(answer).first(n);
                } else {
                    auto &cursor = sent[dst].offset;
                    value = Values(replies[dst]).subspan(cursor, n);
                    cursor += n;
                }
                if (tile.depth) {
                    if (sums.size() < std::size_t(tile.depth)) sums.resize(tile.depth);
                    auto node = tile.node;
                    for (int k = tile.depth; k > 0; --k) {
                        int const c = childIndex(node);
                        auto sum = Row(sums[k - 1]).first(n);
                        if (!c) std::fill(sum.begin(), sum.end(), 0.);
                        source.restrictChild(tile.gasCoarse, c, value, sum);
                        if (c + 1 != refinementPower(3)) return;
                        value = sum;
                        node = parent(node);
                    }
                }
                source.store(tile, value);
            });
            if constexpr (requires { source.validate(); }) source.validate();
        });
        source.publish();
        return traffic;
    }
};

}    // namespace amr::distributed
