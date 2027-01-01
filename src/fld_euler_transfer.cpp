#include <algorithm>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_coupling.hpp"
#include "fld_euler_detail.hpp"

namespace fld {
namespace ed = euler_detail;

std::size_t Euler::Impl::project(Impl &next) {
    namespace dist = amr::distributed;
    constexpr dist::MeshStamp from{1, 0}, to{2, 0};
    std::size_t const stride = groups + 6 * kModeSize<3, Gas::order>;
    using Key = std::pair<int, int>;
    auto const me = dist::rank(), sites = dist::sites();
    gas.prepareProjection();
    dist::CouplingPlan const plan(gas, from, next.gas, to);
    // Reuse the gas/light intersection traversal with old and new meshes
    // in those roles. Both peers infer the key order, so neither keys nor
    // repeated children of an injected donor travel over the wire.
    auto visit = [&](auto const &apply) {
        plan.visit(gas, from, next.gas, to, [&](auto const &t, auto coarse, auto fine) {
            auto const &patch = (t.gasCoarse ? next.gas : gas).region(t.finePatch);
            Key const parent{t.coarse.patch, t.coarse.index};
            forEach(t.leaves(), [&](auto const &x) {
                Key const leaf{t.finePatch, int(patch.box.flatten(x))};
                if (t.gasCoarse) apply(parent, leaf, coarse, fine, 1.);
                else {
                    double const h = 1. / amr::refinementPower(t.depth + t.levels);
                    apply(leaf, parent, fine, coarse, h * h * h);
                }
            });
        });
    };
    std::size_t sent = 0;
    std::vector<std::vector<Key>> receive(sites);
    std::vector<std::vector<double>> rows(sites);
    if (sites > 1) {
        std::vector<std::vector<Key>> send(sites);
        visit([&](Key old, Key, auto src, auto dst, double) {
            if (src == dst) return;
            auto &keys = src == me ? send[dst] : receive[src];
            if (keys.empty() || keys.back() != old) keys.push_back(old);
        });
        for (std::size_t p = 0; p < sites; ++p) {
            for (auto *keys : {&send[p], &receive[p]}) {
                std::sort(keys->begin(), keys->end());
                keys->erase(std::unique(keys->begin(), keys->end()), keys->end());
            }
            auto &out = rows[p];
            out.reserve(stride * send[p].size());
            for (auto const &[q, j] : send[p]) {
                for (auto const &field : std::as_const(gas).state(q))
                    for (auto const &mode : field) out.push_back(mode[j]);
                auto const *row = light.data() + groups * (offsets[q] + j);
                out.insert(out.end(), row, row + groups);
            }
            sent += out.size() * sizeof(double);
        }
        rows = dist::exchange(std::move(rows));
    }
    Gas::Donor const donor = [&](std::size_t p, std::size_t j) {
        auto const peer = gas.owner(p);
        Key const key{int(p), int(j)};
        auto const &keys = receive[peer];
        auto const it = std::lower_bound(keys.begin(), keys.end(), key);
        if (it == keys.end() || *it != key || rows[peer].size() != stride * keys.size())
            throw std::logic_error("Missing FLD gas donor");
        return rows[peer].data() + stride * (it - keys.begin());
    };
    if (!gas.projectOwners(next.gas, donor))
        throw std::runtime_error("FLD gas remap rejected by moment repair");
    ed::checked([&] {
        next.gas.checkOwnedRestart(true);
        visit([&](Key old, Key dest, auto src, auto dst, double weight) {
            if (dst != me) return;
            auto const [p, j] = old;
            auto const *row = src == me ? light.data() + groups * (offsets[p] + j)
                                        : donor(p, j) + (stride - groups);
            auto *out = next.light.data() + groups * (next.offsets[dest.first] + dest.second);
            for (std::size_t g = 0; g < groups; ++g) out[g] += weight * row[g];
        });
    });
    return sent;
}

std::size_t Euler::regrid(Layout const &layout, bool accept) {
    auto next = std::make_unique<Impl>(layout, gas().baseWidth(), impl_->medium, impl_->options);
    auto const bytes = impl_->project(*next);
    if (ed::dist::maximum({double(!accept), 0., 0., 0.})[0])
        throw std::runtime_error("FLD owner rejected the new layout");
    next->time = time();
    next->steps = steps();
    impl_.swap(next);
    return bytes;
}

}    // namespace fld
