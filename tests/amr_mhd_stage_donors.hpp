// Test-only coarse side of a level cut of the fixed W8 binary CT sheet.
// The owner uses its first RK interior batch, never a field from the console
// during recovery. See benchmark/amr_mhd_donors.md.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <mutex>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/serialization/array.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_magnetic_launch.hpp"
#include "amr_mhd_projection_balance.hpp"

namespace sheet_owner {

using namespace sheet_pressure;
using Batch = amr::distributed::MagneticJob;
using Word = std::uint32_t;
using Index = std::uint8_t;

// A requesting fine cell has exactly one coarse neighbor. Its coordinate
// determines both the coarse cell and which quarter of its face is used.
struct Request {
    std::uint16_t voxel;
    double amount;

    void serialize(auto &ar, unsigned) {
        ar & voxel & amount;
    }

    Index donor() const {
        int const x = voxel / 256, y = voxel / 16 % 16, z = voxel % 16;
        require(x < 16 && (x % 8 == 4 || x % 8 == 7), "off-interface CT request");
        int const i = (x + (x % 8 == 4 ? -1 : 1)) % 16 / 2;
        int const p = (i / 4 * 4 + y / 4) * 4 + z / 4;
        return Index(8 * p + (i % 2 * 2 + y / 2 % 2) * 2 + z / 2 % 2);
    }
};

template <size_t N>
struct Update {
    Index id;
    std::array<double, N> data;

    void serialize(auto &ar, unsigned) {
        ar & id & data;
    }

    bool operator==(Update const &) const = default;
};

struct Reply {
    bool accepted = false;
    double delta = 0, before = 1, after = 1;
    std::vector<Update<1>> donors;
    std::vector<Update<9>> fits;

    void serialize(auto &ar, unsigned) {
        ar & accepted & delta & before & after & donors & fits;
    }

    bool operator==(Reply const &) const = default;

    size_t payload() const {
        return 1 + 24 + 9 * donors.size() + 73 * fits.size();
    }

    size_t bytes() const {
        return donors.capacity() * sizeof(Update<1>) + fits.capacity() * sizeof(Update<9>);
    }
};

// One console, at most one in-flight request. The epoch changes once per
// interval. Consecutive votes within it use distinct sequence numbers.
struct Slot {
    static constexpr size_t cells = 256, stride = 5 * 10 + 144;
    std::vector<double> initial;
    std::array<double, 3> background{};
    Word epoch = 0, last = 0;
    Reply undo;
    bool checked = false;
    std::mutex mutex;

    static size_t offset(int id, int m) {
        return (id / 8) * 8 * stride + (40 + m) * 8 + id % 8;
    }

    void visit(auto const &op) {
        for (auto &u : undo.donors)
            op(offset(u.id, 0), u.data[0]);
        for (auto &u : undo.fits)
            for (int m = 1; m < 10; ++m)
                op(offset(u.id, m), u.data[m - 1]);
    }

    void exchange() {
        visit([&](size_t i, double &x) { std::swap(initial[i], x); });
    }

    // Evaluate all quadrature guards in the same order as the reference.
    // There is no double use of a donor shared by multiple fine subfaces.
    Reply evaluate(std::vector<Request> const &requests) const {
        require(requests.size() <= 1024, "too many CT requests");
        std::array<unsigned char, cells> quarters{};
        std::array<double, cells> debit{};
        for (auto const &q : requests) {
            auto const id = q.donor();
            auto const bit = 1u << (q.voxel % 2 + 2 * (q.voxel / 16 % 2));
            require(!(quarters[id] & bit) && q.amount > 0 && std::isfinite(q.amount),
                "duplicate or invalid fine request");
            quarters[id] |= bit;
            debit[id] += q.amount / 8;
        }
        Reply r;
        for (int id = 0; id < int(cells); ++id) {
            int const c = id % 8;
            auto const *raw = initial.data() + id / 8 * 8 * stride;
            Fluid u;
            State mean{};
            for (int f = 0; f < 5; ++f) {
                for (int m = 0; m < 10; ++m)
                    u[f][m] = raw[(10 * f + m) * 8 + c];
                mean[f] = u[f][0];
            }
            Grid::Potential a;
            std::copy_n(raw + 400 + c * a.size(), a.size(), a.begin());
            auto const b = amr::PotentialBasis<3, 3>::curl(a, background, 1. / 8);
            for (int d = 0; d < 3; ++d)
                mean[d + 5] = b[d][0];
            require(mean.sanityCheck() && mean.getPressure() > 0, "invalid donor mean");
            auto v = magnetic(b);
            auto const native = margin(u, v, mean);
            Subfaces face{c & 4 ? 1 : -1};
            face.field(b);
            for (int f = 0; f < 5; ++f)
                face.fluid(f, u[f]);
            auto const trace = sampleMargin(face.values, mean);
            require(native.minimum > 0 && trace.minimum > 0, "invalid donor nodes");
            double const ratio = std::min(native.pressureRatio, trace.pressureRatio);
            if (quarters[id]) {
                double const thermal = mean.getPressure() / (State::adiabaticIndex() - 1);
                double const cap = thermal * std::clamp(ratio - target, 0., target);
                if (!(debit[id] > 0 && debit[id] <= cap))
                    return {};
                double const old = mean[4];
                u[4][0] = mean[4] = old - debit[id];
                require(mean[4] < old && mean.sanityCheck(), "invalid coarse debit");
                r.delta += 8 * (mean[4] - old);
                r.donors.push_back({Index(id), {mean[4]}});
            } else if (ratio > Margin::sheetThreshold || !project(u[4], v, mean, &face)) {
                continue;
            }
            auto const next = margin(u, v, mean);
            face.fluid(4, u[4]);
            auto const mortar = sampleMargin(face.values, mean);
            double const minimum = std::min(next.minimum, mortar.minimum);
            double const pressure = std::min(next.pressureRatio, mortar.pressureRatio);
            if (quarters[id]) {
                require(minimum > Margin::threshold && pressure >= required, "unsafe donor");
            } else if (minimum > Margin::threshold && pressure > ratio) {
                r.before = std::min({r.before, native.minimum, trace.minimum});
                r.after = std::min(r.after, minimum);
                auto &fit = r.fits.emplace_back();
                fit.id = Index(id);
                std::copy_n(u[4].begin() + 1, 9, fit.data.begin());
            }
        }
        r.accepted = true;
        return r;
    }
};

inline Slot slot;

inline bool arm(Word epoch) {
    std::lock_guard lock(slot.mutex);
    require(hpx::get_locality_id() == 1 && !slot.undo.accepted && epoch > slot.epoch,
        "overlapping donor epochs");
    slot.epoch = epoch;
    slot.last = 4 * epoch;
    slot.initial.clear();
    return true;
}

// The generated worker calls this on its own incoming RK patch data.
// Ignore the trailing fine halo for the mortar solves.
inline void receive(Batch const &job) {
    std::lock_guard lock(slot.mutex);
    if (slot.epoch == 0)
        return;
    constexpr size_t count = Slot::cells * Slot::stride;
    require(job.data.size() >= count && job.shape.size() == 32 * 4 &&
        job.tick == -1 && job.width == 8 && job.finest == 1, "wrong level cut");
    if (slot.initial.empty()) {
        for (size_t i = 0; i < job.shape.size(); i += 4)
            require(job.shape[i] == 0 && job.shape[i + 1] == 2 && job.shape[i + 2] == 2 &&
                job.shape[i + 3] == 2, "wrong donor shape");
        slot.background = job.background;
        slot.initial.assign(job.data.begin(), job.data.begin() + count);
    } else if (slot.undo.accepted && !slot.checked) {
        // Compare the actual RHS input with the complete rolled-back
        // snapshot plus the staged edits, including all potential modes.
        require(job.background == slot.background && !std::memcmp(job.data.data(),
            slot.initial.data(), count * sizeof(double)), "stale or unapplied coarse state");
        slot.checked = true;
    }
}

inline Reply prepare(Word token, std::vector<Request> requests) {
    std::lock_guard lock(slot.mutex);
    require(!slot.undo.accepted && token / 4 == slot.epoch && token > slot.last &&
        !slot.initial.empty(), "stale CT vote");
    slot.last = token;
    auto result = slot.evaluate(requests);
    if (result.accepted) {
        slot.undo = result;
        slot.exchange();
        slot.checked = false;
    }
    return result;
}

inline bool resolve(Word token, bool commit) {
    std::lock_guard lock(slot.mutex);
    if (!slot.undo.accepted || token != slot.last)
        return false;
    if (commit)
        require(slot.checked, "no retry on donor owner");
    else
        slot.exchange();
    slot.undo = {};
    return true;
}

}    // namespace sheet_owner
