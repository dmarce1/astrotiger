#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/collectives/all_reduce.hpp>
#include <hpx/collectives/all_to_all.hpp>
#include <hpx/collectives/channel_communicator.hpp>
#include <hpx/collectives/create_communicator.hpp>
#include <hpx/modules/runtime_local.hpp>
#include <hpx/modules/threading_base.hpp>
#include <hpx/serialization/array.hpp>
#include <hpx/serialization/vector.hpp>

#include "grrad_parallel.hpp"

namespace grrad {
namespace c = hpx::collectives;
namespace {

struct Channels {
    c::communicator votes, routes;
    c::channel_communicator halo;
    std::size_t generation = 0, migration = 0, faceSlot = 0;

    Channels(c::num_sites_arg n, c::this_site_arg id)
      : votes(c::create_communicator("/octoII/grrad/votes/", n, id)),
        routes(c::create_communicator("/octoII/grrad/packets/", n, id)),
        halo(c::create_channel_communicator("/octoII/grrad/faces/", n, id).get()) {}
};

Channels &channels(Parallel const &p) {
    static Channels *active = nullptr;
    if (!active) {
        auto owner = std::make_unique<Channels>(c::num_sites_arg{p.sites()}, c::this_site_arg{p.rank()});
        active = owner.get();
        hpx::register_pre_shutdown_function([state = std::move(owner)]() mutable {
            active = nullptr;
            state.reset();
        });
    }
    return *active;
}

// HPX channel get copies out of a const any. Share the vector for that
// local copy, serialize only the payload and move it out once received.
struct Face {
    std::shared_ptr<std::vector<double>> data = std::make_shared<std::vector<double>>();

    void serialize(auto &ar, unsigned) { ar & *data; }
};

struct Combine {
    Parallel::Vote operator()(Parallel::Vote a, Parallel::Vote const &b) const {
        for (int k = 0; k < 4; ++k) {
            a[k] = std::max(a[k], b[k]);
        }
        for (int k = 4; k < 7; ++k) {
            a[k] += b[k];
        }
        return a;
    }
};

} // namespace

#ifndef GRRAD_CUDA
bool gpu::available() noexcept { return false; }
#endif

Parallel::Parallel(Shape shape, bool distributed, bool cuda)
  : global(shape), local(shape), me(0), ranks(1), accelerator(cuda) {
    if (distributed) {
        if (!hpx::threads::get_self_ptr()) {
            throw std::invalid_argument("Distributed GR radiation requires HPX");
        }
        me = hpx::get_locality_id();
        ranks = hpx::get_initial_num_localities();
    }
    if (shape[0] < ranks || !shape[1] || !shape[2] ||
        shape[0] > std::numeric_limits<std::size_t>::max() / shape[1] / shape[2]) {
        throw std::invalid_argument("Invalid GR radiation shape or fewer x cells than HPX localities");
    }
    auto const quotient = shape[0] / ranks, extra = shape[0] % ranks;
    first = quotient * me + std::min(extra, me);
    local[0] = quotient + (me < extra);
    count = local[0] * local[1] * local[2];
    checked([&] {
        if (cuda && !gpu::available()) {
            throw std::runtime_error("GR radiation requires a CUDA build and a visible CUDA device");
        }
    });
}

std::size_t Parallel::owner(std::size_t x) const {
    if (x >= global[0]) {
        throw std::out_of_range("GR radiation x coordinate");
    }
    auto const q = global[0] / ranks, r = global[0] % ranks, split = (q + 1) * r;
    return x < split ? x / (q + 1) : r + (x - split) / q;
}

Parallel::Vote Parallel::reduce(Vote v) const {
    if (ranks == 1) {
        return v;
    }
    auto &ch = channels(*this);
    return c::all_reduce(ch.votes, std::move(v), Combine{}, c::this_site_arg{me},
        c::generation_arg{++ch.generation}).get();
}

std::vector<double> Parallel::faces(std::vector<double> traces) const {
    if (traces.size() % 2) {
        throw std::invalid_argument("Odd GR radiation trace size");
    }
    auto const half = traces.size() / 2;
    auto const middle = traces.begin() + half;
    if (ranks == 1) {
        std::swap_ranges(traces.begin(), middle, middle);
        return traces;
    }
    auto &ch = channels(*this);
    c::that_site_arg const left{(me + ranks - 1) % ranks}, right{(me + 1) % ranks};
    // HPX retains a channel per (sender, tag). Even without an intervening
    // vote, sending round i+2 requires receiving i+1 from this neighbor.
    // It could only send i+1 after consuming our i. Two slots thus suffice
    // for consecutive calls, including the combined two-site exchange.
    c::tag_arg const tag{ch.faceSlot};
    ch.faceSlot ^= 1;
    using Buffer = std::vector<double>;
    if (ranks == 2) {
        std::swap_ranges(traces.begin(), middle, middle);
        auto sent = c::set(ch.halo, left, Face{std::make_shared<Buffer>(std::move(traces))}, tag);
        auto received = c::get<Face>(ch.halo, left, tag);
        sent.get();
        return std::move(*received.get().data);
    }
    Buffer upper(middle, traces.end());
    traces.resize(half);
    auto a = c::set(ch.halo, left, Face{std::make_shared<Buffer>(std::move(traces))}, tag);
    auto b = c::set(ch.halo, right, Face{std::make_shared<Buffer>(std::move(upper))}, tag);
    auto l = c::get<Face>(ch.halo, left, tag);
    auto r = c::get<Face>(ch.halo, right, tag);
    a.get();
    b.get();
    auto result = std::move(*l.get().data);
    auto other = std::move(*r.get().data);
    result.insert(result.end(), other.begin(), other.end());
    return result;
}

std::size_t Parallel::packetOwner(double x) const {
    if (!std::isfinite(x)) {
        throw std::invalid_argument("Invalid GR packet coordinate");
    }
    x -= std::floor(x);
    return owner(std::min(global[0] - 1, std::size_t(x * global[0])));
}

void Parallel::migrate(std::vector<Packet> &packets, double length) const {
    std::vector<std::vector<double>> out(ranks);
    std::vector<Packet> keep;
    checked([&] {
        if (!(length > 0 && std::isfinite(length))) {
            throw std::invalid_argument("Invalid GR packet domain");
        }
        for (auto const &p : packets) {
            auto const id = packetOwner(p.position[0] / length);
            if (id == me) {
                keep.push_back(p);
            } else {
                auto &v = out[id];
                v.insert(v.end(), p.position.begin(), p.position.end());
                v.insert(v.end(), p.momentum.begin(), p.momentum.end());
            }
        }
    });
    if (ranks > 1) {
        auto &ch = channels(*this);
        auto incoming = c::all_to_all(ch.routes, std::move(out), c::this_site_arg{me},
            c::generation_arg{++ch.migration}).get();
        for (auto const &v : incoming) {
            for (std::size_t i = 0; i < v.size(); i += 6) {
                keep.push_back({{v[i], v[i + 1], v[i + 2]}, {v[i + 3], v[i + 4], v[i + 5]}});
            }
        }
    }
    packets.swap(keep);
}

} // namespace grrad
