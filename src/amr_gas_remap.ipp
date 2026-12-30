// Repartitioning helpers for the gas owner actions in amr_gas.cpp.
#pragma once

namespace problems::gas {

using Field = std::vector<std::vector<double>>;

// makeLayout rounds tags down to block origins. Transmit one integer per
// distinct marked tile, including parent tags for the hysteresis band.
template <class Mesh>
Packet tags(Mesh &mesh, double threshold, int block) {
    constexpr int D = Mesh::dimensions;
    mesh.exchangeTagFields();
    std::unordered_set<std::uint64_t> tiles;
    auto const mark = [&](amr::Cell c, bool refine) {
        if (!mesh.owns(c.patch)) return;
        auto const &[level, box] = mesh.region(c.patch);
        auto const tile = [&](int l, int scale) {
            std::uint64_t key = l;
            for (int d = 0; d < D; ++d) {
                int const x = box.lowerBound(d) + c.index / box.strides()[d] % box.span(d);
                key = (key << 15) | (x / scale);
            }
            tiles.insert(key);
        };
        if (level) tile(level - 1, block * amr::refinementRatio());
        if (refine && level < mesh.maxLevel()) tile(level, block);
    };
    mesh.visitNeighbors([&](amr::Cell a, amr::Cell b) {
        auto const jump = [&](int f) {
            double const x = mesh.state(a.patch)[f][0][a.index];
            double const y = mesh.state(b.patch)[f][0][b.index];
            return std::abs(x - y) / std::max(x, y);
        };
        double const change = std::max(jump(D), jump(D + 1));
        if (change >= 0.5 * threshold) {
            mark(a, change >= threshold);
            mark(b, change >= threshold);
        }
    });
    return Packet(tiles.begin(), tiles.end());
}

// Match the local long-double accumulation, including its per-patch
// rounding. Two doubles preserve a patch's extended-precision sum.
double background(auto const &mesh) {
    auto const mass = [&](std::size_t p) {
        auto const &rho = mesh.state(p).getDensity()[0];
        long double const n = mesh.baseWidth() * amr::refinementPower(mesh.region(p).level);
        return std::accumulate(std::begin(rho), std::end(rho), 0.L) / (n * n * n);
    };
    Buffers out(d::sites());
    if (d::rank()) {
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            if (!mesh.owns(p)) continue;
            auto const value = mass(p);
            out[0].push_back(double(value));
            out[0].push_back(double(value - out[0].back()));
        }
    }
    auto const in = d::exchange(std::move(out));
    long double total = 0;
    if (!d::rank()) {
        std::vector<std::size_t> offset(in.size());
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            if (mesh.owns(p)) total += mass(p);
            else {
                auto const peer = mesh.owner(p);
                auto &i = offset[peer];
                total += static_cast<long double>(in[peer][i]) + in[peer][i + 1];
                i += 2;
            }
        }
    }
    return d::maximum({double(total), 0, 0, 0})[0];
}

// Both peers can derive the exact same set of source cells from the two
// layouts. A coarse parent used by many new leaves travels once per peer.
// No per-cell addresses or request phase are needed on the wire.
template <class Mesh>
bool project(Mesh &old, Mesh &next, Field const &phi, double mean, Field &work,
    d::Result &traffic) {
    constexpr int D = Mesh::dimensions;
    using Point = amr::PointD<D>;
    old.prepareProjection();
    using Key = std::pair<int, int>;
    std::vector<std::vector<Key>> send(d::sites()), receive(d::sites());
    auto const finest = [&](auto const &patch) {
        auto box = patch.box;
        for (int l = patch.level; l < old.maxLevel(); ++l) box = amr::refine(box);
        return box;
    };
    // Intersect local boxes with the other partition's spatial index.
    // Even at high refinement ratios, enumerate donor cells, not children.
    auto const plan = [&](auto const &local, auto const &other, bool sending, auto &keys) {
        for (std::size_t p = 0; p < local.size(); ++p) {
            if (!local.owns(p)) continue;
            auto const box = finest(local.region(p));
            other.spatialIndex().find(int(other.size()),
                [&](auto const &node) { return box.intersects(node); }, [&](int q) {
                    if (other.owns(q)) return false;
                    auto const overlap = intersection(box, finest(other.region(q)));
                    if (overlap.empty()) return false;
                    auto const source = sending ? int(p) : q;
                    auto const &patch = old.region(source);
                    int const scale = amr::refinementPower(old.maxLevel() - patch.level);
                    Point lo, hi;
                    for (int d = 0; d < D; ++d) {
                        lo[d] = overlap.lowerBound(d) / scale;
                        hi[d] = (overlap.upperBound(d) - 1) / scale + 1;
                    }
                    auto &rows = keys[other.owner(q)];
                    forEach(amr::Region<D>{lo, hi}, [&](Point x) {
                        rows.emplace_back(source, patch.box.flatten(x));
                    });
                    return false;
                });
        }
    };
    constexpr int modes = kModeSize<D, Mesh::order>;
    int const count = old.speciesCount() > 1 ? old.speciesCount() : 0;
    std::size_t const stride = (Mesh::State::fieldCount() + count) * modes + !phi.empty();
    Buffers out(d::sites());
    checked([&] {
        plan(old, next, true, send);
        plan(next, old, false, receive);
        for (std::size_t peer = 0; peer < out.size(); ++peer) {
            auto const dedup = [](auto &keys) {
                std::sort(keys.begin(), keys.end());
                keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
            };
            dedup(send[peer]);
            dedup(receive[peer]);
            auto &packet = out[peer];
            packet.reserve(stride * send[peer].size());
            for (auto const &[p, i] : send[peer]) {
                for (auto const &field : old.state(p))
                    for (auto const &mode : field) packet.push_back(mode[i]);
                for (int s = 0; s < count; ++s) {
                    auto const v = old.speciesField(p).template load<double, modes>(s, i);
                    packet.insert(packet.end(), v.begin(), v.end());
                }
                if (!phi.empty()) packet.push_back(phi[p][i]);
            }
        }
    });
    send.clear();
    auto const in = d::exchangeGravity(std::move(out), traffic);
    checked([&] {
        for (std::size_t peer = 0; peer < in.size(); ++peer)
            if (in[peer].size() != receive[peer].size() * stride)
                throw std::runtime_error("Incomplete AMR gas remap packet");
    });
    typename Mesh::Donor const donor = [&](std::size_t p, std::size_t i) {
        auto const peer = old.owner(p);
        auto const &keys = receive[peer];
        Key const key{int(p), int(i)};
        auto const it = std::lower_bound(keys.begin(), keys.end(), key);
        if (it == keys.end() || *it != key)
            throw std::runtime_error("Missing AMR projection donor");
        return in[peer].data() + (it - keys.begin()) * stride;
    };
    if (!old.projectOwners(next, donor)) return false;
    if (phi.empty()) return true;
    // Restrict binding density in child order. For prolongation, use
    // the new DG child density with the original parent's potential.
    auto const sample = [&](auto const &self, int level, Point x, double rho) -> double {
        auto const [p, i] = old.locateCell(level, x);
        int const source = old.region(p).level;
        if (source > level) {
            int const children = amr::refinementPower(D);
            long double sum = 0;
            for (int c = 0; c < children; ++c)
                sum += self(self, level + 1, amr::childPoint(x, c), rho);
            return double(sum / children);
        }
        auto const *row = old.owns(p) ? nullptr : donor(p, i);
        if (source == level) rho = row ? row[D * modes] : old.state(p)[D][0][i];
        return 0.5 * (rho - mean) * (row ? row[stride - 1] : phi[p][i]);
    };
    work.resize(next.size());
    checked([&] {
        for (std::size_t p = 0; p < next.size(); ++p) {
            if (!next.owns(p)) continue;
            auto const &[level, box] = next.region(p);
            work[p].resize(box.volume());
            auto const &rho = next.state(p)[D][0];
            forEach(box, [&](Point x) {
                auto const i = box.flatten(x);
                work[p][i] = sample(sample, level, x, rho[i]);
            });
        }
    });
    return true;
}

void settle(auto &mesh, double length, double mean, Field &work, Field const &phi,
    d::Result &traffic, double time) {
    double const scale = mesh.scale().enabled() ? mesh.scale().at(time).a : 1.;
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        if (!mesh.owns(p)) continue;
        auto const &rho = mesh.state(p)[3][0];
        for (std::size_t i = 0; i < rho.size(); ++i)
            work[p][i] = scale * (work[p][i] - 0.5 * (rho[i] - mean) * phi[p][i]);
    }
    if (!d::resident) {
        amr::gravity_work::apply(mesh, work);
        return;
    }
    // ID owners and leaf owners both hold their particles in ID order.
    // Only the delta crosses the network, never a duplicate position or ID.
    auto const &store = *d::resident;
    Buffers out(d::sites());
    checked([&] {
        for (std::size_t i = 0; i < store.samples.size(); ++i) {
            auto const owner = mesh.owner(d::particlePatch(mesh, length, store.samples[i].x));
            if (owner != d::rank()) out[owner].push_back(store.binding[i]);
        }
    });
    auto const in = d::exchangeGravity(std::move(out), traffic);
    checked([&] {
        std::vector<std::size_t> cursor(in.size());
        for (auto const &[id, body] : store.bodies) {
            auto const src = id / store.block();
            double const delta = src == d::rank() ? store.binding.at(id - store.start(src)) :
                                                   in[src].at(cursor[src]++);
            auto const [p, i] = amr::gravity_work::particleCell(mesh, length, body.position);
            double const h = length / (mesh.baseWidth() * amr::refinementPower(mesh.region(p).level));
            work[p][i] += scale * delta / (h * h * h);
        }
        for (std::size_t peer = 0; peer < in.size(); ++peer)
            if (in[peer].size() != cursor[peer])
                throw std::runtime_error("Inconsistent AMR binding delta count");
    });
    amr::gravity_work::apply(mesh, work);
}

}    // namespace problems::gas
