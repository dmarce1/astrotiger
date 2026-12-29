#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_corner_mesh.hpp"
#include "amr_partition.hpp"
#include "literature_hydro_fv.hpp"

namespace amr::corner {
namespace {

namespace reference = problems::literature_hydro;
using Packets = std::vector<std::vector<double>>;
using Tags = std::vector<std::vector<Point>>;

Layout build(int width, Tags tags) {
    auto const& a = getOptions().amr;
    if (a.layout != "patch" && a.layout != "octree")
        throw std::invalid_argument("Invalid corner Noh AMR layout");
    auto const mode = a.layout == "patch" ? LayoutMode::patch : LayoutMode::octree;
    return makeLayout<2>(width, std::move(tags), mode, a.blockSize, topology);
}

Layout tagged(Mesh& mesh) {
    auto const& a = getOptions().amr;
    mesh.part.halos<distributed::HaloStencil::interfaces>(0, mesh.layout, 1, 0,
        [&](Cell c, bool, auto const& transfer) { transfer(mesh.cells[c.patch][c.index][2]); });
    // Two 14-bit tile coordinates and a four-bit level. The finest width
    // fits in 32768 and each tile spans at least two cells.
    constexpr unsigned stride = 1u << 14;
    std::vector<unsigned> keys;
    auto const mark = [&](Cell c) {
        if (!mesh.part.owns(c.patch)) return;
        int const current = mesh.layout[c.patch].level;
        int const level = std::min(a.levels - 1, current);
        int const scale = refinementPower(current - level) * a.blockSize;
        auto const x = mesh.point(c);
        unsigned const key = (level * stride + x[0] / scale) * stride + x[1] / scale;
        if (keys.empty() || keys.back() != key) keys.push_back(key);
    };
    auto const jump = [&](Cell u, Cell v) {
        double const l = mesh.cells[u.patch][u.index][2];
        double const r = mesh.cells[v.patch][v.index][2];
        if (std::abs(l - r) > a.threshold * std::max(l, r)) {
            mark(u);
            mark(v);
        }
    };
    for (int p = 0; p < int(mesh.layout.size()); ++p) {
        if (!mesh.part.owns(p)) continue;
        auto const& box = mesh.layout[p].box;
        int const ny = int(box.span(1));
        for (int i = 0; i < box.volume(); ++i) {
            if (i >= ny) jump({p, i - ny}, {p, i});
            if (i % ny) jump({p, i - 1}, {p, i});
        }
    }
    for (auto const& face : mesh.plan.interfaces) jump(face.left, face.right);
    std::ranges::sort(keys);
    keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
    distributed::Words packets(distributed::sites());
    for (auto& packet : packets) packet.assign(keys.begin(), keys.end());
    Tags tags(a.levels);
    for (auto const& packet : distributed::exchangeWords(std::move(packets)))
        for (unsigned const key : packet)
            tags[key / stride / stride].push_back({int(key / stride % stride), int(key % stride)});
    for (int l = 0; l < a.levels; ++l) {
        if (a.layout == "octree")
            layout_detail::bufferTiles<2>(tags[l], mesh.width * refinementPower(l) / a.blockSize, topology);
        for (auto& x : tags[l])
            for (int& v : x) v *= a.blockSize;
    }
    return build(mesh.width, std::move(tags));
}

Region<2> scale(Region<2> const& b, int f) {
    return {{b.lowerBound(0) * f, b.lowerBound(1) * f},
        {b.upperBound(0) * f, b.upperBound(1) * f}};
}

// Use the old spatial index to find only overlapping donors. Each
// intersection is expressed at the finer of the two patch levels.
void overlaps(Mesh const& old, Mesh const& next, auto const& visit) {
    int const levels = getOptions().amr.levels;
    std::vector<int> donors;
    for (int j = 0; j < int(next.layout.size()); ++j) {
        auto const& dest = next.layout[j];
        auto const target = scale(dest.box, refinementPower(levels - dest.level));
        donors.clear();
        old.plan.index.find(int(old.layout.size()),
            [&](auto const& bounds) { return target.intersects(bounds); },
            [&](int p) {
                auto const& [l, b] = old.layout[p];
                if (target.intersects(scale(b, refinementPower(levels - l)))) donors.push_back(p);
                return false;
            });
        std::ranges::sort(donors);
        for (int p : donors) {
            auto const& src = old.layout[p];
            int const level = std::max(src.level, dest.level);
            int const a = refinementPower(level - src.level), b = refinementPower(level - dest.level);
            visit(p, j, a, b, intersection(scale(src.box, a), scale(dest.box, b)));
        }
    }
}

void groups(int r, Region<2> const& overlap, auto const& visit) {
    Region<2> const coarse({overlap.lowerBound(0) / r, overlap.lowerBound(1) / r},
        {(overlap.upperBound(0) + r - 1) / r, (overlap.upperBound(1) + r - 1) / r});
    forEach(coarse, [&](Point const& x) {
        Region<2> const block({x[0] * r, x[1] * r}, {(x[0] + 1) * r, (x[1] + 1) * r});
        visit(x, intersection(block, overlap));
    });
}

// One state per coarser cell in an overlap. Restrict on the sender,
// inject on the receiver. Identical partial sums on local and remote paths.
void remap(Mesh const& old, Mesh& next, History& h) {
    Packets send(distributed::sites());
    auto const donor = [&](int p, int r, Point x, Region<2> const& fine) {
        auto const& box = old.layout[p].box;
        if (r == 1) return old.cells[p][box.flatten(x)];
        State sum;
        double const weight = 1. / (r * r);
        forEach(fine, [&](Point const& y) {
            auto const& u = old.cells[p][box.flatten(y)];
            for (int k = 0; k < State::fieldCount(); ++k)
                sum[k] = std::fma(weight, u[k], sum[k]);
        });
        return sum;
    };
    overlaps(old, next, [&](int p, int j, int a, int b, Region<2> const& overlap) {
        bool const remote = old.part.owner(p) != next.part.owner(j);
        if (a > 1) h.refined += overlap.volume();
        else if (b > 1) h.coarsened += overlap.volume();
        else if (remote) h.migrated += overlap.volume();
        if (!remote || !old.part.owns(p)) return;
        auto& packet = send[next.part.owner(j)];
        groups(std::max(a, b), overlap, [&](Point x, auto const& fine) {
            auto const u = donor(p, b, x, fine);
            packet.insert(packet.end(), u.begin(), u.end());
        });
    });
    auto const received = distributed::exchange(std::move(send));
    std::vector<std::size_t> pos(received.size());
    overlaps(old, next, [&](int p, int j, int a, int b, Region<2> const& overlap) {
        if (!next.part.owns(j)) return;
        auto const src = old.part.owner(p);
        auto& cells = next.cells[j];
        auto const& box = next.layout[j].box;
        groups(std::max(a, b), overlap, [&](Point x, auto const& fine) {
            State u;
            if (old.part.owns(p)) u = donor(p, b, x, fine);
            else for (auto& v : u) v = received[src].at(pos[src]++);
            if (b > 1) {
                auto& dest = cells[box.flatten(x)];
                for (int k = 0; k < State::fieldCount(); ++k) dest[k] += u[k];
            } else {
                forEach(fine, [&](Point const& y) { cells[box.flatten(y)] = u; });
            }
        });
    });
    bool invalid = false;
    for (std::size_t peer = 0; peer < pos.size(); ++peer)
        invalid |= pos[peer] != received[peer].size();
    for (std::size_t j = 0; j < next.layout.size(); ++j) {
        if (!next.part.owns(j)) continue;
        for (auto const& u : next.cells[j])
            invalid |= !u.sanityCheck() || !std::isfinite(u.getPressure());
    }
    if (distributed::maximum({double(invalid), 0, 0, 0})[0])
        throw std::runtime_error("Invalid corner Noh migration");
}

}    // namespace

Mesh::Mesh(int n, Layout patches)
  : width(n)
  , layout(std::move(patches))
  , plan(layout, n, validateLayout(layout, n, getOptions().amr.levels, topology), false, false)
  , part(layout, plan, distributed::partition(layout, getOptions().amr.levels, distributed::sites(), false))
  , cells(field()) {
    for (int l = 0; l <= getOptions().amr.levels; ++l)
        domains.emplace_back("noh_corner", n * refinementPower(l));
}

Field Mesh::field() const {
    Field result(layout.size());
    for (std::size_t p = 0; p < layout.size(); ++p)
        result[p].resize(part.owns(p) ? layout[p].box.volume() : part.ghostCount(p));
    return result;
}

Point Mesh::point(Cell c) const {
    auto const& box = layout[c.patch].box;
    int const ny = int(box.span(1));
    return {box.lowerBound(0) + c.index / ny, box.lowerBound(1) + c.index % ny};
}

State boundary(Mesh const& mesh, Cell c, State const& inside, int axis, int sign, double time) {
    auto const& domain = mesh.domains[mesh.layout[c.patch].level];
    return reference::boundaryFlux(domain, inside, axis, sign, mesh.point(c)[1 - axis], time);
}

Mesh initial(int width) {
    int const levels = getOptions().amr.levels;
    if (width < 4 || !fitsHierarchy<2>(width, levels))
        throw std::invalid_argument("Invalid corner Noh hierarchy");
    Tags tags(levels);
    if (levels) tags.back().push_back({0, 0});
    Mesh mesh(width, build(width, std::move(tags)));
    for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
        if (!mesh.part.owns(p)) continue;
        auto const& [l, box] = mesh.layout[p];
        forEach(box, [&](Point const& x) {
            mesh.cells[p][box.flatten(x)] = reference::cellProfile<State>(mesh.domains[l], x[0], x[1], 0);
        });
    }
    return mesh;
}

void adapt(Mesh& mesh, History& history) {
    if (!getOptions().amr.levels) return;
    auto layout = tagged(mesh);
    if (std::ranges::equal(layout, mesh.layout, [](auto const& a, auto const& b) {
            return a.level == b.level && a.box == b.box;
        })) return;
    Mesh next(mesh.width, std::move(layout));
    auto accepted = history;
    remap(mesh, next, accepted);
    ++accepted.regrids;
    mesh = std::move(next);
    history = accepted;
}

namespace {

// Reduce in patch order at the console. Only the fixed-size result needs
// to reach every locality, regardless of how many patches touch the walls.
template <std::size_t N>
std::array<double, N> ordered(Mesh const& mesh, std::vector<double> data, auto const& consume) {
    Packets send(distributed::sites());
    send[0] = std::move(data);
    auto const inbox = distributed::exchange(std::move(send));
    std::array<double, N> sum{};
    if (!distributed::rank()) {
        std::vector<std::size_t> pos(inbox.size());
        for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
            auto const owner = mesh.part.owner(p);
            consume(sum, p, [&] { return inbox[owner].at(pos[owner]++); });
        }
    }
    if (distributed::sites() > 1) {
        Packets reply(distributed::sites());
        if (!distributed::rank())
            for (std::size_t s = 1; s < reply.size(); ++s)
                reply[s].assign(sum.begin(), sum.end());
        auto const shared = distributed::exchange(std::move(reply));
        if (distributed::rank()) std::copy_n(shared[0].begin(), N, sum.begin());
    }
    return sum;
}

}    // namespace

Integral totals(Mesh const& mesh) {
    std::vector<double> data;
    for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
        if (!mesh.part.owns(p)) continue;
        Integral sum{};
        for (auto const& u : mesh.cells[p])
            for (int k = 0; k < 4; ++k) sum[k] += u[k];
        double const dx = mesh.domains[mesh.layout[p].level].dx;
        for (auto const v : sum) data.push_back(dx * dx * v);
    }
    return ordered<4>(mesh, std::move(data), [](auto& total, std::size_t, auto read) {
        for (auto& v : total) v += read();
    });
}

void mergeStep(Mesh const& mesh, History& h, History const& local, std::span<Budget const> boundary) {
    auto const touches = [&](std::size_t p) {
        auto const& [level, box] = mesh.layout[p];
        int const n = mesh.domains[level].nx;
        return box.lowerBound(0) == 0 || box.lowerBound(1) == 0 ||
            box.upperBound(0) == n || box.upperBound(1) == n;
    };
    auto const sites = distributed::sites();
    Packets send(sites);
    auto& data = send[0];
    data.reserve(4 + 8 * boundary.size());
    data = {double(local.samples), double(local.tauUses), double(local.updates), 0.};
    std::size_t index = 0;
    for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
        if (!mesh.part.owns(p) || !touches(p)) continue;
        if (index == boundary.size() || boundary[index].patch != int(p)) {
            data[3] = 1;
            break;
        }
        auto const& budget = boundary[index++];
        data.insert(data.end(), budget.wall.begin(), budget.wall.end());
        data.insert(data.end(), budget.inlet.begin(), budget.inlet.end());
    }
    if (index != boundary.size()) data[3] = 1;
    auto const inbox = distributed::exchange(std::move(send));
    std::array<double, 12> delta{};
    if (!distributed::rank()) {
        for (auto const& record : inbox)
            for (int i = 0; i < 4; ++i) delta[i] += record[i];
        std::vector<std::size_t> pos(sites, 4);
        if (!delta[3]) {
            for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
                if (!touches(p)) continue;
                auto const owner = mesh.part.owner(p);
                for (int i = 4; i < 12; ++i) delta[i] += inbox[owner][pos[owner]++];
            }
        }
    }
    if (sites > 1) {
        Packets reply(sites);
        if (!distributed::rank())
            for (std::size_t s = 1; s < sites; ++s)
                reply[s].assign(delta.begin(), delta.end());
        auto const shared = distributed::exchange(std::move(reply));
        if (distributed::rank()) std::copy_n(shared[0].begin(), delta.size(), delta.begin());
    }
    if (delta[3]) throw std::runtime_error("Invalid corner Noh boundary records");
    h.samples += delta[0];
    h.tauUses += delta[1];
    h.updates += delta[2];
    for (int k = 0; k < 4; ++k) {
        h.wall[k] += delta[4 + k];
        h.inlet[k] += delta[8 + k];
    }
}

}    // namespace amr::corner
