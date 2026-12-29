#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_noh_mesh.hpp"
#include "amr_partition.hpp"

namespace amr::noh {
namespace {

using Packets = std::vector<std::vector<double>>;
using Tags = std::vector<std::vector<PointD<1>>>;

Layout build(int width, Tags tags, Problem problem) {
    auto const& a = getOptions().amr;
    if (a.layout != "patch" && a.layout != "octree")
        throw std::invalid_argument("Unknown 1D FV mesh layout");
    auto const mode = a.layout == "patch" ? LayoutMode::patch : LayoutMode::octree;
    return makeLayout<1>(width, std::move(tags), mode, a.blockSize, boundaries(problem));
}

// Teyssier, A&A 385 (2002), §2.5 uses multiple flow gradients.
// For the air tubes test relative density and pressure jumps and the
// signed velocity difference in units of the larger sound speed. Taking
// the magnitude *after* subtraction also detects symmetric expansion.
template <class Gas>
Layout tagged(LineMesh<Gas>& mesh) {
    auto const& a = getOptions().amr;
    constexpr bool mixed = std::is_same_v<Gas, Air>;
    bool const wave = acoustic(mesh.problem);
    if (!wave) mesh.part.template halos<distributed::HaloStencil::interfaces>(0, mesh.layout, mixed ? 3 : 1, 0,
        [&](Cell c, bool, auto const& transfer) {
            auto& u = mesh.cells[c.patch][c.index];
            transfer(u[2]);
            if constexpr (mixed) {
                // During tagging, remote slots hold only rho, mx and pressure.
                transfer(u[0]);
                if (mesh.part.owns(c.patch)) {
                    double p = u.getPressure();
                    transfer(p);
                } else {
                    transfer(u[3]);
                }
            }
        });
    std::vector<int> keys;
    auto const tag = [&](Cell c, bool high) {
        auto const& [level, box] = mesh.layout[c.patch];
        int const l = std::min(level, a.levels - 1);
        // Remote interface indices are compact ghost slots, not mesh coordinates.
        int const x = mesh.part.owns(c.patch) ? box.lowerBound(0) + c.index :
            (high ? box.upperBound(0) - 1 : box.lowerBound(0));
        int const tile = x / refinementPower(level - l) / a.blockSize;
        int const key = (tile << 4) | l;
        if (keys.empty() || keys.back() != key) keys.push_back(key);
    };
    auto const jump = [&](Cell left, Cell right) {
        auto const& l = mesh.cells[left.patch][left.index];
        auto const& r = mesh.cells[right.patch][right.index];
        bool refine = std::abs(l[2] - r[2]) > a.threshold * std::max(l[2], r[2]);
        if constexpr (mixed) {
            if (!refine) {
                // Only the left owner evaluates each face.
                double const pl = l.getPressure();
                double const pr = mesh.part.owns(right.patch) ? r.getPressure() : r[3];
                double const du = l[0] / l[2] - r[0] / r[2];
                refine = std::abs(pl - pr) > a.threshold * std::max(pl, pr) ||
                    du * du > a.threshold * a.threshold * Gas::kGamma * std::max(pl / l[2], pr / r[2]);
            }
        }
        if (refine) {
            tag(left, true);
            tag(right, false);
        }
    };
    for (int p = 0; p < int(mesh.layout.size()); ++p) {
        if (!mesh.part.owns(p)) continue;
        if (wave) {
            // Stone et al., AthenaK, ApJS 283:27 (2026), Fig. 22. The
            // threshold is a fraction of the linear perturbation amplitude,
            // not the background density. Only owned means are needed.
            double const limit = 1. + a.threshold * waveAmplitude;
            for (int i = 0; i < int(mesh.cells[p].size()); ++i)
                if (mesh.cells[p][i][2] > limit) tag({p, i}, false);
        } else {
            for (int i = 1; i < int(mesh.cells[p].size()); ++i) jump({p, i - 1}, {p, i});
        }
    }
    if (!wave) {
        for (auto const& f : mesh.plan.interfaces)
            if (mesh.part.owns(f.left.patch)) jump(f.left, f.right);
    }

    std::sort(keys.begin(), keys.end());
    keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
    Tags tags(a.levels);
    distributed::Words packets(distributed::sites());
    for (auto& packet : packets) packet.assign(keys.begin(), keys.end());
    for (auto const& packet : distributed::exchangeWords(std::move(packets))) {
        for (int const key : packet) {
            int const l = key & 15;
            int const x = (key >> 4) * a.blockSize;
            tags[l].push_back({x});
            // Clustered layouts already buffer each tagged tile.
            if (a.layout == "octree") {
                int const n = mesh.width * refinementPower(l);
                for (int neighbor : {x - a.blockSize, x + a.blockSize})
                    if (boundaries(mesh.problem).neighbor(0, neighbor, n))
                        tags[l].push_back({neighbor});
            }
        }
    }
    return build(mesh.width, std::move(tags), mesh.problem);
}

// Physical order on the finest integer lattice, independent of the partition.
// Each intersection is a whole donor or a whole recipient by nesting.
struct Span {
    int first, last, stride, patch;
};

std::vector<Span> spans(Layout const& layout) {
    std::vector<Span> result;
    result.reserve(layout.size());
    for (auto const& [level, box] : layout) {
        int const stride = refinementPower(getOptions().amr.levels - level);
        result.push_back({box.lowerBound(0) * stride, box.upperBound(0) * stride, stride,
            int(result.size())});
    }
    std::ranges::sort(result, {}, &Span::first);
    return result;
}

template <class Gas>
void remap(LineMesh<Gas> const& old, LineMesh<Gas>& next, History& h) {
    auto const before = spans(old.layout);
    auto const after = spans(next.layout);
    auto const sweep = [&](auto const& visit) {
        auto i = before.begin();
        auto j = after.begin();
        while (i != before.end() && j != after.end()) {
            int const end = std::min(i->last, j->last);
            visit(*i, *j, std::max(i->first, j->first), end);
            if (i->last == end) ++i;
            if (j->last == end) ++j;
        }
    };
    // The shared layout determines both packet order and scatter offsets.
    // Send a coarse average just once for a run of children on the same peer.
    auto const sites = distributed::sites();
    Packets send(sites);
    std::vector<int> last(sites, -1);
    sweep([&](Span a, Span b, int lo, int hi) {
        auto const dst = next.part.owner(b.patch);
        bool const remote = old.part.owner(a.patch) != dst;
        if (a.stride > b.stride) h.refined += (hi - lo) / b.stride;
        if (a.stride < b.stride) h.coarsened += (hi - lo) / a.stride;
        if (!remote) return;
        if (a.stride == b.stride) h.migrated += (hi - lo) / a.stride;
        if (!old.part.owns(a.patch)) return;
        for (int x = lo; x < hi;) {
            int const start = x - x % a.stride;
            if (last[dst] != start) {
                auto const& u = old.cells[a.patch][(start - a.first) / a.stride];
                send[dst].insert(send[dst].end(), u.begin(), u.end());
                last[dst] = start;
            }
            x = start + a.stride;
        }
    });
    auto const receive = distributed::exchange(std::move(send));
    std::vector<std::size_t> pos(sites);
    int previous = -1;
    Gas donor;
    sweep([&](Span a, Span b, int lo, int hi) {
        if (!next.part.owns(b.patch)) return;
        auto const src = old.part.owner(a.patch);
        int const step = std::min(a.stride, b.stride);
        double const weight = double(step) / b.stride;
        for (int x = lo; x < hi; x += step) {
            int const start = x - x % a.stride;
            if (previous != start) {
                if (old.part.owns(a.patch)) {
                    donor = old.cells[a.patch][(start - a.first) / a.stride];
                } else {
                    for (auto& v : donor) v = receive[src].at(pos[src]++);
                }
                previous = start;
            }
            auto& u = next.cells[b.patch][(x - b.first) / b.stride];
            if (step == b.stride) {
                u = donor;
            } else {
                for (std::size_t k = 0; k < u.size(); ++k)
                    u[k] = std::fma(weight, donor[k], u[k]);
            }
        }
    });
    bool failed = false;
    for (std::size_t peer = 0; peer < sites; ++peer)
        failed |= pos[peer] != receive[peer].size();
    for (std::size_t p = 0; p < next.layout.size(); ++p)
        if (next.part.owns(p))
            for (auto const& u : next.cells[p])
                failed |= !u.sanityCheck() || !std::isfinite(u.getPressure()) || u[1] != 0;
    if (distributed::maximum({double(failed), 0, 0, 0})[0])
        throw std::runtime_error("Invalid 1D FV remap");
}

}    // namespace

template <class Gas>
LineMesh<Gas>::LineMesh(int n, Layout patches, Problem kind)
  : width(n)
  , problem(kind)
  , layout(std::move(patches))
  , plan(layout, width, validateLayout(layout, width, getOptions().amr.levels, boundaries(kind)), false, false)
  , part(layout, plan, distributed::partition(layout, getOptions().amr.levels, distributed::sites(), false))
  , cells(field()) {
    if (air(problem) != std::is_same_v<Gas, Air>)
        throw std::invalid_argument("Incompatible 1D equation of state");
}

template <class Gas>
typename LineMesh<Gas>::Field LineMesh<Gas>::field() const {
    Field result(layout.size());
    for (std::size_t p = 0; p < layout.size(); ++p)
        result[p].resize(part.owns(p) ? layout[p].box.volume() : part.ghostCount(p));
    return result;
}

template <class Gas>
LineMesh<Gas> initial(int width, Problem problem) {
    int const levels = getOptions().amr.levels;
    if (width < 4 || !fitsHierarchy<1>(width, levels))
        throw std::invalid_argument("Invalid 1D FV hierarchy");
    Tags tags(levels);
    if (levels) {
        // Tag both sides of aligned jumps or the one cut cell. All
        // fractions refer to the full interval, including Shu's [-5,5].
        auto const seed = [&](int numerator, int denominator) {
            auto const n = std::int64_t(width) * refinementPower(levels - 1) * numerator;
            tags.back().push_back({int((n - 1) / denominator)});
            if (n % denominator == 0) tags.back().push_back({int(n / denominator)});
        };
        if (acoustic(problem)) {
            // Start at the crest on the base grid and allow further
            // subdivision on each adaptation. For a frozen layout use
            // the requested finest level from the start.
            auto const& a = getOptions().amr;
            int const l = a.regridInterval ? 0 : levels - 1;
            int const n = width * refinementPower(l);
            double const z = problems::literature_hydro::pi / n;
            double const sinc = std::sin(z) / z;
            for (int i = 0; i < n; ++i)
                if (sinc * std::sin((2 * i + 1) * z) > a.threshold)
                    tags[l].push_back({i});
        } else if (problem == Problem::wall) {
            tags.back().push_back({0});
        } else if (problem == Problem::leblanc) {
            seed(1, 3);
        } else if (problem == Problem::rarefaction) {
            seed(1, 2);
        } else {
            seed(1, 10);
            if (problem == Problem::blasts) seed(9, 10);
        }
    }
    LineMesh<Gas> mesh(width, build(width, std::move(tags), problem), problem);
    namespace ref = problems::literature_hydro;
    for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
        if (!mesh.part.owns(p)) continue;
        if (problem == Problem::wall) {
            std::ranges::fill(mesh.cells[p], ref::nohWallInflow<Gas>());
        } else {
            auto const& [level, box] = mesh.layout[p];
            ref::Domain const domain(name(problem), width * refinementPower(level));
            for (int i = 0; i < box.volume(); ++i)
                mesh.cells[p][i] = ref::profile<Gas>(domain, box.lowerBound(0) + i, 0);
        }
    }
    return mesh;
}

template <class Gas>
void adapt(LineMesh<Gas>& mesh, History& history) {
    if (!getOptions().amr.levels) return;
    auto layout = tagged(mesh);
    if (std::ranges::equal(layout, mesh.layout, [](auto const& a, auto const& b) {
            return a.level == b.level && a.box == b.box;
        })) return;
    LineMesh<Gas> next(mesh.width, std::move(layout), mesh.problem);
    History accepted = history;
    remap(mesh, next, accepted);
    ++accepted.regrids;
    history = accepted;
    mesh = std::move(next);
}

void mergeStep(History& global, History const& local) {
    auto const add = [&](History const& delta) {
        global.samples += delta.samples;
        global.tauUses += delta.tauUses;
        global.updates += delta.updates;
        for (int k = 0; k < 4; ++k) {
            global.wall[k] += delta.wall[k];
            global.inlet[k] += delta.inlet[k];
        }
    };
    if (distributed::sites() == 1) return add(local);
    // Per-step counts fit exactly in a double. Only physical boundary owners
    // contribute to the time integrals, and each contributes to a unique end.
    Packets packets(distributed::sites());
    if (local.updates || local.samples || local.wall != Integral{} || local.inlet != Integral{}) {
        for (auto& packet : packets) {
            packet = {double(local.samples), double(local.tauUses), double(local.updates)};
            if (local.wall != Integral{} || local.inlet != Integral{}) {
                packet.insert(packet.end(), local.wall.begin(), local.wall.end());
                packet.insert(packet.end(), local.inlet.begin(), local.inlet.end());
            }
        }
    }
    for (auto const& packet : distributed::exchange(std::move(packets))) {
        if (packet.empty()) continue;
        History delta;
        delta.samples = packet[0];
        delta.tauUses = packet[1];
        delta.updates = packet[2];
        if (packet.size() > 3) {
            std::copy_n(packet.begin() + 3, 4, delta.wall.begin());
            std::copy_n(packet.begin() + 7, 4, delta.inlet.begin());
        }
        add(delta);
    }
}

template <class Gas>
Integral totals(LineMesh<Gas> const& mesh) {
    // Sum patch integrals in layout order, including on empty localities.
    std::vector<double> partial;
    for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
        if (!mesh.part.owns(p)) continue;
        Integral sum{};
        for (auto const& u : mesh.cells[p])
            for (int k = 0; k < 4; ++k) sum[k] += u[k];
        double const dx = mesh.dx(mesh.layout[p].level);
        for (auto const v : sum) partial.push_back(dx * v);
    }
    auto const receive = distributed::exchange(Packets(distributed::sites(), partial));
    Integral total{};
    std::vector<std::size_t> pos(receive.size());
    for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
        auto const src = mesh.part.owner(p);
        for (auto& v : total) v += receive[src][pos[src]++];
    }
    return total;
}

template struct LineMesh<State>;
template struct LineMesh<Air>;
template Mesh initial<State>(int, Problem);
template AirMesh initial<Air>(int, Problem);
template void adapt(Mesh&, History&);
template void adapt(AirMesh&, History&);
template Integral totals(Mesh const&);
template Integral totals(AirMesh const&);

}    // namespace amr::noh
