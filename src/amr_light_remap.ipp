// Pull from the accepted resident mesh while the replacement is private.
// This file is included only by amr_light.cpp.
#pragma once

namespace amr::distributed::light {

using Moment = RadiationState<double, 3>;
using Point = PointD<3>;
using Run = std::array<int, 4>;    // old patch, first cell, restriction depth, count
using Runs = std::vector<Run>;

void checkMoment(Moment const &u) {
    if (!std::isfinite(u[3]) || !u.sanityCheck())
        throw std::runtime_error("Invalid resident M1 moments");
}

// Restrict a subtree contained in a single old patch on its source
// owner. Keep the childPoint order and per-child weighting of sample().
Moment restrictTree(std::vector<Moment> const &cells, Region<3> const &box,
    int first, int side) {
    if (side == 1) {
        auto const &u = cells[first];
        checkMoment(u);
        return u;
    }
    int const step = side / refinementRatio();
    int const children = refinementPower(3);
    double const weight = 1. / children;
    Moment sum(0.);
    for (int child = 0; child < children; ++child) {
        auto const x = childPoint(Point{}, child);
        int i = first;
        for (int d = 0; d < 3; ++d) i += x[d] * step * box.strides()[d];
        auto const u = restrictTree(cells, box, i, step);
        for (std::size_t f = 0; f < fields; ++f) sum[f] += u[f] * weight;
    }
    return sum;
}

Packet pull(MeshToken key, Runs const &runs) {
    auto const &mesh = lightMesh(key);
    std::size_t n = 0;
    for (auto const &run : runs) {
        if (run[3] <= 0 || std::size_t(run[3]) > ResidentLight::maxCells - n)
            throw std::invalid_argument("Invalid M1 remap batch");
        n += run[3];
    }
    Packet reply;
    reply.reserve(n * fields);
    for (auto const &[p, first, depth, count] : runs) {
        auto const &region = mesh.layout().at(p);
        if (!mesh.owns(p) || depth < 0 || depth > region.level || first < 0)
            throw std::invalid_argument("Invalid M1 donor");
        auto const &box = region.box;
        int const side = refinementPower(depth);
        if (first + std::int64_t(count - 1) * side >= box.volume())
            throw std::out_of_range("M1 donor outside patch");
        for (int j = 0; j < count; ++j) {
            int const i = first + j * side;
            if (side > 1) {
                for (int d = 0; d < 3; ++d)
                    if (i / box.strides()[d] % box.span(d) + side > box.span(d))
                        throw std::out_of_range("Invalid M1 restriction volume");
            }
            auto const value = restrictTree(mesh.state(p), box, i, side);
            reply.insert(reply.end(), value.begin(), value.end());
        }
    }
    return reply;
}

}    // namespace amr::distributed::light

HPX_PLAIN_ACTION(amr::distributed::light::pull, pullAmrLight_action);

namespace amr::distributed::light {

// Only a destination visits its own cells. A whole old subtree contributes
// one row. Split subtrees are reduced at the destination in traversal order,
// even if the batch ends partway through a sibling group.
class Remap {
    struct Entry {
        int patch, first, depth;
        Moment *result;
        int level;
        std::size_t offset;
    };

    struct Partial {
        Moment sum;
        int count = 0;
    };

    MeshToken key_;
    LightMesh const &old_;
    LightStats &stats_;
    int const children_ = refinementPower(3);
    double const weight_ = 1. / children_;
    std::vector<Partial> stack_;
    std::vector<Entry> pending_;

    void assign(Moment &dst, int level, Moment value) {
        while (level) {
            auto &part = stack_[--level];
            if (!part.count) part.sum.fill(0.);
            for (std::size_t f = 0; f < fields; ++f) part.sum[f] += value[f] * weight_;
            if (++part.count < children_) return;
            value = part.sum;
            part.count = 0;
        }
        checkMoment(value);
        dst = value;
    }

    void flush() {
        if (pending_.empty()) return;
        // Sort references only, leaving pending_ in serial reduction order.
        std::vector<Entry *> requests;
        for (auto &row : pending_)
            if (!old_.owns(row.patch)) requests.push_back(&row);
        auto const order = [&](Entry const *a) {
            return std::tuple(old_.owner(a->patch), a->patch, a->depth, a->first);
        };
        std::ranges::sort(requests, {}, order);
        std::vector<Packet> packets(sites());
        for (std::size_t i = 0; i < requests.size();) {
            auto const peer = old_.owner(requests[i]->patch);
            Runs runs;
            std::size_t n = 0;
            do {
                auto const &row = *requests[i];
                int const side = refinementPower(row.depth);
                if (runs.empty() || runs.back()[0] != row.patch || runs.back()[2] != row.depth ||
                    runs.back()[1] + std::int64_t(runs.back()[3]) * side != row.first) {
                    runs.push_back({row.patch, row.first, row.depth, 0});
                }
                ++runs.back()[3];
                do {
                    requests[i++]->offset = fields * n;
                } while (i < requests.size() && order(requests[i]) == order(&row));
                ++n;
            } while (i < requests.size() && old_.owner(requests[i]->patch) == peer);
            // One bounded request and reply per participating peer. No
            // background sends remain when an exception reaches the vote.
            stats_.transferBytes += runs.size() * sizeof(Run) + n * fields * sizeof(double);
            stats_.migrated += n;
            auto &data = packets[peer];
            data = hpx::async<pullAmrLight_action>(
                workerTargets()[peer], key_, std::move(runs)).get();
            if (data.size() != fields * n) throw std::runtime_error("Truncated M1 donor batch");
        }
        for (auto const &[p, i, depth, dst, level, offset] : pending_) {
            Moment value;
            if (old_.owns(p))
                value = restrictTree(old_.state(p), old_.region(p).box, i, refinementPower(depth));
            else
                std::copy_n(packets[old_.owner(p)].begin() + offset, fields, value.begin());
            assign(*dst, level, value);
        }
        pending_.clear();
    }

    void sample(Moment &dst, int level, Point x, int below) {
        int const p = old_.spatialIndex().locate(old_.layout(), level, x);
        auto const &[source, box] = old_.region(p);
        int const depth = std::max(source - level, 0);
        int const side = refinementPower(depth);
        Point start = x;
        for (int d = 0; d < 3; ++d) {
            if (source <= level) {
                start[d] /= refinementPower(level - source);
            } else {
                start[d] *= side;
                if (start[d] + side > box.upperBound(d)) {
                    for (int c = 0; c < children_; ++c)
                        sample(dst, level + 1, childPoint(x, c), below + 1);
                    return;
                }
            }
        }
        int const first = box.flatten(start);
        if (!below && old_.owns(p)) {
            dst = restrictTree(old_.state(p), box, first, side);
            checkMoment(dst);
            return;
        }
        pending_.push_back({p, first, depth, &dst, below, 0});
        if (pending_.size() == ResidentLight::maxCells) flush();
    }

public:
    Remap(MeshToken key, LightMesh const &old, LightStats &stats)
      : key_(key), old_(old), stats_(stats), stack_(old.maxLevel()) {}

    void fill(LightMesh &next) {
        for (std::size_t p = 0; p < next.size(); ++p) {
            if (!next.owns(p)) continue;
            auto const &[level, box] = next.region(p);
            auto &cells = next.state(p);
            forEach(box, [&](Point x) { sample(cells[box.flatten(x)], level, x, 0); });
        }
        flush();
        for (auto const &part : stack_)
            if (part.count) throw std::logic_error("Incomplete M1 sibling group");
    }
};

}    // namespace amr::distributed::light
