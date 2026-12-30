// Conservative transfers between leaf patches and x-slab Poisson owners.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <exception>
#include <iterator>
#include <memory>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <valarray>
#include <vector>

#include "amr_collectives.hpp"
#include "amr_launch.hpp"
#include "amr_poisson.hpp"
#include "amr_wide.hpp"
#ifdef OCTOII_CUDA
#include "cuda_slab_gas.hpp"
#endif
#include "gravity.hpp"

namespace amr::distributed {

// A Poisson sample can exceed double range although the volume average
// fits. Decide once per solve and retain the same x, y, z accumulation
// order through every slab cut. Only a split, wide force needs extra data.
template <bool wide>
struct GasForce {
    std::array<std::conditional_t<wide, long double, double>, 3> sum{};

    static auto sample(auto const &field, int i, int j, int k) {
        if constexpr (wide)
            return field.wideAcceleration(i, j, k);
        else
            return field.acceleration(i, j, k);
    }

    void add(auto const &field, int i, int j, int k, double weight) {
        auto const g = sample(field, i, j, k);
        for (int d = 0; d < 3; ++d)
            sum[d] += weight * g[d];
    }

    std::array<double, 3> value() const {
        if constexpr (wide)
            return gravity::detail::narrowAcceleration(sum);
        else
            return sum;
    }
};

template <typename Mesh>
class SlabGas {
    using Buffers = std::vector<std::vector<double>>;
    using Read = std::span<double const>;
    using Write = std::span<double>;
    enum class View { layout, hydro, slab };

    // A contiguous yz plane of a patch has the same overlapping slabs.
    // Rebuild these descriptors from the replicated layout. No indices
    // cross the network and no per-intersection table is needed.
    struct Plane {
        size_t patch, owner, first, last;
        size_t base, offset, cells;    // Owned patch base, in-patch offset, plane size.
        int n, x;
    };

    Mesh const &mesh_;
    PeriodicPoisson const &field_;
    int width_, begin_, end_;
    size_t me_, count_, cells_ = 0, hops_ = 0;
    std::vector<size_t> densities_, replies_;
#ifdef OCTOII_CUDA
    std::unique_ptr<astro_cuda::SlabGas> device_;
#endif

    void planes(View view, auto const &visit) const {
        size_t base = 0;
        for (size_t p = 0; p < mesh_.size(); ++p) {
            size_t const owner = mesh_.owner(p);
            if (view == View::hydro && owner != me_) {
                continue;
            }
            auto const &[level, box] = mesh_.region(p);
            int const n = mesh_.baseWidth() * amr::refinementPower(level);
            int lo = box.lowerBound(0), hi = box.upperBound(0);
            if (view == View::slab) {
                lo = std::max(lo, begin_ * n / width_);
                hi = std::min(hi, (end_ * n + width_ - 1) / width_);
            }
            size_t const cells = box.span(1) * box.span(2);
            for (int x = lo; x < hi; ++x) {
                size_t const first = field_.owner(x * width_ / n);
                size_t const last = field_.owner(((x + 1) * width_ - 1) / n);
                visit(Plane{p, owner, first, last, base, (x - box.lowerBound(0)) * cells,
                    cells, n, x});
            }
            if (owner == me_) {
                base += box.volume();
            }
        }
    }

    // Same common integer lattice and x,y,z order as PeriodicGravity.
    // Clip only the x iteration. Each weight still uses the overlap with
    // an entire Poisson cell, even for non-dyadic patch widths.
    void overlaps(Plane const &plane, int y, int z, auto const &visit) const {
        int const n = plane.n;
        auto const line = [&](int x, int first, int end, auto const &next) {
            int const lo = x * width_, hi = lo + width_;
            for (int i = std::max(first, lo / n); i < end && i * n < hi; ++i) {
                next(i, std::min(hi, (i + 1) * n) - std::max(lo, i * n));
            }
        };
        line(plane.x, begin_, end_, [&](int i, int dx) {
            line(y, 0, width_, [&](int j, int dy) {
                line(z, 0, width_, [&](int k, int dz) {
                    size_t const a = (size_t(i - begin_) * width_ + j) * width_ + k;
                    visit(i, j, k, a, double(dx) * dy * dz);
                });
            });
        });
    }

    static Read take(Read &packet, size_t n) {
        if (packet.size() < n) {
            throw std::runtime_error("Truncated AMR gravity plane");
        }
        auto const prefix = packet.first(n);
        packet = packet.subspan(n);
        return prefix;
    }

    void store(Write buffer, size_t cell, double const *values, bool step) const {
        std::copy_n(values, 3, buffer.data() + 3 * cell);
        buffer[3 * cells_ + cell] = values[3];
        if (step) {
            buffer[4 * cells_ + cell] = values[4];
        }
    }

    void reserveReplies(Buffers &out, size_t stride) const {
        for (size_t site = 0; site < count_; ++site) {
            out[site].reserve(out[site].size() + stride * replies_[site]);
        }
    }

    void forward(Buffers &&next, Result &traffic, std::vector<double> &carry) const {
        if (me_ + 1 < count_) {
            auto const n = next[me_ + 1].size();
            traffic.gravityBytes += n * sizeof(double);
            traffic.gravityPackets += n != 0;
        }
        auto received = exchange(std::move(next));
        if (me_) {
            carry = std::move(received[me_ - 1]);
        } else {
            carry.clear();
        }
    }

#ifdef OCTOII_CUDA
    void sampleDevice(Buffers &out, bool step, Result &traffic, Write buffer,
        double const *work) const {
        size_t const stride = step ? 5 : 4;
        std::vector<double> carry;
        std::exception_ptr failure;
        for (size_t depth = 0; depth <= hops_; ++depth) {
            Buffers next(depth < hops_ ? count_ : 0);
            if (!failure) {
                try {
                    if (!depth) reserveReplies(out, stride);
                    size_t const n = device_ ? stride * device_->size(depth) : 0;
                    if (!depth) carry.resize(n);
                    if (carry.size() != n)
                        throw std::runtime_error("Incorrect CUDA gravity plane continuation");
                    if (n) {
                        if (step && !work)
                            throw std::logic_error("Missing CUDA slab field work");
                        device_->sample(depth, 0.5 / field_.spacing(), field_.deviceSlab(),
                            step ? work : nullptr, carry.data());
                    }
                    Read values(carry);
                    planes(View::slab, [&](Plane const &q) {
                        if (q.first + depth != me_) return;
                        auto const row = take(values, stride * q.cells);
                        if (q.last == me_ && q.owner == me_) {
                            for (size_t cell = 0; cell < q.cells; ++cell)
                                store(buffer, q.base + q.offset + cell,
                                    row.data() + stride * cell, step);
                        } else {
                            auto &dest = q.last == me_ ? out[q.owner] : next[me_ + 1];
                            dest.insert(dest.end(), row.begin(), row.end());
                        }
                    });
                } catch (...) {
                    // Finish the same HPX forwarding rounds on all owners.
                    // The caller votes on failures before exchanging replies.
                    failure = std::current_exception();
                    if (depth < hops_ && me_ + 1 < count_) next[me_ + 1].clear();
                }
            }
            if (depth < hops_) forward(std::move(next), traffic, carry);
        }
        if (failure) std::rethrow_exception(failure);
    }
#endif

public:
    SlabGas(Mesh const &mesh, PeriodicPoisson const &field, int width)
      : mesh_(mesh), field_(field), width_(width), begin_(field.firstPlane()),
        end_(begin_ + field.planeCount()), me_(rank()), count_(sites()),
        densities_(count_), replies_(count_) {
        // Every site derives the same number of forwarding rounds, including
        // idle sites. Aligned slab cuts require no extra communication.
        planes(View::layout, [&](Plane const &q) {
            hops_ = std::max(hops_, q.last - q.first);
            if (q.owner == me_) {
                cells_ += q.cells;
                for (size_t site = q.first; site <= q.last; ++site) {
                    if (site != me_) {
                        densities_[site] += q.cells;
                    }
                }
            } else if (q.last == me_) {
                replies_[q.owner] += q.cells;
            }
        });
#ifdef OCTOII_CUDA
        if (field_.device() && begin_ != end_) {
            std::vector<astro_cuda::GasPlane> rows;
            size_t offset = 0;
            planes(View::slab, [&](Plane const &q) {
                auto const &box = mesh_.region(q.patch).box;
                rows.push_back({offset, q.n, q.x, box.lowerBound(1), box.lowerBound(2),
                    int(box.span(1)), int(box.span(2)), int(me_ - q.first)});
                offset += q.cells;
            });
            device_ = std::make_unique<astro_cuda::SlabGas>(width_, begin_, end_ - begin_, rows);
        }
#endif
    }

    void pack(Buffers &out) const {
        for (size_t site = 0; site < count_; ++site) {
            out[site].reserve(out[site].size() + densities_[site]);
        }
        planes(View::hydro, [&](Plane const &q) {
            auto const *row = std::begin(mesh_.state(q.patch).getDensity()[0]) + q.offset;
            for (size_t site = q.first; site <= q.last; ++site) {
                if (site != me_) {
                    out[site].insert(out[site].end(), row, row + q.cells);
                }
            }
        });
    }

    // A P3M correction uses just the particle suffix of each packet.
    // Preserve the original spans for the total density projection.
    void skipGas(std::vector<Read> &in) const {
        planes(View::slab, [&](Plane const &q) {
            if (q.owner != me_) take(in[q.owner], q.cells);
        });
    }

    void deposit(std::vector<Read> &in, Write rho) const {
#ifdef OCTOII_CUDA
        std::vector<double> packed;
        if (device_) {
            packed.reserve(device_->size());
        } else
#endif
        {
            std::fill(rho.begin(), rho.end(), 0.);
        }
        // Interleave local and remote contributions in layout order.
        planes(View::slab, [&](Plane const &q) {
            auto const means = q.owner == me_ ?
                Read(std::begin(mesh_.state(q.patch).getDensity()[0]) + q.offset, q.cells) :
                take(in[q.owner], q.cells);
#ifdef OCTOII_CUDA
            if (device_) {
                packed.insert(packed.end(), means.begin(), means.end());
                return;
            }
#endif
            auto const &box = mesh_.region(q.patch).box;
            double const invVolume = 1. / (double(q.n) * q.n * q.n);
            size_t cell = 0;
            for (int y = box.lowerBound(1); y < box.upperBound(1); ++y) {
                for (int z = box.lowerBound(2); z < box.upperBound(2); ++z) {
                    double const coefficient = means[cell++] * invVolume;
                    overlaps(q, y, z, [&](int, int, int, size_t a, double volume) {
                        rho[a] += coefficient * volume;
                    });
                }
            }
        });
#ifdef OCTOII_CUDA
        if (device_) device_->deposit(packed.data(), rho.data());
#endif
    }

    void sample(Buffers &out, Read work, bool step, Result &traffic, Write buffer,
        [[maybe_unused]] double const *deviceWork = nullptr) const {
#ifdef OCTOII_CUDA
        if (field_.device()) {
            sampleDevice(out, step, traffic, buffer, deviceWork);
            return;
        }
#endif
        if (field_.wideGather()) [[unlikely]]
            sampleHost<true>(out, work, step, traffic, buffer);
        else
            sampleHost<false>(out, work, step, traffic, buffer);
    }

private:
    template <bool wide>
    void sampleHost(Buffers &out, Read work, bool step, Result &traffic, Write buffer) const {
        size_t const stride = step ? 5 : 4;
        size_t const partial = stride + (wide ? 3 * (wideWords - 1) : 0);
        // The local work index counts from the first owned cell. The
        // potential has one extra plane at the low end for the ghost.
        auto const potential = field_.potentialSlab();
        size_t const plane = size_t(width_) * width_;
        if (begin_ != end_ && potential.size() != (end_ - begin_ + 2) * plane)
            throw std::runtime_error("Incorrect potential slab size");
        reserveReplies(out, stride);
        // Continue the serial sum on the next slab at a split. Independent
        // splits start together, with one message to the right per round.
        double const invVolume = 1. / (double(width_) * width_ * width_);
        std::vector<double> carry;
        for (size_t depth = 0; depth <= hops_; ++depth) {
            Read prior(carry);
            Buffers next(depth < hops_ ? count_ : 0);
            planes(View::slab, [&](Plane const &q) {
                if (q.first + depth != me_) {
                    return;
                }
                bool const local = q.last == me_ && q.owner == me_;
                auto &dest = q.last == me_ ? out[q.owner] : next[me_ + 1];
                auto row = depth ? take(prior, partial * q.cells) : Read{};
                auto const &box = mesh_.region(q.patch).box;
                size_t cell = 0;
                for (int y = box.lowerBound(1); y < box.upperBound(1); ++y) {
                    for (int z = box.lowerBound(2); z < box.upperBound(2); ++z, ++cell) {
                        std::array<long double, wide ? 3 : 0> extended{};
                        std::array<double, 5> sum{};
                        if (depth) {
                            if constexpr (wide) {
                                for (auto &v : extended)
                                    v = takeWide(row);
                                auto const rest = take(row, stride - 3);
                                std::copy(rest.begin(), rest.end(), sum.begin() + 3);
                            } else {
                                std::copy_n(row.data() + stride * cell, stride, sum.data());
                            }
                        }
                        overlaps(q, y, z, [&](int i, int j, int k, size_t a, double volume) {
                            auto const force = GasForce<wide>::sample(field_, i, j, k);
                            double const weight = volume * invVolume;
                            sum[3] += weight * potential[plane + a];
                            if (step) {
                                sum[4] += weight * work[a];
                            }
                            for (int d = 0; d < 3; ++d) {
                                if constexpr (wide)
                                    extended[d] += weight * force[d];
                                else
                                    sum[d] += weight * force[d];
                            }
                        });
                        if constexpr (wide) {
                            if (q.last != me_) {
                                for (auto const v : extended)
                                    appendWide(dest, v);
                                dest.insert(dest.end(), sum.begin() + 3, sum.begin() + stride);
                                continue;
                            }
                            auto const g = gravity::detail::narrowAcceleration(extended);
                            std::copy(g.begin(), g.end(), sum.begin());
                        }
                        if (local) {
                            store(buffer, q.base + q.offset + cell, sum.data(), step);
                        } else {
                            dest.insert(dest.end(), sum.begin(), sum.begin() + stride);
                        }
                    }
                }
            });
            if (!prior.empty()) {
                throw std::runtime_error("Unexpected AMR gravity plane continuation");
            }
            if (depth < hops_) {
                forward(std::move(next), traffic, carry);
            }
        }
    }

public:
    void unpack(std::vector<Read> &in, Write buffer, bool step) const {
        size_t const stride = step ? 5 : 4;
        // Completed planes arrive from the last slab, in forwarding depth
        // then patch order. The local results are already in the buffer.
        for (size_t depth = 0; depth <= hops_; ++depth) {
            planes(View::hydro, [&](Plane const &q) {
                if (q.last == me_ || q.last - q.first != depth) {
                    return;
                }
                auto const row = take(in[q.last], stride * q.cells);
                for (size_t cell = 0; cell < q.cells; ++cell) {
                    store(buffer, q.base + q.offset + cell, row.data() + stride * cell, step);
                }
            });
        }
    }
};

}    // namespace amr::distributed
