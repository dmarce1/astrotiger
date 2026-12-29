// Transport one lab-frame kinetic shell over a periodic Cartesian mesh.
// The shell speed is included in the Courant number. All moment fluxes
// below use the unit sphere, independently of the radiation speed.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "dg/dg_transforms.hpp"
#include "lepton_stream.hpp"

namespace radiation::leptons {

namespace lepton_detail {

// Opposite Legendre endpoints differ by (-1)^k. Keep the factor and Courant
// multiplications in that order, and update the donor first if width is one.
template <int D, int N, int axis>
inline void liftPair(int sign, double nu, std::array<double, kModeSize<D - 1, N>> const& face,
    std::array<double, kModeSize<D, N>>& donor, std::array<double, kModeSize<D, N>>& neighbor) {
    using Lines = dg_detail::ModeLines<D, N, Degree::total>;
    dg_detail::forEachLine(std::make_integer_sequence<int, Lines::count>{}, [&]<int j>() {
        for (int k = 0; k < Lines::length(axis, j); ++k) {
            int const m = Lines::template index<axis>(j, k);
            double const factor = k + .5;
            double const value = (k % 2 && sign < 0 ? -factor : factor) * face[j];
            donor[m] -= nu * value;
            neighbor[m] += nu * (k % 2 ? -value : value);
        }
    });
}

// A directional flux appends one Cartesian index to the angular moment.
// M2 through M4 extract identical permutations from the same symmetric
// tensors. In M1 the two off-diagonal products can round differently.
template <int D, int rank, int points>
struct FluxRows {
    static constexpr int fields = (rank + 1) * (rank + 1);
    static constexpr bool compact = rank > 1 && D > 1;
    static constexpr auto plan = [] {
        struct Plan {
            std::array<std::array<unsigned char, fields>, D> index;
            std::array<unsigned char, D * fields> source;
            std::array<int, D + 1> start;
        };
        Plan result{};
        // The field order in M2, M3 and M4 is graded, then decreasing x
        // and y powers. Terms with two z indices are absent by the trace.
        int slot[rank + 2][rank + 2][3]{};
        int next = 0;
        for (int d = 0; d < D; ++d) {
            int f = 0;
            for (int l = 0; l <= rank; ++l) {
                for (int x = l; x >= 0; --x) {
                    for (int z = 0; z <= 1 && x + z <= l; ++z, ++f) {
                        int const y = l - x - z;
                        int& id = slot[x + (d == 0)][y + (d == 1)][z + (d == 2)];
                        if (!compact || id == 0) {
                            result.source[next] = f;
                            id = ++next;
                        }
                        result.index[d][f] = id - 1;
                    }
                }
            }
            result.start[d + 1] = next;
        }
        return result;
    }();

    using Row = std::array<double, points>;
    std::array<Row, plan.start[D]> data;

    void save(int q, int d, std::array<double, fields> const& flux) {
        if constexpr (compact) {
            for (int j = plan.start[d]; j < plan.start[d + 1]; ++j) {
                data[j][q] = flux[plan.source[j]];
            }
        } else {
            for (int f = 0; f < fields; ++f) {
                data[d * fields + f][q] = flux[f];
            }
        }
    }

    Row const& operator()(int d, int f) const {
        return data[compact ? plan.index[d][f] : d * fields + f];
    }
};


}    // namespace lepton_detail

// Alldredge & Schneider (2015), arXiv:1501.03660. Use the same Gauss-Lobatto
// nodes for closure, realizability limiting and numerical face fluxes.
template <int dimensions, int rank, int order>
struct StreamingDG {
    static_assert(dimensions >= 1 && dimensions <= 3 && order >= 1);
    static constexpr auto rule = Quadrature::gaussLobatto;
    static constexpr int modes = kModeSize<dimensions, order>;
    static constexpr int fields = (rank + 1) * (rank + 1);
    static constexpr int points = kNodeSize<dimensions, order, rule>;
    static constexpr int facePoints = kNodeSize<dimensions - 1, order, rule>;
    using Shell = typename MultigroupExchange<rank>::Moments;
    using Cell = std::array<std::array<double, modes>, fields>;
    using Grid = std::span<Cell>;
    using Nodes = std::array<std::array<double, points>, fields>;

private:
    // One pressure or entropy inversion per node for all directions.
    static bool evaluate(Shell const& u, int first, int last, auto const& save) {
        if (!(u[0] >= 0 && std::isfinite(u[0]) &&
                std::hypot(u[1], u[2], u[3]) <= (1 + 1.e-12) * u[0])) {
            return false;
        }
        if (u[0] == 0) {
            if (u != Shell{}) {
                return false;
            }
            for (int d = first; d < last; ++d) {
                save(d, Shell{});
            }
            return true;
        }
        try {
            auto const closure = closeShell<dimensions, rank>(u);
            for (int d = first; d < last; ++d) {
                save(d, shellFlux<rank>(u, closure, d));
            }
        } catch (std::domain_error const&) {
            return false;
        }
        return true;
    }

    // Contract every angular component by the same factor about its cell
    // average. This preserves traces, the mean and its material four-momentum.
    // The last attempt is a piecewise constant reconstruction.
    static void limit(Cell& cell, Nodes& values, auto const& save) {
        for (int retry = 0;; ++retry) {
            for (int f = 0; f < fields; ++f) {
                values[f] = dgSynthesize<double, dimensions, order, rule>(cell[f]);
            }
            bool valid = true;
            for (int q = 0; q < points; ++q) {
                Shell u;
                for (int f = 0; f < fields; ++f) {
                    u[f] = values[f][q];
                }
                if (!evaluate(u, 0, dimensions, [&](int d, Shell const& flux) {
                        save(q, d, flux);
                    })) {
                    valid = false;
                    break;
                }
            }
            if (valid) {
                return;
            }
            if (retry == 9) {
                throw std::domain_error("Unresolved DG lepton mean");
            }
            for (auto& field : cell) {
                for (int m = 1; m < modes; ++m) {
                    field[m] = retry == 8 ? 0. : .5 * field[m];
                }
            }
        }
    }

    // A mean-only grid uses the monotonized central MUSCL reconstruction.
    // Apply a common contraction if either trace leaves the moment cone.
    static void muscl(Grid in, Grid out, std::size_t i, std::size_t lo, std::size_t hi,
        int d, double nu) {
        Shell slope;
        for (int f = 0; f < fields; ++f) {
            double const a = in[i][f][0] - in[lo][f][0], b = in[hi][f][0] - in[i][f][0];
            double const centered = .25 * (a + b);
            slope[f] = a > 0 && b > 0 ? std::min({a, b, centered}) :
                a < 0 && b < 0 ? std::max({a, b, centered}) : 0.;
        }
        auto const trace = [&](int sign, Shell& split) {
            Shell u;
            for (int f = 0; f < fields; ++f) {
                u[f] = in[i][f][0] + sign * slope[f];
            }
            return evaluate(u, d, d + 1, [&](int, Shell const& flux) {
                for (int f = 0; f < fields; ++f) {
                    split[f] = (.5 * nu) * (u[f] + sign * flux[f]);
                }
            });
        };
        Shell left, right;
        for (int retry = 0; !(trace(-1, left) && trace(1, right)); ++retry) {
            if (retry == 9) {
                throw std::domain_error("Unresolved MUSCL lepton mean");
            }
            for (double& v : slope) {
                v = retry == 8 ? 0. : .5 * v;
            }
        }
        for (int f = 0; f < fields; ++f) {
            out[lo][f][0] += left[f];
            out[hi][f][0] += right[f];
            out[i][f][0] -= left[f] + right[f];
        }
    }

    // Assemble the weak derivative and the two outgoing half fluxes.
    // Opposite lifts share exactly the same projected face polynomial.
    static void modal(Cell& cell, Grid out, std::size_t i, std::size_t width, double nu) {
        Nodes values;
        lepton_detail::FluxRows<dimensions, rank, points> flux;
        limit(cell, values, [&](int q, int d, Shell const& moment) {
            flux.save(q, d, moment);
        });
        using Table = DgModeTable<double, dimensions, order>;
        std::size_t stride = 1;
        for (int d = dimensions - 1; d >= 0; --d) {
            auto const x = i / stride % width;
            for (int f = 0; f < fields; ++f) {
                auto const& row = flux(d, f);
                auto const volume = dgAnalyzeDerivative<double, dimensions, order, rule>(d, row);
                for (int j = 0; j < kDerivativeSize<dimensions, order>; ++j) {
                    out[i][f][Table::pairs[d][j].high] += (2 * nu) * volume[j];
                }
                dg_detail::withIndex<dimensions>(d, [&]<int axis>() {
                    for (int sign : {-1, 1}) {
                        auto const face = dg::toFace(axis, sign);
                        std::array<double, facePoints> split;
                        for (int a = 0; a < facePoints; ++a) {
                            int const q = dgLobattoFaceIndex<dimensions, order>(face, a);
                            split[a] = values[f][q] + sign * row[q];
                        }
                        auto const projected =
                            dgAnalyze<double, dimensions - 1, order, rule>(split);
                        auto const neighbor = sign < 0 ?
                            (x ? i - stride : i + (width - 1) * stride) :
                            (x + 1 < width ? i + stride : i - (width - 1) * stride);
                        // Reference-cell scaling cancels the half in the flux split.
                        lepton_detail::liftPair<dimensions, order, axis>(
                            sign, nu, projected, out[i][f], out[neighbor][f]);
                    }
                });
            }
            stride *= width;
        }
    }

    static void euler(Grid in, Grid out, Grid base, double weight,
        std::size_t width, double nu) {
        std::fill(out.begin(), out.end(), Cell{});
        for (std::size_t i = 0; i < in.size(); ++i) {
            if constexpr (order == 1) {
                std::size_t stride = 1;
                for (int d = dimensions - 1; d >= 0; --d) {
                    auto const x = i / stride % width;
                    auto const lo = x ? i - stride : i + (width - 1) * stride;
                    auto const hi = x + 1 < width ? i + stride : i - (width - 1) * stride;
                    muscl(in, out, i, lo, hi, d, nu);
                    stride *= width;
                }
            } else {
                modal(in[i], out, i, width, nu);
            }
        }
        for (std::size_t i = 0; i < in.size(); ++i) {
            for (int f = 0; f < fields; ++f) {
                for (int m = 0; m < modes; ++m) {
                    double const value = in[i][f][m] + out[i][f][m];
                    out[i][f][m] = weight == 1 ? value :
                        std::lerp(base[i][f][m], value, weight);
                }
            }
        }
    }

    static void finish(Grid grid) {
        for (auto& cell : grid) {
            if constexpr (order > 1) {
                Nodes values;
                limit(cell, values, [](int, int, Shell const&) {});
            } else {
                Shell u;
                for (int f = 0; f < fields; ++f) {
                    u[f] = cell[f][0];
                }
                if (!evaluate(u, 0, 0, [](int, Shell const&) {})) {
                    throw std::domain_error("Unresolved MUSCL lepton update");
                }
            }
        }
    }

    // A combination of exact beams and discrete entropy states may
    // leave the angular grid. Retry the whole substep conservatively,
    // never clipping an individual cell's number or momentum.
    static void fallback(Grid in, Grid out, std::size_t width, double nu) {
        std::vector<Shell> means(in.size()), result(in.size());
        for (std::size_t i = 0; i < in.size(); ++i) {
            for (int f = 0; f < fields; ++f) {
                means[i][f] = in[i][f][0];
            }
        }
        streamRank<dimensions, rank>(means, result, width, nu);
        for (std::size_t i = 0; i < in.size(); ++i) {
            for (int f = 0; f < fields; ++f) {
                out[i][f] = {result[i][f]};
            }
        }
        finish(out);
    }

public:
    // All three mutable buffers have one Cell per spatial cell. Return
    // the buffer containing the accepted, limited SSPRK(3,3) solution.
    static Grid advance(Grid base, Grid next, Grid work, std::size_t width, double courant) {
        if (!width || base.size() != next.size() || base.size() != work.size() ||
            base.data() == next.data() || base.data() == work.data() || next.data() == work.data() ||
            !(courant >= 0 && dimensions * courant <= 1 + 1.e-13)) {
            throw std::invalid_argument("Invalid lepton streaming buffers or step");
        }
        auto count = base.size();
        for (int d = 0; d < dimensions; ++d) {
            if (count % width != 0) {
                throw std::invalid_argument("Invalid lepton streaming grid");
            }
            count /= width;
        }
        if (count != 1) {
            throw std::invalid_argument("Invalid lepton streaming grid");
        }
        if (courant == 0 || (order == 1 && width == 1)) {
            return base;
        }
        // Each normalized endpoint weight is 1/[order*(order+1)]. A
        // corner supplies at most D outgoing faces, each using nu times
        // the nodal density. The remainder and both split states are
        // positive. MUSCL uses the two equal endpoint weights per axis.
        int const steps = std::max(1, int(std::ceil(courant * dimensions * order * (order + 1))));
        double const nu = courant / steps;
        for (int step = 0; step < steps; ++step) {
            try {
                euler(base, next, base, 1., width, nu);
                euler(next, work, base, .25, width, nu);
                euler(work, next, base, 2. / 3, width, nu);
                if (step + 1 == steps) {
                    finish(next);
                }
            } catch (std::domain_error const&) {
                fallback(base, next, width, nu);
            }
            std::swap(base, next);
        }
        return base;
    }
};

}    // namespace radiation::leptons
