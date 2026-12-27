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
        std::array<Nodes, dimensions> flux;
        limit(cell, values, [&](int q, int d, Shell const& moment) {
            for (int f = 0; f < fields; ++f) {
                flux[d][f][q] = moment[f];
            }
        });
        using Table = DgModeTable<double, dimensions, order>;
        std::size_t stride = 1;
        for (int d = dimensions - 1; d >= 0; --d) {
            auto const x = i / stride % width;
            for (int f = 0; f < fields; ++f) {
                auto const volume =
                    dgAnalyzeDerivative<double, dimensions, order, rule>(d, flux[d][f]);
                for (int j = 0; j < kDerivativeSize<dimensions, order>; ++j) {
                    out[i][f][Table::pairs[d][j].high] += (2 * nu) * volume[j];
                }
                for (int sign : {-1, 1}) {
                    auto const face = dg::toFace(d, sign);
                    std::array<double, facePoints> split;
                    for (int a = 0; a < facePoints; ++a) {
                        int const q = dgLobattoFaceIndex<dimensions, order>(face, a);
                        split[a] = values[f][q] + sign * flux[d][f][q];
                    }
                    auto const projected =
                        dgAnalyze<double, dimensions - 1, order, rule>(split);
                    auto const outgoing = dgLift<double, dimensions, order>(face, projected);
                    auto const incoming =
                        dgLift<double, dimensions, order>(dg::toFace(d, -sign), projected);
                    auto const neighbor = sign < 0 ?
                        (x ? i - stride : i + (width - 1) * stride) :
                        (x + 1 < width ? i + stride : i - (width - 1) * stride);
                    for (int m = 0; m < modes; ++m) {
                        // Factor two from the reference cell cancels
                        // the half in the Lax-Friedrichs splitting.
                        out[i][f][m] -= nu * outgoing[m];
                        out[neighbor][f][m] += nu * incoming[m];
                    }
                }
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
