#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <vector>

#include "gravity.hpp"
#include "gravity_boundary.hpp"

namespace gravity {
namespace {

    struct Level : detail::Mesh {
        std::vector<double> rhs;
        bool periodic;
        double reflection;

        Level(int width, int finest, bool wrap, int order)
          : Mesh(width, width == finest ? order / 2 : 1)
          , rhs(std::size_t(n) * n * n)
          , periodic(wrap)
          // The Dirichlet plane stays half a fine cell outside the box. Linear
          // interpolation through zero there fixes the coarse error ghosts.
          , reflection(double(n - finest) / (n + finest)) {}

        void updateGhosts() {
            if (!periodic && reflection == 0) {
                return;    // Preserve the inhomogeneous fine boundary.
            }
            // Include the previously filled edges for trilinear interpolation.
            for (int d = 0; d < 3; ++d) {
                auto const step = stride[d];
                auto const block = step * pitch;
                for (std::size_t base = 0; base < phi.size(); base += block) {
                    for (std::size_t p = base; p < base + step; ++p) {
                        if (periodic) {
                            for (int l = 0; l < layers; ++l) {
                                phi[p + l * step] = phi[p + (l + n) * step];
                                phi[p + (l + n + layers) * step] = phi[p + (l + layers) * step];
                            }
                        } else {
                            phi[p] = reflection * phi[p + step];
                            phi[p + (n + 1) * step] = reflection * phi[p + n * step];
                        }
                    }
                }
            }
        }

        double shell(std::size_t p, int r) const {
            return (phi[p - r * stride[0]] + phi[p + r * stride[0]]) +
                (phi[p - r * stride[1]] + phi[p + r * stride[1]]) + (phi[p - r] + phi[p + r]);
        }

        template <int order>
        double neighbors(std::size_t p) const {
            if constexpr (order == 4) {
                return (16 * shell(p, 1) - shell(p, 2)) * (1.0 / 12);
            }
            return shell(p, 1);
        }

        template <int order>
        static constexpr double diagonal = order == 4 ? 7.5 : 6.0;

        // Color by (k-i-j) modulo 2 or 4 so even the distance-two
        // neighbors of the 13-point stencil always have a different color.
        template <int order>
        void smooth(int sweeps) {
            for (int pass = 0; pass < order * sweeps; ++pass) {
                for (int i = 0; i < n; ++i) {
                    for (int j = 0; j < n; ++j) {
                        auto const start = index(i + 1, j + 1, 1);
                        auto const b = (std::size_t(i) * n + j) * n;
                        for (int k = (i + j + pass) % order; k < n; k += order) {
                            phi[start + k] = (rhs[b + k] + neighbors<order>(start + k)) *
                                (1.0 / diagonal<order>);
                        }
                    }
                }
                updateGhosts();
            }
        }

        // Fuse the defect and its restriction so no residual volume is needed.
        // The stencil is scaled by h^2. A coarse source is 4 times the mean.
        template <int order>
        double residual(Level* coarse) const {
            double norm2 = 0;
            std::size_t cell = 0;
            for (int i = 0; i < n; i += 2) {
                for (int j = 0; j < n; j += 2) {
                    for (int k = 0; k < n; k += 2) {
                        double sum = 0;
                        for (int x = i; x < i + 2; ++x) {
                            for (int y = j; y < j + 2; ++y) {
                                auto const b = (std::size_t(x) * n + y) * n + k;
                                auto const p = index(x + 1, y + 1, k + 1);
                                for (int z = 0; z < 2; ++z) {
                                    double const r = rhs[b + z] + neighbors<order>(p + z) -
                                        diagonal<order> * phi[p + z];
                                    sum += r;
                                    norm2 += r * r;
                                }
                            }
                        }
                        if (coarse) {
                            coarse->rhs[cell++] = 0.5 * sum;
                        }
                    }
                }
            }
            return norm2;
        }

        void addCorrection(Level const& coarse) {
            auto const& v = coarse.phi;
            auto const sx = coarse.stride[0], sy = coarse.stride[1];
            for (int i = 0; i < n; ++i) {
                for (int j = 0; j < n; ++j) {
                    auto const p = index(i + 1, j + 1, 1);
                    auto const a = coarse.index(i / 2 + 1, j / 2 + 1, 1);
                    auto const b = (i & 1) ? a + sx : a - sx;
                    auto const c = (j & 1) ? a + sy : a - sy;
                    auto const d = (j & 1) ? b + sy : b - sy;
                    auto const xy = [&](int z) {
                        return (9 * v[a + z] + 3 * (v[b + z] + v[c + z]) + v[d + z]) * (1.0 / 64);
                    };
                    double left = xy(-1), middle = xy(0);
                    for (int k = 0; k < n; k += 2) {
                        double const right = xy(k / 2 + 1);
                        phi[p + k] += 3 * middle + left;
                        phi[p + k + 1] += 3 * middle + right;
                        left = middle;
                        middle = right;
                    }
                }
            }
            updateGhosts();
        }

        void fixGauge() {
            long double sum = 0;
            for (int i = 1; i <= n; ++i) {
                for (int j = 1; j <= n; ++j) {
                    auto const p = index(i, j, 1);
                    for (int k = 0; k < n; ++k) {
                        sum += phi[p + k];
                    }
                }
            }
            double const mean = double(sum / rhs.size());
            for (double& value : phi) {
                value -= mean;
            }
        }
    };

    template <int order>
    void cycle(Level* level) {
        if (level->n == 2) {
            level->smooth<order>(16);
            return;
        }
        level->smooth<order>(2);
        auto& coarse = level[1];
        level->residual<order>(&coarse);
        std::fill(coarse.phi.begin(), coarse.phi.end(), 0);
        // A second-order coarse operator only preconditions the fine solve.
        cycle<2>(&coarse);
        level->addCorrection(coarse);
        level->smooth<order>(2);
    }

}    // namespace

struct Solver::Impl {
    Options opts;
    double h;
    std::vector<Level> levels;
#ifdef ASTROTIGER_JAMES
    std::unique_ptr<detail::James> james;
#endif

    Impl(int n, double length, Options options)
      : opts(options) {
        if ((opts.order != 2 && opts.order != 4) || n < opts.order ||
            !std::has_single_bit(unsigned(n)) ||
            std::size_t(n + 4) > std::vector<double>().max_size() / (n + 4) / (n + 4) ||
            !(length > 0 && std::isfinite(length)) ||
            !(opts.gravitationalConstant > 0 && std::isfinite(opts.gravitationalConstant)) ||
            !(opts.tolerance > 0 && opts.tolerance < 1) || opts.maxCycles < 1) {
            throw std::invalid_argument(
                "Gravity requires order 2 or 4, a power-of-two width at least equal to the order, "
                "positive length and G, and valid convergence limits");
        }
        switch (opts.boundary) {
        case Boundary::multipole:
            if (opts.degree < 0 || opts.degree > 16) {
                throw std::invalid_argument("Gravity multipole degree must be in [0,16]");
            }
            break;
        case Boundary::james:
#ifdef ASTROTIGER_JAMES
            james = std::make_unique<detail::James>(n, opts.order / 2);
            break;
#else
            throw std::invalid_argument("James boundaries require ASTROTIGER_JAMES=ON and FFTW3");
#endif
        case Boundary::periodic:
            break;
        default:
            throw std::invalid_argument("Unknown gravity boundary");
        }
        h = length / n;
        for (int width = n; width >= 2; width /= 2) {
            levels.emplace_back(width, n, opts.boundary == Boundary::periodic, opts.order);
        }
    }

    template <int order>
    Convergence poisson(double sourceNorm) {
        auto& fine = levels.front();
        for (int count = 1; count <= opts.maxCycles; ++count) {
            cycle<order>(levels.data());
            double const norm = std::sqrt(fine.residual<order>(nullptr));
            if (norm <= opts.tolerance * sourceNorm) {
                if (fine.periodic) {
                    fine.fixGauge();
                }
                return {count, norm / sourceNorm};
            }
            if (!std::isfinite(norm)) {
                break;
            }
        }
        throw std::runtime_error("Gravity multigrid did not converge");
    }

    Result solve(std::span<double const> density) {
        auto& fine = levels.front();
        if (density.size() != fine.rhs.size()) {
            throw std::invalid_argument("Expected one density per gravity cell");
        }
        std::fill(fine.phi.begin(), fine.phi.end(), 0);
        // Center twice. A large isolated spike in the first cell should
        // not set the reference for every summand in a periodic mean.
        double background = 0, correction = 0;
        if (fine.periodic) {
            background =
                double(std::accumulate(density.begin(), density.end(), 0.L) / density.size());
            long double sum = 0;
            for (double rho : density) {
                sum += rho - background;
            }
            correction = double(sum / density.size());
        }
        double peak = 0;
        for (std::size_t p = 0; p < density.size(); ++p) {
            double const value = (density[p] - background) - correction;
            fine.rhs[p] = value;
            peak = std::max(peak, std::abs(value));
        }
        if (!std::isfinite(peak)) {
            throw std::invalid_argument("Nonfinite gravity source");
        }
        // Scale to code units after the solve. The residual and multipole
        // arithmetic then remain well scaled even at extreme densities.
        int exponent;
        std::frexp(peak, &exponent);
        double const scale = std::ldexp(-1.0, std::clamp(-exponent, -1022, 1023));
        double norm2 = 0;
        for (double& b : fine.rhs) {
            b *= scale;
            norm2 += b * b;
        }
        if (!std::isfinite(norm2)) {
            throw std::invalid_argument("Nonfinite gravity source norm");
        }
        if (norm2 == 0) {
            return {};
        }
        double const norm = std::sqrt(norm2);
        auto const run = [&] { return opts.order == 2 ? poisson<2>(norm) : poisson<4>(norm); };
        Result result;
        if (opts.boundary == Boundary::multipole) {
            result.outsideExpansion = detail::multipole(fine, fine.rhs, opts.degree);
        }
#ifdef ASTROTIGER_JAMES
        if (james) {
            result.screening = run();
            james->apply(fine);
            // Keep the grounded solution as the initial guess for the second solve.
        }
#endif
        result.final = run();
        double const units = -4 * std::numbers::pi * opts.gravitationalConstant * h * h / scale;
        for (double& value : fine.phi) {
            value *= units;
        }
        return result;
    }
};

Solver::Solver(int width, double length, Options options)
  : impl_(std::make_unique<Impl>(width, length, options)) {}

Solver::~Solver() = default;

Result Solver::solve(std::span<double const> density) {
    return impl_->solve(density);
}

double Solver::potential(int i, int j, int k) const {
    auto const& grid = impl_->levels.front();
    assert(std::min({i, j, k}) >= -grid.layers && std::max({i, j, k}) < grid.n + grid.layers);
    return grid.phi[grid.index(i + 1, j + 1, k + 1)];
}

std::array<double, 3> Solver::acceleration(int i, int j, int k) const {
    auto const& grid = impl_->levels.front();
    assert(i >= 0 && i < grid.n && j >= 0 && j < grid.n && k >= 0 && k < grid.n);
    auto const p = grid.index(i + 1, j + 1, k + 1);
    std::array<double, 3> g;
    for (int d = 0; d < 3; ++d) {
        auto const s = grid.stride[d];
        double const delta = grid.phi[p - s] - grid.phi[p + s];
        g[d] = grid.layers == 1 ?
            delta * (0.5 / impl_->h) :
            (8 * delta - (grid.phi[p - 2 * s] - grid.phi[p + 2 * s])) / (12 * impl_->h);
    }
    return g;
}

}    // namespace gravity
