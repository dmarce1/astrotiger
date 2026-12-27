#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <span>
#include <stdexcept>
#include <vector>

#include "fld.hpp"
#ifdef OCTOII_FLD_CUDA
#include "fld_amr.hpp"
#include "fld_gpu.hpp"
#endif
#include "fld_limiter.hpp"
#include "gravity_boundary.hpp"
#include "multigrid.hpp"

namespace fld {
namespace {

    using Face = std::array<double, 3>;

    struct Level : gravity::detail::Mesh {
        static constexpr double *rowScratch = nullptr;
        bool periodic;
        std::array<std::size_t, 3> step;
        std::vector<double> rhs;
        std::vector<Face> face;    // One dt D / h^2 per positive face, shared by both cells.

        Level(int width, Boundary boundary)
          : Mesh(width, 1)
          , periodic(boundary == Boundary::periodic)
          , step{std::size_t(n) * n, std::size_t(n), 1}
          , rhs(step[0] * n)
          , face(rhs.size()) {}

        void updateGhosts() {
            // Include edges and corners for transverse gradients and prolongation.
            for (auto const s : stride) {
                for (std::size_t base = 0; base < phi.size(); base += pitch * s) {
                    for (auto p = base; p < base + s; ++p) {
                        phi[p] = phi[p + (periodic ? n : 1) * s];
                        phi[p + (n + 1) * s] = phi[p + (periodic ? 1 : n) * s];
                    }
                }
            }
        }

        // Compact index b for coefficients and source, padded index p for field.
        void cells(auto visit) const {
            std::size_t b = 0;
            for (int i = 0; i < n; ++i) {
                for (int j = 0; j < n; ++j) {
                    auto p = cell(i, j);
                    for (int k = 0; k < n; ++k, ++p, ++b)
                        visit(b, p);
                }
            }
        }

        void coefficients(std::span<double const> chi, double h, double courant,
            double maxDiffusionLength) {
            std::size_t b = 0;
            for (int i = 0; i < n; ++i) {
                for (int j = 0; j < n; ++j) {
                    auto p = cell(i, j);
                    for (int k = 0; k < n; ++k, ++b, ++p) {
                        int const coord[] = {i, j, k};
                        for (int d = 0; d < 3; ++d) {
                            bool const edge = coord[d] == n - 1;
                            if (edge && !periodic) {
                                face[b][d] = 0;
                                continue;
                            }
                            auto const q = p + stride[d];
                            auto const next = edge ? b - (n - 1) * step[d] : b + step[d];
                            double const mean = .5 * (phi[p] + phi[q]);
                            double const opacity = chi.size() == 1 ? chi[0] :
                                .5 * chi[b] + .5 * chi[next];
                            auto const transverse = [&](std::size_t s) {
                                return .25 * ((phi[p + s] - phi[p - s]) +
                                    (phi[q + s] - phi[q - s]));
                            };
                            double const x = phi[q] - phi[p];
                            double const y = transverse(stride[(d + 1) % 3]);
                            double const z = transverse(stride[(d + 2) % 3]);
                            double const jump = std::sqrt(x * x + y * y + z * z);
                            // A tiny jump in a transparent background can make
                            // roundoff in the new gradient dominate the residual.
                            double const path = detail::diffusivity(mean, jump, opacity * h);
                            face[b][d] = courant * std::min(path, maxDiffusionLength);
                        }
                    }
                }
            }
        }

        // Rediscretize at 2h. Average the four fine faces by area, then
        // divide by four for dt/(2h)^2. No h^2 scaling of the source.
        void coarsen(Level& coarse) const {
            std::size_t b = 0;
            for (int i = 0; i < n; i += 2) {
                for (int j = 0; j < n; j += 2) {
                    for (int k = 0; k < n; k += 2, ++b) {
                        auto const base = i * step[0] + j * step[1] + k;
                        for (int d = 0; d < 3; ++d) {
                            auto const a = base + step[d];
                            auto const u = step[(d + 1) % 3], v = step[(d + 2) % 3];
                            coarse.face[b][d] = (face[a][d] + face[a + u][d] +
                                face[a + v][d] + face[a + u + v][d]) * (1. / 16);
                        }
                    }
                }
            }
        }

        // Red-black Gauss-Seidel and the restricted residual use exactly the
        // same seven-point stencil. A reflecting seam has zero face weight.
        template <bool relax>
        double stencil(int color, Level *coarse) {
            double norm2 = 0;
            for (int i = 0; i < n; ++i) {
                for (int j = 0; j < n; ++j) {
                    auto const row = cell(i, j);
                    auto const base = i * step[0] + j * step[1];
                    auto const left = (i ? base : base + rhs.size()) - step[0];
                    auto const down = (j ? base : base + step[0]) - step[1];
                    int const first = relax ? (i + j + color) % 2 : 0;
                    for (int k = first; k < n; k += relax ? 2 : 1) {
                        auto const p = row + k, b = base + k;
                        Face const minus = {face[left + k][0], face[down + k][1],
                            face[base + (k ? k - 1 : n - 1)][2]};
                        double defect = rhs[b] - phi[p], diagonal = 1;
                        for (int d = 0; d < 3; ++d) {
                            auto const s = stride[d];
                            defect += minus[d] * (phi[p - s] - phi[p]) +
                                face[b][d] * (phi[p + s] - phi[p]);
                            diagonal += minus[d] + face[b][d];
                        }
                        if constexpr (relax) {
                            phi[p] += defect / diagonal;
                        } else if (coarse) {
                            auto const c = ((std::size_t(i / 2) * coarse->n + j / 2) *
                                coarse->n + k / 2);
                            coarse->rhs[c] += .125 * defect;
                        } else {
                            norm2 += defect * defect;
                        }
                    }
                }
            }
            return norm2;
        }

        template <int order, bool reverse = false>
        void smooth(int sweeps, multigrid::Layout = multigrid::Layout::canonical) {
            static_assert(order == 2 && !reverse);
            for (int pass = 0; pass < 2 * sweeps; ++pass) {
                stencil<true>(pass % 2, nullptr);
                updateGhosts();
            }
            if (n == 2) {
                // The constant mode has eigenvalue one, however stiff the diffusion.
                double correction = 0;
                cells([&](auto b, auto p) { correction += rhs[b] - phi[p]; });
                for (auto& value : phi)
                    value += .125 * correction;
            }
        }

        template <int order>
        double residual(Level *coarse) {
            static_assert(order == 2);
            if (coarse)
                std::fill(coarse->rhs.begin(), coarse->rhs.end(), 0.);
            return stencil<false>(0, coarse);
        }

        // A lagged diffusion coefficient can be too large if a new gradient
        // appears on a formerly flat face. Re-solve with a safe coefficient
        // on each such face. For nonnegative energies |R-L| <= R+L.
        bool limitFlux(double courant) {
            bool changed = false;
            cells([&](auto b, auto p) {
                for (int d = 0; d < 3; ++d) {
                    auto const q = p + stride[d];
                    if (face[b][d] * std::abs(phi[q] - phi[p]) >
                        .5 * courant * (phi[p] + phi[q])) {
                        face[b][d] = .5 * courant;
                        changed = true;
                    }
                }
            });
            return changed;
        }
    };

}    // namespace

struct Solver::Impl {
    Options options;
    double h;
    std::vector<Level> levels;

    std::size_t cells = 0;
#ifdef OCTOII_FLD_CUDA
    std::unique_ptr<Composite> device;
#endif

    Impl(int width, double length, Options opts)
      : options(opts) {
        auto const pitch = std::size_t(width) + 2;
        if (width < 2 || !std::has_single_bit(unsigned(width)) ||
            pitch > std::vector<Face>().max_size() / pitch / pitch ||
            !(length > 0 && std::isfinite(length) && length / width > 0) ||
            !(opts.tolerance > 0 && opts.tolerance < 1) || opts.maxCycles < 1 ||
            !(opts.maxDiffusionLength > 0) ||
            (opts.boundary != Boundary::periodic && opts.boundary != Boundary::reflecting))
            throw std::invalid_argument("Invalid FLD mesh, boundary or convergence limits");
        h = length / width;
        cells = std::size_t(width) * width * width;
        if (opts.cuda) {
#ifdef OCTOII_FLD_CUDA
            Layout layout{{0, amr::Region<3>(width)}};
            device = std::make_unique<Composite>(layout, width, length, false, opts);
            return;
#else
            throw std::runtime_error("FLD CUDA requires a CUDA-enabled build");
#endif
        }
        for (int n = width; n >= 2; n /= 2)
            levels.emplace_back(n, opts.boundary);
    }

    void solve(std::span<double> energy, std::span<double const> chi, double courant,
        Result& result) {
        auto& fine = levels.front();
        auto const [lo, hi] = std::minmax_element(energy.begin(), energy.end());
        if (*lo == *hi)
            return;
        double const peak = *hi;
        double norm2 = 0;
        long double total = 0;
        fine.cells([&](auto b, auto p) {
            double const value = energy[b] / peak;
            fine.rhs[b] = fine.phi[p] = value;
            norm2 += value * value;
            total += value;
        });
        fine.updateGhosts();
        fine.coefficients(chi, h, courant, options.maxDiffusionLength);
        double const threshold = options.tolerance * options.tolerance * norm2;
        bool rebuild = true;
        for (int cycle = 0; cycle < options.maxCycles; ++cycle) {
            if (rebuild) {
                for (std::size_t l = 1; l < levels.size(); ++l)
                    levels[l - 1].coarsen(levels[l]);
                rebuild = false;
            }
            multigrid::cycle<2>(levels.data());
            ++result.cycles;
            double const defect = fine.residual<2>(nullptr);
            if (!std::isfinite(defect))
                break;
            if (defect > threshold)
                continue;

            // Enforce the closed-box integral, preserving dark cells. Check
            // the actual residual again after removing iterative roundoff.
            long double sum = 0;
            fine.cells([&](auto, auto p) { sum += std::max(0., fine.phi[p]); });
            if (!(sum > 0))
                break;
            double const factor = double(total / sum);
            for (double& value : fine.phi)
                value = std::max(0., value) * factor;
            rebuild = fine.limitFlux(courant);
            if (rebuild)
                continue;
            double const final = fine.residual<2>(nullptr);
            if (final <= threshold) {
                fine.cells([&](auto b, auto p) { energy[b] = peak * fine.phi[p]; });
                result.relativeResidual = std::max(result.relativeResidual, std::sqrt(final / norm2));
                return;
            }
        }
        throw std::runtime_error("FLD multigrid did not converge");
    }
};

Solver::Solver(int width, double length, Options options)
  : impl_(std::make_unique<Impl>(width, length, options)) {}

Solver::~Solver() = default;

Result Solver::advance(
    std::span<double> energy, std::span<double const> extinction, double lightTravel) {
    auto const cells = impl_->cells;
    auto const groups = energy.size() / cells;
    auto const valid = [](double x) { return x >= 0 && std::isfinite(x); };
    if (groups == 0 || energy.size() % cells ||
        (extinction.size() != groups && extinction.size() != energy.size()) ||
        !(lightTravel > 0 && std::isfinite(lightTravel)) ||
        !std::all_of(energy.begin(), energy.end(), valid) ||
        !std::all_of(extinction.begin(), extinction.end(), valid))
        throw std::invalid_argument("Invalid FLD energy, opacity or light travel distance");
#ifdef OCTOII_FLD_CUDA
    if (impl_->device) {
        auto &engine = gpu::Access::get(*impl_->device);
        engine.load(energy.data(), groups, false,
            extinction.size() == groups ? nullptr : extinction.data());
        auto const stats = engine.transport(energy.data(), extinction.data(), lightTravel);
        return {stats.cycles, stats.relativeResidual};
    }
#endif
    Result result;
    auto const stride = extinction.size() / groups;
    for (std::size_t g = 0; g < groups; ++g)
        impl_->solve(energy.subspan(g * cells, cells), extinction.subspan(g * stride, stride),
            lightTravel / impl_->h, result);
    return result;
}

}    // namespace fld
