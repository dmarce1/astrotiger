#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

#include <fftw3.h>

#include "gravity_boundary.hpp"
#include "gravity_simd.hpp"

namespace gravity::detail {
namespace {

    // The packed face and the transform line are disjoint. Keep the order
    // of contractions across rows and quadrature nodes unchanged.
    void addScaled(double* dst, double const* src, int n, double scale) {
        forRow(0, n, [&]<typename V>(int i) {
            using std::fma;
            store(dst + i, fma(V(scale), load<V>(src + i), load<V>(dst + i)));
        });
    }

    using Plan = std::unique_ptr<fftw_plan_s, decltype(&fftw_destroy_plan)>;

    // K_j(u) is Fourier coefficient j of exp(-u^2 symbol(theta)). At
    // order 2 this equals exp(-2 u^2) I_j(2 u^2). Keep the first alias
    // 2M-(extent-1) well into the tail. See Gabbard & van Rees, section 3.
    std::vector<double> heatKernel(int n, double u, int layers) {
        int const extent = n + 2 * layers;
        int const m = std::max(extent, 20 + int(14 * u));
        std::vector<double> k(extent);
        for (int a = 0; a <= m; ++a) {
            double const theta = std::numbers::pi * a / m;
            double const s = std::sin(0.5 * theta);
            double const x = 2 * u * s;
            double const x2 = x * x;
            if (x2 > 45) {
                break;
            }
            // Fourth order has symbol 4 sin^2(theta/2) [1+sin^2(theta/2)/3].
            double const symbol = x2 * (layers == 1 ? 1 : 1 + s * s / 3);
            double const factor = ((a == 0 || a == m) ? 0.5 : 1) * std::exp(-symbol) / m;
            for (int i = 0; i < extent; ++i) {
                k[i] = std::fma(factor, std::cos(i * theta), k[i]);
            }
        }
        return k;
    }

    // Integral from 0 to infinity in u=sqrt(t). Resolve each spatial
    // scale with a 16-point Gauss-Legendre rule, then integrate in n/u
    // on the last interval to include the full algebraic tail.
    void quadrature(int n, auto&& add) {
        constexpr double nodes[][2] = {{0.09501250983763744, 0.1894506104550685},
            {0.28160355077925891, 0.1826034150449236}, {0.45801677765722739, 0.16915651939500254},
            {0.61787624440264375, 0.14959598881657673}, {0.75540440835500303, 0.12462897125553387},
            {0.86563120238783174, 0.09515851168249278}, {0.94457502307323258, 0.06225352393864789},
            {0.98940093499164993, 0.02715245941175409}};
        for (auto const& [x, w] : nodes) {
            for (int sign : {-1, 1}) {
                double const v = 0.5 * (1 + sign * x);
                add(v, w * v);
                for (int a = 1; a < n; a *= 2) {
                    double const u = a * (1 + v);
                    add(u, w * a * u);
                }
                add(n / v, w * n * n / (v * v * v));
            }
        }
    }

    struct Term {
        std::vector<double> k;
        std::vector<double> spectrum;
    };

}    // namespace

// James (1977), Moon et al. (2019) section 4. For the dimension-split
// operator A=-h^2 Laplacian, its infinite-lattice inverse is
//   A^-1(i,j,k) = integral K_i(u) K_j(u) K_k(u) 2u du.
// This separability keeps all transforms and workspace on faces or lines.
// A real Hartley transform diagonalizes convolution by an even kernel;
// two passes give the identity times the padded transform length.
struct James::Data {
    int const n, pad, layers;
    std::vector<double> line, square;
    Plan linePlan, facePlan;
    std::vector<Term> terms;
    std::vector<std::array<std::vector<double>, 2>> parallel;

    Data(int width, int depth)
      : n(width)
      , pad(2 * n)
      , layers(depth)
      , line(pad)
      , square(std::size_t(pad) * pad)
      , linePlan(fftw_plan_r2r_1d(pad, line.data(), line.data(), FFTW_DHT, FFTW_ESTIMATE),
            fftw_destroy_plan)
      , facePlan(fftw_plan_r2r_2d(
                     pad, pad, square.data(), square.data(), FFTW_DHT, FFTW_DHT, FFTW_ESTIMATE),
            fftw_destroy_plan) {
        if (!linePlan || !facePlan) {
            throw std::runtime_error("Cannot create James boundary transforms");
        }
        parallel.resize(layers * layers);
        for (auto& pair : parallel) {
            for (auto& kernel : pair) {
                kernel.resize(std::size_t(n + 1) * (n + 1));
            }
        }
        quadrature(n, [&](double u, double weight) {
            auto k = heatKernel(n, u, layers);
            for (int i = 0; i < pad; ++i) {
                line[i] = k[std::min(i, pad - i)];
            }
            fftw_execute(linePlan.get());
            for (int src = 0; src < layers; ++src) {
                for (int dst = 0; dst < layers; ++dst) {
                    for (int odd = 0; odd < 2; ++odd) {
                        auto const normalAt = [&](int l) {
                            return k[std::abs(dst - l)] + (odd ? -1 : 1) * k[n + 1 + dst + l];
                        };
                        double const normal = screen(src, normalAt);
                        double const scale = 0.5 * weight * normal / (double(pad) * pad);
                        for (int i = 0; i <= n; ++i) {
                            auto* row =
                                parallel[src * layers + dst][odd].data() + std::size_t(i) * (n + 1);
                            addScaled(row, line.data(), n + 1, scale * line[i]);
                        }
                    }
                }
            }
            for (double& value : line) {
                value *= weight / pad;
            }
            terms.push_back({std::move(k), line});
        });
    }

    // -A psi in the ghost layers equals psi_1 at order 2. At order 4
    // it is (16 psi_1 - psi_2)/12 and -psi_1/12. Apply the transpose
    // to the Green's function to use the interior directly as input.
    double screen(int src, auto const& kernel) const {
        if (layers == 1) {
            return kernel(0);
        }
        return src == 0 ? (16 * kernel(0) - kernel(1)) / 12 : -kernel(0) / 12;
    }

    // The two parallel faces have a symmetric 2x2 convolution. Transform
    // their sum and difference once each and unpack onto both ghost faces.
    void opposite(Mesh& mesh, int f, int src, int dst) {
        auto& v = mesh.phi;
        for (int odd = 0; odd < 2; ++odd) {
            double const sign = odd ? -1 : 1;
            std::fill(square.begin(), square.end(), 0);
            for (int i = 0; i < n; ++i) {
                for (int j = 0; j < n; ++j) {
                    square[std::size_t(i) * pad + j] =
                        v[mesh.face(f, i, j, 1 + src)] + sign * v[mesh.face(f + 1, i, j, 1 + src)];
                }
            }
            fftw_execute(facePlan.get());
            for (int i = 0; i < pad; ++i) {
                auto const* row = parallel[src * layers + dst][odd].data() +
                    std::size_t(std::min(i, pad - i)) * (n + 1);
                for (int j = 0; j < pad; ++j) {
                    square[std::size_t(i) * pad + j] *= row[std::min(j, pad - j)];
                }
            }
            fftw_execute(facePlan.get());
            for (int i = 0; i < n; ++i) {
                for (int j = 0; j < n; ++j) {
                    double const value = square[std::size_t(i) * pad + j];
                    v[mesh.face(f, i, j, -dst)] += value;
                    v[mesh.face(f + 1, i, j, -dst)] += sign * value;
                }
            }
        }
    }

    // Perpendicular faces share one axis. Contract the source in the
    // target-normal direction, convolve along the shared axis, then spread
    // in the source-normal direction. The other orientation swaps rows/columns.
    void adjacent(Mesh& mesh, int from, int to, int s, int t) {
        auto const& step = mesh.stride;
        auto const shared = step[3 - from / 2 - to / 2];
        auto const srcStep = step[to / 2], dstStep = step[from / 2];
        auto const* source = mesh.phi.data() + mesh.face(from, 0, 0, s + 1);
        auto* target = mesh.phi.data() + mesh.face(to, 0, 0, -t);
        // Reuse the idle 2-D transform buffer. Pack each face once so the
        // quadrature sweeps always have unit stride along the common axis.
        auto* src = square.data();
        auto* dst = src + std::size_t(n) * n;
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
                src[std::size_t(i) * n + j] = source[i * srcStep + j * shared];
                dst[std::size_t(i) * n + j] = target[i * dstStep + j * shared];
            }
        }
        for (auto const& term : terms) {
            std::fill(line.begin(), line.end(), 0);
            for (int i = 0; i < n; ++i) {
                double const k = term.k[(to % 2 ? n - i : i + 1) + t];
                addScaled(line.data(), src + std::size_t(i) * n, n, k);
            }
            fftw_execute(linePlan.get());
            forRow(0, pad, [&]<typename V>(int i) {
                store(&line[i], load<V>(&line[i]) *
                    load<V>(&term.spectrum[i]));
            });
            fftw_execute(linePlan.get());
            for (int i = 0; i < n; ++i) {
                double const k =
                    screen(s, [&](int l) { return term.k[(from % 2 ? n - i : i + 1) + l]; });
                addScaled(dst + std::size_t(i) * n, line.data(), n, k);
            }
        }
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
                target[i * dstStep + j * shared] = dst[std::size_t(i) * n + j];
            }
        }
    }
};

James::James(int n, int layers)
  : data_(std::make_unique<Data>(n, layers)) {}
James::~James() = default;

void James::apply(Mesh& mesh) {
    // Grounded ghost values are zero. Add -A^-1 times the exterior
    // stencil residual, including the finite self term, on each layer.
    for (int s = 0; s < mesh.layers; ++s) {
        for (int t = 0; t < mesh.layers; ++t) {
            for (int f = 0; f < 6; f += 2) {
                data_->opposite(mesh, f, s, t);
            }
            for (int from = 0; from < 6; ++from) {
                for (int to = 0; to < 6; ++to) {
                    if (from / 2 != to / 2) {
                        data_->adjacent(mesh, from, to, s, t);
                    }
                }
            }
        }
    }
}

}    // namespace gravity::detail
