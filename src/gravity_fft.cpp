// Cell-centered spectral Poisson solve. Lengths below are in cells. The
// common solver restores G h^2 after inverting the dimensionless operator.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <memory>
#include <new>
#include <numbers>
#include <span>
#include <stdexcept>
#include <vector>

#include <fftw3.h>

#ifdef OCTOII_CUDA
#include "cuda_backend.hpp"
#include "cuda_p3m_mesh.hpp"
#endif
#include "gravity_boundary.hpp"
#include "gravity_fft_kernel.hpp"
#include "gravity_fftw.hpp"
#include "gravity_p3m.hpp"
#include "gravity_p3m_difference.hpp"
#include "gravity_p3m_grid.hpp"

namespace gravity::detail {
namespace {

    // REDFT00 on p+1 entries equals the real DFT of their length-2p even
    // extension. No extra endpoint weights are needed in either transform.
    template <int D>
    void cosine(double *data, int width) {
        int const shape[]{width, width, width};
        fftw_r2r_kind const kind[]{FFTW_REDFT00, FFTW_REDFT00, FFTW_REDFT00};
        auto plan = makePlan(fftw_plan_r2r, D, shape, data, data, kind);
        fftw_execute(plan.get());
    }

    // Vico, Greengard & Ferrando (2016), with the real cosine setup of
    // Mayani et al. (2025). The cutoff exceeds sqrt(D) * m/2, but stays
    // below m. No period-2m copy intersects the needed displacement box.
    template <int D>
    void freeSpace(double *work, double *kernel, int n, int m) {
        auto const multiplier = truncatedGreen<D>(m);
        // Reuse permuted samples instead of evaluating transcendental
        // functions at every lattice point. Slice i=0 is the complete 2D case.
        int const q = m + 1;
        auto const row = [=](int i, int j) { return work + (std::size_t(i) * q + j) * q; };
        for (int i = 0; i < planes<D>(q); ++i) {
            for (int j = 0; j < i; ++j)
                std::copy_n(row(j, i), q, row(i, j));
            for (int j = i; j < q; ++j) {
                double *dest = row(i, j);
                for (int k = 0; k < j; ++k)
                    dest[k] = row(i, k)[j];
                double const r2 = double(i) * i + double(j) * j;
                for (int k = j; k < q; ++k)
                    dest[k] = multiplier(r2 + double(k) * k);
            }
        }
        cosine<D>(work, q);
        int const retained = m / 2 + 1;
        // Crop physical displacements for the smaller convolution. Fold
        // the two unnormalized inverse factors into the cached spectrum.
        double const scale = 1. / (double(volume<D>(2 * m)) * volume<D>(m));
        for (int i = 0; i < planes<D>(retained); ++i)
            for (int j = 0; j < retained; ++j) {
                auto *dest = kernel + (std::size_t(i) * retained + j) * retained;
                auto const *src = row(i, j);
                for (int k = 0; k < retained; ++k)
                    dest[k] = scale * src[k];
            }
        cosine<D>(kernel, retained);
        // Adding the same value to every retained displacement changes
        // only the normalized DC multiplier. Never discard isolated mass.
        kernel[0] += greenOffset<D>(n, m);
    }

#ifdef OCTOII_CUDA
    // Select the backend once per solver. FFTW plans and buffers are
    // never allocated for a CUDA mesh. The common solver centers the
    // input, handles a zero RHS and restores gravitational units.
    class DeviceP3m final : public CellSolver {
        astro_cuda::P3mMesh device;

    public:
        DeviceP3m(int n, int layers, bool periodic, bool clouds)
          : device(n, periodic ? n : paddedWidth(n, layers), layers, grid_p3m::split,
                grid_p3m::shortKernel(), periodic ? p3m::cloudFilter(n) : std::vector<double>{},
                periodic && !clouds ? grid_p3m::filter(n) : std::vector<double>{}) {}

        void solve(Mesh &mesh, std::span<double const> density) override {
            device.solve(density.data(), mesh.phi.data(), false);
        }

        void solveP3mCorrection(Mesh &mesh, std::span<double const> density) override {
            device.solve(density.data(), mesh.phi.data(), true);
        }
    };
#endif

    template <int D>
    class Fourier final : public CellSolver {
        int const n, m, pitch;
        bool const gridPairs;
        std::vector<double> filter;
        std::unique_ptr<grid_p3m::Difference> difference;
        std::unique_ptr<double[], decltype(&fftw_free)> work;
        std::unique_ptr<double[]> kernel;
        Plan forward, inverse;

        fftw_complex *spectrum() {
            return reinterpret_cast<fftw_complex *>(work.get());
        }

        void load(std::span<double const> density) {
            // The previous inverse left a potential in the padding.
            auto *out = work.get();
            auto const *in = density.data();
            for (int i = 0; i < planes<D>(n); ++i) {
                for (int j = 0; j < n; ++j) {
                    std::copy_n(in, n, out);
                    in += n;
                    if (m != n)
                        std::fill(out + n, out + m, 0.);
                    out += pitch;
                }
                auto *next = out + std::size_t(m - n) * pitch;
                std::fill(out, next, 0.);
                out = next;
            }
            if constexpr (D == 3)
                std::fill(out, work.get() + std::size_t(m) * m * pitch, 0.);
        }

        void multiply(bool correction = false) {
            auto *modes = spectrum();
            int const width = m / 2 + 1;
            double const factor = -double(n) * n / (pi * volume<D>(n));
            for (int i = 0; i < planes<D>(m); ++i) {
                int const x = std::min(i, m - i);
                for (int j = 0; j < m; ++j, modes += width) {
                    int const y = std::min(j, m - j);
                    if (correction) {
                        difference->multiply(modes, x, y, filter, factor);
                    } else if (kernel) {
                        auto const *weights = kernel.get() + (std::size_t(x) * width + y) * width;
                        for (int k = 0; k < width; ++k) {
                            modes[k][0] *= weights[k];
                            modes[k][1] *= weights[k];
                        }
                    } else {
                        // Periodic continuum symbol -4 pi / |2 pi k/n|^2.
                        // Only this branch removes the zero mode.
                        double const r2 = double(x) * x + double(y) * y;
                        if (r2 == 0)
                            modes[0][0] = modes[0][1] = 0;
                        auto const apply = [&](auto numerator) {
                            for (int k = r2 == 0; k < width; ++k) {
                                double const weight = numerator(k) / (r2 + double(k) * k);
                                modes[k][0] *= weight;
                                modes[k][1] *= weight;
                            }
                        };
                        if (filter.empty())
                            apply([=](int) { return factor; });
                        else {
                            double const xy = factor * filter[x] * filter[y];
                            apply([&](int k) { return xy * filter[k]; });
                        }
                    }
                }
            }
        }

        void extract(Mesh &mesh) const {
            int const g = mesh.layers;
            // Negative coordinates always live at the end of the transform.
            // Positive isolated ghosts are at n, positive periodic ones at 0.
            auto const index = [this](int i) { return i < 0 ? m + i : i >= m ? i - m : i; };
            for (int i = D == 3 ? -g : 0; i < (D == 3 ? n + g : 1); ++i) {
                for (int j = -g; j < n + g; ++j) {
                    auto const *src = work.get() + (std::size_t(index(i)) * m + index(j)) * pitch;
                    auto *dst = mesh.phi.data() + (D == 3 ? mesh.cell(i, j, 0) : mesh.cell(j, 0));
                    std::copy_n(src + m - g, g, dst - g);
                    std::copy_n(src, n, dst);
                    std::copy_n(src + (m == n ? 0 : n), g, dst + n);
                }
            }
        }

    public:
        Fourier(int size, Options const &opts)
          : n(size)
          , m(opts.boundary == Boundary::periodic ? n : paddedWidth(n, opts.order / 2))
          , pitch(m + 2)
          , gridPairs(opts.method == Method::p3m && !opts.p3mClouds)
          , work(fftw_alloc_real(m == n || gridPairs ? volume<D>(m) / m * pitch : volume<D>(m + 1)),
                fftw_free) {
            if (!work)
                throw std::bad_alloc();
            if (m != n) {
                kernel = std::make_unique_for_overwrite<double[]>(volume<D>(m / 2 + 1));
                if (gridPairs) {
                    grid_p3m::isolated(kernel.get(), m);
                    cosine<3>(kernel.get(), m / 2 + 1);
                } else {
                    freeSpace<D>(work.get(), kernel.get(), n, m);
                }
            } else if (gridPairs) {
                filter = grid_p3m::filter(n);
            } else if (opts.p3mClouds) {
                filter = p3m::cloudFilter(n);
            }
            int const shape[]{m, m, m};
            forward = makePlan(fftw_plan_dft_r2c, D, shape, work.get(), spectrum());
            inverse = makePlan(fftw_plan_dft_c2r, D, shape, spectrum(), work.get());
        }

        void solveP3mCorrection(Mesh &mesh, std::span<double const> density) override {
            if (!difference)
                difference = std::make_unique<grid_p3m::Difference>(n);
            load(density);
            fftw_execute(forward.get());
            multiply(true);
            fftw_execute(inverse.get());
            extract(mesh);
        }

        void solve(Mesh &mesh, std::span<double const> density) override {
            load(density);
            fftw_execute(forward.get());
            multiply();
            fftw_execute(inverse.get());
            // Periodic ghosts copy the completed interior exactly. For
            // isolated fields include each requested ghost as a target.
            if (gridPairs && m == n)
                grid_p3m::addPairs<true>(density, n, 0, mesh.phi.data(), [&](int i, int j) {
                    return work.get() + (std::size_t(i) * n + j) * pitch;
                });
            extract(mesh);
            if (gridPairs && m != n)
                grid_p3m::addPairs<false>(density, n, mesh.layers, work.get(), [&](int i, int j) {
                    return mesh.phi.data() + mesh.cell(i, j, -mesh.layers);
                });
        }
    };

}    // namespace

std::unique_ptr<CellSolver> makeFft(int n, Options const &opts) {
    if (opts.fmm != FmmOptions{})
        throw std::invalid_argument("FFT and P3M gravity do not accept FMM parameters");
    if (opts.method == Method::p3m && opts.dimensions != 3)
        throw std::invalid_argument("P3M gravity requires three dimensions");
#ifdef OCTOII_CUDA
    if (opts.method == Method::p3m && astro_cuda::enabled(volume<3>(n)))
        return std::make_unique<DeviceP3m>(n, opts.order / 2, opts.boundary == Boundary::periodic,
            opts.p3mClouds);
#endif
    if (opts.dimensions == 2)
        return std::make_unique<Fourier<2>>(n, opts);
    return std::make_unique<Fourier<3>>(n, opts);
}

}    // namespace gravity::detail
