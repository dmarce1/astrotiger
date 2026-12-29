// Shared local FFTW storage and wave numbers for the scalar and SVT solvers.
#pragma once

#include <algorithm>
#include <array>
#include <complex>
#include <cstddef>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <fftw3.h>

#include "linear_gr_poisson.hpp"

namespace linear_gr::poisson::detail {


struct Fourier::Impl {
    using Complex = std::complex<double>;
    using Plan = std::unique_ptr<fftw_plan_s, decltype(&fftw_destroy_plan)>;
    int dim, width;
    double unit;
    std::vector<double> real;
    std::vector<Complex> tmp;
    std::array<std::vector<Complex>, 3> modes;
    Plan forward{nullptr, fftw_destroy_plan}, inverse{nullptr, fftw_destroy_plan};

    Impl(int d, int n, double length)
      : dim(d), width(n), unit(2 * std::numbers::pi / length) {
        std::size_t count = 1;
        for (int i = 0; i < d; ++i) {
            if (count > tmp.max_size() / n) {
                throw std::length_error("Poisson mesh too large");
            }
            count *= n;
        }
        real.resize(count);
        tmp.resize(count / n * (n / 2 + 1));
        for (auto &field : modes) {
            field.resize(tmp.size());
        }
        int const sizes[] = {n, n, n};
        auto *packed = reinterpret_cast<fftw_complex *>(tmp.data());
        forward.reset(fftw_plan_dft_r2c(d, sizes, real.data(), packed, FFTW_ESTIMATE));
        inverse.reset(fftw_plan_dft_c2r(d, sizes, packed, real.data(), FFTW_ESTIMATE));
        if (!forward || !inverse) {
            throw std::runtime_error("Cannot plan periodic scalar gravity transforms");
        }
    }

    // R2C packs the last dimension. Odd derivatives of an even-grid
    // Nyquist mode vanish, but the Laplacian and pure second derivatives
    // retain its squared wavenumber.
    void frequencies(auto &&visit) const {
        for (std::size_t s = 1; s < tmp.size(); ++s) {
            std::array<double, 3> k{};
            double k2 = 0;
            auto q = s;
            for (int d = dim - 1; d >= 0; --d) {
                int const stride = d == dim - 1 ? width / 2 + 1 : width;
                int const j = q % stride;
                q /= stride;
                k[d] = unit * (j > width / 2 ? j - width : j);
                k2 += k[d] * k[d];
            }
            visit(s, k, k2);
        }
    }

    double odd(double k) const {
        return width % 2 == 0 && k == unit * (width / 2) ? 0. : k;
    }

    void transform() {
        fftw_execute(forward.get());
        tmp[0] = 0;
    }
};

} // namespace linear_gr::poisson::detail
