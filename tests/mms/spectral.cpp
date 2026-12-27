#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <memory>
#include <new>
#include <numbers>
#include <span>
#include <stdexcept>
#include <type_traits>

#include <fftw3-hpx.h>
#include <hpx/runtime_local/get_num_all_localities.hpp>
#include <hpx/threading_base/threading_base_fwd.hpp>

#include "spectral.hpp"

namespace manufactured {
namespace {

    constexpr double kTau = 2 * std::numbers::pi;

    struct FftSession {
        FftSession() {
            if (!hpx::threads::get_self_ptr() || hpx::get_initial_num_localities() != 1) {
                throw std::runtime_error("MMS differentiation requires one HPX locality");
            }
            if (!fftw_init_threads()) {
                throw std::runtime_error("Cannot initialize HPX FFTW threads");
            }
            fftw_plan_with_nthreads(1);
        }

        ~FftSession() {
            fftw_cleanup_threads();
        }
    };

    using Buffer = std::unique_ptr<fftw_complex[], decltype(&fftw_free)>;
    using Plan =
        std::unique_ptr<std::remove_pointer_t<fftw_hpx_plan>, decltype(&fftw_hpx_destroy_plan)>;

}    // namespace

void differentiate(std::span<double> data, int points) {
    if (points < 2 || data.empty() || data.size() % points != 0) {
        throw std::invalid_argument("Expected rectangular MMS fields and at least two points");
    }
    std::size_t const fields = data.size() / points;
    FftSession const session;
    std::ptrdiff_t ni, startIn, no, startOut;
    auto const capacity =
        fftw_hpx_local_size_1d(points, FFTW_FORWARD, &ni, &startIn, &no, &startOut);
    if (capacity < points || ni != points || no != points || startIn != 0 || startOut != 0) {
        throw std::runtime_error("Unexpected HPX FFTW layout for the MMS grid");
    }
    Buffer const work(fftw_alloc_complex(capacity), fftw_free);
    if (!work) {
        throw std::bad_alloc();
    }
    auto const plan = [&](int sign) {
        auto const p = fftw_hpx_plan_dft_1d(points, work.get(), work.get(), sign, FFTW_ESTIMATE);
        if (!p) {
            throw std::runtime_error("Cannot plan the MMS transform with HPX FFTW");
        }
        return Plan(p, fftw_hpx_destroy_plan);
    };
    auto const forward = plan(FFTW_FORWARD);
    auto const backward = plan(FFTW_BACKWARD);

    // D(f + i g) = Df + i Dg. Reuse one complex line and both plans for all fields.
    for (std::size_t f = 0; f < fields; f += 2) {
        bool const paired = f + 1 < fields;
        for (int j = 0; j < points; ++j) {
            auto const offset = j * fields + f;
            work[j][0] = data[offset];
            work[j][1] = paired ? data[offset + 1] : 0;
            if (!std::isfinite(work[j][0]) || !std::isfinite(work[j][1])) {
                throw std::invalid_argument("Nonfinite MMS Fourier sample");
            }
        }
        if (fftw_hpx_execute(forward.get()) != 0) {
            throw std::runtime_error("Forward MMS transform failed");
        }
        // HPX FFTW is unnormalized. Apply i*2*pi*k/N, setting the mean and
        // the unpaired even-grid Nyquist mode to zero for an odd derivative.
        work[0][0] = work[0][1] = 0;
        if (points % 2 == 0) {
            work[points / 2][0] = work[points / 2][1] = 0;
        }
        double const scale = kTau / points;
        for (int k = 1; k <= (points - 1) / 2; ++k) {
            double const w = k * scale;
            double const positive = work[k][0], negative = work[points - k][0];
            work[k][0] = -w * work[k][1];
            work[k][1] = w * positive;
            work[points - k][0] = w * work[points - k][1];
            work[points - k][1] = -w * negative;
        }
        if (fftw_hpx_execute(backward.get()) != 0) {
            throw std::runtime_error("Inverse MMS transform failed");
        }
        for (int j = 0; j < points; ++j) {
            auto const offset = j * fields + f;
            if (!std::isfinite(work[j][0]) || !std::isfinite(work[j][1])) {
                throw std::runtime_error("Nonfinite MMS Fourier derivative");
            }
            data[offset] = work[j][0];
            if (paired) {
                data[offset + 1] = work[j][1];
            }
        }
    }
}

std::array<std::complex<double>, 27> spectrum(std::array<double, 27> const& samples) {
    FftSession const session;
    std::ptrdiff_t count, start;
    auto const capacity = fftw_hpx_local_size_3d(3, 3, 3, &count, &start);
    if (capacity < 27 || count != 3 || start != 0)
        throw std::runtime_error("Unexpected HPX Fourier layout for 3D MMS");
    Buffer const work(fftw_alloc_complex(capacity), fftw_free);
    if (!work)
        throw std::bad_alloc();
    Plan const plan(fftw_hpx_plan_dft_3d(3, 3, 3, work.get(), work.get(), FFTW_FORWARD,
                        FFTW_ESTIMATE), fftw_hpx_destroy_plan);
    if (!plan)
        throw std::runtime_error("Cannot plan the 3D MMS transform");
    for (int i = 0; i < 27; ++i) {
        work[i][0] = samples[i];
        work[i][1] = 0;
    }
    if (fftw_hpx_execute(plan.get()) != 0)
        throw std::runtime_error("3D MMS transform failed");
    std::array<std::complex<double>, 27> result;
    for (int i = 0; i < 27; ++i)
        result[i] = {work[i][0] / 27, work[i][1] / 27};
    return result;
}

void checkDerivative() {
    // Include the top odd-grid mode, a pure even-grid Nyquist mode, and an
    // unpaired last field to check the stride independently of the transform.
    std::array<double, 16 * 5> samples;
    for (int n : {15, 16}) {
        for (int j = 0; j < n; ++j) {
            double const t = kTau * j / n;
            samples[5 * j] = std::sin(2 * t);
            samples[5 * j + 1] = std::cos(3 * t);
            samples[5 * j + 2] = 2.5;
            samples[5 * j + 3] = n % 2 ? std::sin(7 * t) : (j % 2 ? -1.0 : 1.0);
            samples[5 * j + 4] = 0.5 * std::cos(t) - 0.25 * std::sin(t);
        }
        differentiate(std::span(samples).first(5 * n), n);
        for (int j = 0; j < n; ++j) {
            double const t = kTau * j / n;
            std::array<double, 5> const expected{2 * kTau * std::cos(2 * t),
                -3 * kTau * std::sin(3 * t), 0, n % 2 ? 7 * kTau * std::cos(7 * t) : 0,
                -kTau * (0.5 * std::sin(t) + 0.25 * std::cos(t))};
            for (std::size_t f = 0; f < expected.size(); ++f) {
                if (!(std::abs(samples[5 * j + f] - expected[f]) < 2e-11)) {
                    throw std::runtime_error("HPX FFTW derivative failed analytic mode check");
                }
            }
        }
    }
}

}    // namespace manufactured
