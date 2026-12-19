#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <random>
#include <stdexcept>

#include <fftw3.h>

#include "mms_profile.hpp"

namespace mms {
namespace {

constexpr double kPeriodFactor = 2 * std::numbers::pi;
constexpr std::array<double, 9> kMean{1, 0.20, -0.15, 0.10, 1, 0.14, -0.10, 0.08, 1};
constexpr std::array<double, 9> kAmplitude{0.10, 0.06, 0.06, 0.06, 0.06, 0.065, 0.065, 0.065, 0.10};

double taper(int const squaredNorm) {
    return 0.5 * (1 + std::cos(std::numbers::pi * std::sqrt(squaredNorm / 3.0)));
}

}    // namespace

Profile::Profile() {
    // Three points resolve -1, 0 and +1 on each axis. FFTW's real transform
    // stores only 0 and +1 on the last axis, so retain the conjugate with +1 there.
    constexpr int kShape[]{3, 3, 3, 3};
    constexpr int kStride[]{18, 6, 2, 1};
    std::array<double, 3 * 3 * 3 * 3> input;
    fftw_complex spectrum[3 * 3 * 3 * 2];
    std::mt19937_64 random(519);
    fftw_plan const plan = fftw_plan_dft_r2c(4, kShape, input.data(), spectrum, FFTW_ESTIMATE);
    if (!plan) {
        throw std::runtime_error("Cannot create the MMS Fourier transform");
    }
    for (size_t field = 0; field < kMean.size(); ++field) {
        for (double& value : input) {
            value = double(random() >> 11) * 0x1p-52 - 1;
        }
        fftw_execute(plan);
        size_t next = 0;
        double norm = 0;
        auto const retain = [&](int const bin, double const weight) {
            Wave& wave = waves_[next++];
            wave.cosine[field] = weight * spectrum[bin][0];
            wave.sine[field] = -weight * spectrum[bin][1];
            norm += std::hypot(wave.cosine[field], wave.sine[field]);
        };
        for (int i = 0; i < 4; ++i) {
            retain(kStride[i], taper(1));
        }
        for (int i = 0; i < 4; ++i) {
            for (int j = i + 1; j < 4; ++j) {
                retain(kStride[j] + kStride[i], taper(2));
                retain(kStride[j] + 2 * kStride[i], taper(2));
            }
        }
        // Bounding the sum of the mode amplitudes also absorbs FFT normalization.
        double const scale = kAmplitude[field] / norm;
        for (auto& wave : waves_) {
            wave.cosine[field] *= scale;
            wave.sine[field] *= scale;
        }
    }
    fftw_destroy_plan(plan);
}

Sample Profile::operator()(std::array<double, 3> const& x, double const time) const {
    std::array<double, 4> cosine, sine;
    for (int d = 0; d < 4; ++d) {
        double const phase = kPeriodFactor * (d == 0 ? time : x[d - 1]);
        cosine[d] = std::cos(phase);
        sine[d] = std::sin(phase);
    }
    return evaluate(cosine, sine);
}

Sample Profile::evaluate(
    std::array<double, 4> const& cosine, std::array<double, 4> const& sine) const {
    Sample sample;
    sample.value = kMean;
    for (int i = 0; i < 4; ++i) {
        auto const& wave = waves_[i];
        for (size_t f = 0; f < kMean.size(); ++f) {
            sample.value[f] += wave.cosine[f] * cosine[i] + wave.sine[f] * sine[i];
            sample.derivative[i][f] = wave.sine[f] * cosine[i] - wave.cosine[f] * sine[i];
        }
    }
    size_t next = 4;
    for (int i = 0; i < 4; ++i) {
        for (int j = i + 1; j < 4; ++j) {
            // The two phases are phi_j + phi_i and phi_j - phi_i.
            auto const& plus = waves_[next++];
            auto const& minus = waves_[next++];
            double const cc = cosine[j] * cosine[i], ss = sine[j] * sine[i];
            double const sc = sine[j] * cosine[i], cs = cosine[j] * sine[i];
            double const cp = cc - ss, cm = cc + ss, sp = sc + cs, sm = sc - cs;
            for (size_t f = 0; f < kMean.size(); ++f) {
                sample.value[f] += plus.cosine[f] * cp + plus.sine[f] * sp +
                    minus.cosine[f] * cm + minus.sine[f] * sm;
                double const dp = plus.sine[f] * cp - plus.cosine[f] * sp;
                double const dm = minus.sine[f] * cm - minus.cosine[f] * sm;
                sample.derivative[i][f] += dp - dm;
                sample.derivative[j][f] += dp + dm;
            }
        }
    }
    for (auto& derivative : sample.derivative) {
        for (double& value : derivative) {
            value *= kPeriodFactor;
        }
    }
    return sample;
}

}    // namespace mms
