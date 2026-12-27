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

double taper(double radiusSquared) {
    return 0.5 * (1 + std::cos(std::numbers::pi * std::sqrt(radiusSquared)));
}

// Three temporal samples suffice for both filters. FFTW stores only the
// nonnegative frequencies on the last spatial axis.
template <int width>
void noise(std::mt19937_64& random, auto const& consume) {
    constexpr int kShape[]{3, width, width, width};
    std::array<double, 3 * width * width * width> input;
    fftw_complex spectrum[3 * width * width * (width / 2 + 1)];
    fftw_plan const plan = fftw_plan_dft_r2c(4, kShape, input.data(), spectrum, FFTW_ESTIMATE);
    if (!plan) {
        throw std::runtime_error("Cannot create the MMS Fourier transform");
    }
    for (size_t field = 0; field < kMean.size(); ++field) {
        for (double& value : input) {
            value = double(random() >> 11) * 0x1p-52 - 1;
        }
        fftw_execute(plan);
        consume(field, spectrum);
    }
    fftw_destroy_plan(plan);
}

}    // namespace

Profile::Profile(Filter const filter) {
    constexpr int kStride[]{18, 6, 2, 1};
    std::mt19937_64 random(519);
    std::array<double, 9> targetPower{};
    noise<3>(random, [&](size_t field, auto const& spectrum) {
        size_t next = 0;
        double norm = 0;
        auto const retain = [&](int bin, int squaredNorm, bool temporal) {
            Wave& wave = waves_[next++];
            double const weight = taper(squaredNorm / 3.0);
            double const c = weight * spectrum[bin][0], s = -weight * spectrum[bin][1];
            norm += std::hypot(c, s);
            targetPower[field] += c * c + s * s;
            double const w = filter == Filter::original ? weight
                : taper((squaredNorm + 2 * int(temporal)) / 9.0);
            wave.cosine[field] = w * spectrum[bin][0];
            wave.sine[field] = -w * spectrum[bin][1];
        };
        for (int i = 0; i < 4; ++i) {
            retain(kStride[i], 1, i == 0);
        }
        for (int i = 0; i < 4; ++i) {
            for (int j = i + 1; j < 4; ++j) {
                retain(kStride[j] + kStride[i], 2, i == 0);
                retain(kStride[j] + 2 * kStride[i], 2, i == 0);
            }
        }
        double const scale = kAmplitude[field] / norm;
        if (filter == Filter::original) {
            for (auto& wave : waves_) {
                wave.cosine[field] *= scale;
                wave.sine[field] *= scale;
            }
        } else {
            targetPower[field] *= scale * scale;
        }
    });
    if (filter == Filter::original) {
        return;
    }

    // Keep the original random coefficients for shared modes. Draw just the
    // new modes from a larger FFT, matching the variance of the 3^4 FFT.
    double const kNoiseScale = std::sqrt(81.0 / 375.0);
    for (int t = -1; t <= 1; ++t) {
        for (int x = -2; x <= 2; ++x) {
            for (int y = -2; y <= 2; ++y) {
                for (int z = 0; z <= 2; ++z) {
                    int const space = x * x + y * y + z * z;
                    // Keep the conjugate with the last nonzero frequency positive.
                    if (space + t * t > 2 && space + 3 * t * t < 9 &&
                        (z > 0 || (z == 0 && (y > 0 || (y == 0 && x > 0))))) {
                        extra_.push_back({{t, x, y, z}, {}});
                    }
                }
            }
        }
    }
    noise<5>(random, [&](size_t f, auto const& spectrum) {
        for (auto& [k, wave] : extra_) {
            auto const [t, x, y, z] = k;
            int const bin = 75 * ((t + 3) % 3) + 15 * ((x + 5) % 5) + 3 * ((y + 5) % 5) + z;
            double const w = kNoiseScale * taper((3 * t * t + x * x + y * y + z * z) / 9.0);
            wave.cosine[f] = w * spectrum[bin][0];
            wave.sine[f] = -w * spectrum[bin][1];
        }
        // Parseval gives twice the space-time variance as the sum of squared amplitudes.
        double power = 0;
        auto const accumulate = [&](Wave const& wave) {
            power += wave.cosine[f] * wave.cosine[f] + wave.sine[f] * wave.sine[f];
        };
        for (auto const& wave : waves_) {
            accumulate(wave);
        }
        for (auto const& h : extra_) {
            accumulate(h.wave);
        }
        double const scale = std::sqrt(targetPower[f] / power);
        for (auto& wave : waves_) {
            wave.cosine[f] *= scale;
            wave.sine[f] *= scale;
        }
        for (auto& h : extra_) {
            h.wave.cosine[f] *= scale;
            h.wave.sine[f] *= scale;
        }
    });
}

template <bool slopes>
auto Profile::compute(
    std::array<double, 4> const& cosine, std::array<double, 4> const& sine) const {
    Sample sample;
    sample.value = kMean;
    for (int i = 0; i < 4; ++i) {
        auto const& wave = waves_[i];
        for (size_t f = 0; f < kMean.size(); ++f) {
            sample.value[f] += wave.cosine[f] * cosine[i] + wave.sine[f] * sine[i];
            if constexpr (slopes)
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
                if constexpr (slopes) {
                    double const dp = plus.sine[f] * cp - plus.cosine[f] * sp;
                    double const dm = minus.sine[f] * cm - minus.cosine[f] * sm;
                    sample.derivative[i][f] += dp - dm;
                    sample.derivative[j][f] += dp + dm;
                }
            }
        }
    }
    if (!extra_.empty()) {
        // Form both spatial harmonics from the cached fundamental phases.
        std::array<std::array<double, 5>, 4> c, s;
        for (int d = 0; d < 4; ++d) {
            double const a = cosine[d], b = sine[d], c2 = a * a - b * b, s2 = 2 * a * b;
            c[d] = {c2, a, 1, a, c2};
            s[d] = {-s2, -b, 0, b, s2};
        }
        for (auto const& [k, wave] : extra_) {
            double cp = c[0][k[0] + 2], sp = s[0][k[0] + 2];
            for (int d = 1; d < 4; ++d) {
                double const a = c[d][k[d] + 2], b = s[d][k[d] + 2];
                double const nextCos = cp * a - sp * b;
                sp = sp * a + cp * b;
                cp = nextCos;
            }
            for (size_t f = 0; f < kMean.size(); ++f) {
                sample.value[f] += wave.cosine[f] * cp + wave.sine[f] * sp;
                if constexpr (slopes) {
                    double const slope = wave.sine[f] * cp - wave.cosine[f] * sp;
                    for (int d = 0; d < 4; ++d) {
                        sample.derivative[d][f] += k[d] * slope;
                    }
                }
            }
        }
    }
    if constexpr (slopes) {
        for (auto& derivative : sample.derivative)
            for (double& value : derivative)
                value *= kPeriodFactor;
        return sample;
    } else {
        return sample.value;
    }
}

namespace {

struct Phases {
    std::array<double, 4> cosine, sine;

    Phases(std::array<double, 3> const& x, double time) {
        for (int d = 0; d < 4; ++d) {
            double const phase = kPeriodFactor * (d == 0 ? time : x[d - 1]);
            cosine[d] = std::cos(phase);
            sine[d] = std::sin(phase);
        }
    }
};

}    // namespace

Sample Profile::operator()(std::array<double, 3> const& x, double time) const {
    Phases const p(x, time);
    return compute<true>(p.cosine, p.sine);
}

Sample Profile::evaluate(
    std::array<double, 4> const& cosine, std::array<double, 4> const& sine) const {
    return compute<true>(cosine, sine);
}

std::array<double, 9> Profile::valuesAt(std::array<double, 3> const& x, double time) const {
    Phases const p(x, time);
    return compute<false>(p.cosine, p.sine);
}

std::array<double, 9> Profile::values(
    std::array<double, 4> const& cosine, std::array<double, 4> const& sine) const {
    return compute<false>(cosine, sine);
}

}    // namespace mms
