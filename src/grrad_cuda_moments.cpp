#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <stdexcept>
#include <vector>

#include "grrad_cuda_moment_data.hpp"
#include "grrad_cuda_moments.hpp"
#include "grrad_cuda_stage.hpp"
#include "grrad_validated.hpp"

namespace grrad::gpu {

struct MomentAccess {
    static Angles const& angles(Transport const& t) {
        return t.angles;
    }
};

namespace {
    moments::Vector vector(Vec const& x) {
        return {{x[0], x[1], x[2]}};
    }

    moments::Metric metric(Frame const& f) {
        moments::Metric out{};
        auto const& a = f.adm;
        out.alpha = a.lapse;
        out.volume = f.volume;
        out.shift = vector(a.shift);
        out.dLapse = vector(a.dLapse);
        std::ranges::copy(a.spatial, out.spatial);
        std::ranges::copy(a.extrinsic, out.curvature);
        for (int i = 0; i < 3; ++i) {
            out.dShift[i] = vector(a.dShift[i]);
            std::ranges::copy(a.dSpatial[i], out.dSpatial[i]);
            Vec unit{};
            unit[i] = 1;
            auto const l = f.lower(unit), inv = f.fromCov(unit);
            for (int j = 0; j < 3; ++j) {
                out.lower[j][i] = l[j];
                out.inverse[j][i] = inv[j];
            }
        }
        return out;
    }

    moments::Medium medium(Material const& m, bool fixedOpacity) {
        double const w = detail::validateStageMaterial(m, fixedOpacity);
        return {vector(m.velocity), w, m.absorption, m.scattering, m.equilibrium};
    }

    void validateLow(std::span<double const> x) {
        if (!(x[0] >= 0 && std::isfinite(x[0]))) {
            throw std::domain_error("Invalid CUDA gray radiation energy");
        }
        if (x.size() == 4) {
            double const f = std::hypot(x[1], x[2], x[3]);
            if (!(std::isfinite(f) && std::isfinite(x[1]) && std::isfinite(x[2]) &&
                    std::isfinite(x[3]) &&
                    f <= x[0] * (1 + 64 * std::numeric_limits<double>::epsilon()))) {
                throw std::domain_error("Noncausal CUDA radiation flux");
            }
        }
    }

    void disjoint(auto... spans) {
        std::array const buffers{std::as_bytes(spans)...};
        std::less<std::byte const*> const less;
        for (std::size_t i = 0; i < buffers.size(); ++i) {
            auto a = buffers[i];
            for (std::size_t j = 0; j < i; ++j) {
                auto b = buffers[j];
                if (!a.empty() && !b.empty() && less(a.data(), b.data() + b.size()) &&
                    less(b.data(), a.data() + a.size())) {
                    throw std::invalid_argument("Overlapping CUDA radiation buffers");
                }
            }
        }
    }
}    // namespace

static void evaluateBatch(ResidentStage *stage, Transport const& transport, std::size_t bands,
    std::span<fo_ccz4::State const> geometry, std::span<double const> input, std::span<double> rhs,
    std::span<double> flux, std::span<Material const> matter, std::span<State> gasGain,
    std::span<Moments> stress, std::span<double> positive, std::span<double> negative,
    bool fixedOpacity) {
    auto const& angles = MomentAccess::angles(transport);
    if (transport.degree() > 8) {
        throw std::invalid_argument("CUDA P_N supports degrees zero through eight");
    }
    auto const nf = transport.fields();
    bool const pn = transport.pn(), spectral = stage ? bands > 1 : !positive.empty() || !negative.empty();
    bool const entropy = !pn && transport.degree() >= 2;
    if (!bands || bands > input.size() / nf || input.size() % (bands * nf) ||
        (!stage && rhs.size() != input.size()) ||
        (!flux.empty() && (flux.size() % 3 || flux.size() / 3 != input.size())) ||
        (!stage && spectral && (positive.size() != input.size() || negative.size() != input.size()))) {
        throw std::invalid_argument("Invalid CUDA radiation batch dimensions");
    }
    std::size_t const width = bands * nf, cells = input.size() / width;
    if ((geometry.size() != 1 && geometry.size() != cells) ||
        (matter.size() > 1 && matter.size() != cells) ||
        (!gasGain.empty() && gasGain.size() != cells) ||
        (!stress.empty() && stress.size() != cells)) {
        throw std::invalid_argument("Invalid CUDA radiation cell array");
    }
    disjoint(input, rhs, flux, positive, negative, gasGain, stress, geometry, matter);
    auto const nq = nf > 4 || spectral ? angles.size() : 0;
    if (nq >= std::size_t(std::numeric_limits<int>::max() - 32)) {
        throw std::length_error("CUDA radiation angular grid too large");
    }
    std::vector<moments::Sample> samples(nq);
    for (std::size_t q = 0; q < nq; ++q) {
        samples[q] = {vector(angles.direction(q)), angles.weight(q)};
    }
    bool const fixed = geometry.size() == 1, uniform = matter.size() <= 1;
    int const totals = (gasGain.empty() ? 0 : 4) + (stress.empty() ? 0 : 13);
    // No per-cell ordinate staging. CUDA reuses the rate buffer for the
    // entropy multipliers. Never split the bands belonging to a cell.
    std::size_t constexpr budget = 8 * 1024 * 1024 / sizeof(double);
    auto const perBand = (2 + (stage || !flux.empty() ? 3 : 0) + (spectral ? 2 : 0)) * nf;
    if (bands > (std::numeric_limits<std::size_t>::max() / sizeof(double) - 128) / perBand) {
        throw std::length_error("CUDA radiation cell too large");
    }
    std::size_t const perCell = bands * perBand + totals +
        (fixed ? 0 : sizeof(moments::Metric) / sizeof(double)) +
        (uniform ? 0 : sizeof(moments::Medium) / sizeof(double));
    std::size_t const capacity = std::min(cells, std::max<std::size_t>(1, budget / perCell));
    if (stage)
        stage->allocate(input.size(), spectral);
    std::vector<moments::Metric> metrics(fixed ? 1 : capacity);
    std::vector<moments::Medium> materials(uniform ? 1 : capacity);
    std::vector<double> local(capacity * width);
    std::vector<double> summed(capacity * totals);
    Frame const first(geometry.front());
    if (fixed)
        metrics[0] = metric(first);
    if (uniform)
        materials[0] = medium(matter.empty() ? Material{} : matter.front(), fixedOpacity);
    for (std::size_t start = 0; start < cells; start += capacity) {
        auto const count = std::min(capacity, cells - start);
        for (std::size_t c = 0; c < count; ++c) {
            Frame const& frame = fixed ? first : Frame(geometry[start + c]);
            if (!fixed)
                metrics[c] = metric(frame);
            if (!uniform)
                materials[c] = medium(matter[start + c], fixedOpacity);
            for (std::size_t b = 0; b < bands; ++b) {
                auto const index = c * bands + b;
                auto x = std::span(local).subspan(index * nf, nf);
                transport.unpack(frame, input.subspan(start * width + index * nf, nf), x);
                if (!pn && !entropy) {
                    validateLow(x);
                }
#ifndef NDEBUG
                else if (pn &&
                    !std::ranges::all_of(x, [](double v) { return std::isfinite(v); })) {
                    throw std::domain_error("Nonfinite CUDA P_N input");
                }
#endif
            }
        }
        std::size_t const offset = start * width;
        auto const dst = [offset](std::span<double> a, std::size_t stride = 1) {
            return a.empty() ? nullptr : a.data() + stride * offset;
        };
        auto const device = stage ? stage->slice(offset) : moments::Output{};
        moments::launch({transport.degree(), int(nf), int(nq), pn, fixed, uniform, !gasGain.empty(),
                            !stress.empty(), count, bands, totals},
            {metrics.data(), materials.data(), samples.data(), local.data()},
            {dst(rhs), dst(flux, 3), dst(positive), dst(negative),
                totals ? summed.data() : nullptr}, stage ? &device : nullptr);
        for (std::size_t c = 0; totals && c < count; ++c) {
            double const* p = summed.data() + c * totals;
            if (!gasGain.empty()) {
                std::copy_n(p, 4, gasGain[start + c].begin());
                p += 4;
            }
            if (!stress.empty()) {
                auto& m = stress[start + c];
                m.energy = *p++;
                std::copy_n(p, 3, m.flux.begin());
                p += 3;
                for (auto& row : m.pressure) {
                    std::copy_n(p, 3, row.begin());
                    p += 3;
                }
            }
        }
    }
}

void evaluate(Transport const& transport, std::size_t bands,
    std::span<fo_ccz4::State const> geometry, std::span<double const> input, std::span<double> rhs,
    std::span<double> flux, std::span<Material const> matter, std::span<State> gasGain,
    std::span<Moments> stress, std::span<double> positive, std::span<double> negative) {
    evaluateBatch(nullptr, transport, bands, geometry, input, rhs, flux, matter, gasGain, stress,
        positive, negative, false);
}

void evaluateStage(ResidentStage &stage, Transport const &transport, std::size_t bands,
    std::span<fo_ccz4::State const> geometry, std::span<double const> input,
    std::span<Material const> matter, std::span<State> gasGain, std::span<Moments> stress,
    bool fixedOpacity) {
    evaluateBatch(&stage, transport, bands, geometry, input, {}, {}, matter, gasGain, stress, {}, {},
        fixedOpacity);
}

}    // namespace grrad::gpu
