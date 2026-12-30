#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <limits>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_collectives.hpp"
#include "amr_partition.hpp"
#include "amr_ratio.hpp"
#include "amr_regrid.hpp"
#include "constants.hpp"
#include "fld_owner_geometry.hpp"
#include "fld_owners.hpp"
#include "multigroup.hpp"
#include "options.hpp"

namespace fld {
namespace dist = amr::distributed;

struct GrayOwner::Impl {
    using Exchange = radiation::MultigroupExchange<1>;

    Layout layout;
    int width;
    double length;
    Options options;
    GrayMedium medium;
    double speed = getCodeConstants().c;
    double time = 0;
    std::size_t steps = 0;
    bool pending = false;
    std::vector<detail::OwnerPatch> patches;
    std::vector<double> values, trial;
    std::optional<Exchange> exchange;
    Composite rows;

    Impl(Layout mesh, int width, double length, GrayMedium m, Options options,
        Initial const *initial, std::vector<double> data = {})
      : layout(std::move(mesh)), width(width), length(length), options(options), medium(m),
        values(std::move(data)), rows(layout, width, length, true, options) {
        auto const positive = [](double x) { return x > 0 && std::isfinite(x); };
        if (options.cuda || !positive(m.density) || !positive(m.molecularWeight) ||
            !positive(m.gamma - 1) || !(m.lightRatio >= 1 && std::isfinite(m.lightRatio)) ||
            !(m.absorption >= 0 && m.scattering >= 0 && std::isfinite(m.absorption + m.scattering)))
            throw std::invalid_argument("Invalid stationary gray FLD medium or backend");
        if (m.absorption > 0) {
            std::array const band{radiation::FrequencyGroup{
                std::numeric_limits<double>::infinity(), m.absorption, m.scattering}};
            exchange.emplace(band, radiation::Redistribution::none);
        }
        // Match the composite row packing even when the configured maximum
        // depth is currently empty. No offset table for nonlocal patches.
        auto const owners = dist::partition<3>(layout, getOptions().amr.levels, dist::sites(), false);
        auto const me = dist::rank();
        std::size_t n = 0;
        for (std::size_t p = 0; p < layout.size(); ++p)
            if (owners[p] == me) n += layout[p].box.volume();
        if (initial) values.resize(2 * n);
        if (values.size() != 2 * n) throw std::invalid_argument("Invalid remapped FLD row count");
        if (exchange) trial.resize(values.size());
        std::size_t start = 0;
        for (std::size_t p = 0; p < layout.size(); ++p) {
            if (owners[p] != me) continue;
            auto const &[level, box] = layout[p];
            if (initial) {
                forEach(box, [&](auto const &x) {
                    auto const u = (*initial)(level, x);
                    auto const i = 2 * (start + box.flatten(x));
                    values[i] = u[0];
                    values[i + 1] = u[1];
                });
            }
            start += box.volume();
            patches.push_back({std::uint32_t(start), std::uint16_t(width * amr::refinementPower(level))});
        }
        for (std::size_t i = 0; i < values.size(); i += 2)
            if (!(values[i] >= 0 && std::isfinite(values[i]) && positive(values[i + 1])))
                throw std::invalid_argument("Invalid gray FLD energy");
    }

    // The diffusion solve commits its single band only on convergence.
    // With absorption, use a local candidate until every material solve
    // has succeeded. Empty sites vote before the next Krylov iteration.
    void couple(double dt) {
        std::exception_ptr failure;
        try {
            radiation::MultigroupStep const step(medium.density, medium.molecularWeight,
                medium.gamma, dt, medium.lightRatio);
            for (std::size_t i = 0; i < trial.size(); i += 2) {
                std::array<Exchange::Moments, 1> radiation{{{trial[i], 0., 0., 0.}}};
                Exchange::Gas gas{0., 0., 0., trial[i + 1]};
                exchange->solve(radiation, gas, step);
                double const energy = radiation[0][0];
                if (!(gas[3] > 0 && std::isfinite(gas[3]) && energy >= 0 && std::isfinite(energy)))
                    throw std::runtime_error("Invalid gray FLD source result");
                trial[i] = energy;
                trial[i + 1] = gas[3];
            }
        } catch (...) {
            failure = std::current_exception();
        }
        if (dist::maximum({failure ? 1. : 0., 0., 0., 0.})[0]) {
            if (failure) std::rethrow_exception(failure);
            throw std::runtime_error("Another owner rejected gray FLD exchange");
        }
        values.swap(trial);
    }
};

GrayOwner::GrayOwner(Layout const &layout, int width, double length, GrayMedium medium,
    Initial const &initial, Options options)
  : impl_(std::make_unique<Impl>(layout, width, length, medium, options, &initial)) {}

GrayOwner::GrayOwner(std::unique_ptr<Impl> state) : impl_(std::move(state)) {}
GrayOwner::~GrayOwner() = default;

Layout const &GrayOwner::layout() const { return impl_->layout; }
int GrayOwner::width() const { return impl_->width; }
bool GrayOwner::periodic() const { return impl_->options.boundary == Boundary::periodic; }

GraySetup GrayOwner::setup() const {
    return {impl_->width, impl_->length, impl_->medium, impl_->options};
}

int GrayOwner::untilRegrid() const {
    auto const &a = getOptions().amr;
    if (!a.levels) return std::numeric_limits<int>::max();
    return impl_->pending ? 0 : amr::RegridSchedule(a, 0).until(steps());
}

void GrayOwner::finishRegrid() { impl_->pending = false; }

std::unique_ptr<GrayOwner> GrayOwner::remap(Layout layout, std::vector<double> values) const {
    return restored(setup(), std::move(layout), std::move(values), time(), steps(), false);
}

std::unique_ptr<GrayOwner> GrayOwner::restored(GraySetup const &setup, Layout layout,
    std::vector<double> values, double time, std::size_t steps, bool pending) {
    auto state = std::make_unique<Impl>(std::move(layout), setup.width, setup.length,
        setup.medium, setup.options, nullptr, std::move(values));
    state->time = time;
    state->steps = steps;
    state->pending = pending;
    return std::unique_ptr<GrayOwner>(new GrayOwner(std::move(state)));
}

double GrayOwner::time() const { return impl_->time; }
std::size_t GrayOwner::steps() const { return impl_->steps; }
std::size_t GrayOwner::cells() const { return impl_->values.size() / 2; }
std::span<double const> GrayOwner::values() const { return impl_->values; }

long double GrayOwner::localEnergy() const {
    long double total = 0;
    std::size_t i = 0;
    for (auto const &patch : impl_->patches) {
        auto const end = 2 * std::size_t(patch.endCell);
        long double sum = 0;
        for (; i < end; i += 2)
            sum += impl_->values[i + 1] +
                static_cast<long double>(impl_->medium.lightRatio) * impl_->values[i];
        total += sum * patch.volume(impl_->length);
    }
    return total;
}

GrayBatch GrayOwner::advance(double dt, int steps) {
    // A mismatched interval must fail before anyone enters the first solve.
    bool const fits = steps > 0 && steps <= untilRegrid() &&
        std::size_t(steps) < std::numeric_limits<std::size_t>::max() - this->steps();
    double const step = fits && dt > 0 && std::isfinite(dt) ? dt : 0.;
    auto const vote = dist::maximum({step, -step, double(steps), -double(steps)});
    if (!(vote[0] > 0 && vote[0] == -vote[1] && vote[2] > 0 && vote[2] == -vote[3]))
        throw std::invalid_argument("Invalid or inconsistent gray FLD interval");
    double lastDt;
    return interval(dt, steps, std::numeric_limits<double>::infinity(), lastDt);
}

GrayBatch GrayOwner::interval(double maxDt, int limit, double end, double &lastDt) {
    auto &state = *impl_;
    auto const &m = state.medium;
    std::array const extinction{m.absorption + m.scattering};
    auto const bytes = state.rows.bytes(), packets = state.rows.packets();
    GrayBatch batch;
    auto const &a = getOptions().amr;
    amr::RegridSchedule const schedule(a, 0);
    for (int i = 0; i < limit && state.time < end; ++i) {
        double const remaining = end - state.time;
        double const dt = std::min(remaining, maxDt);
        double const next = dt == remaining ? end : state.time + dt;
        double const travel = state.speed * dt / m.lightRatio;
        if (!(next > state.time && std::isfinite(next)))
            throw std::runtime_error("Gray FLD clock stalled");
        auto &target = state.exchange ? state.trial : state.values;
        if (state.exchange) std::copy(state.values.begin(), state.values.end(), target.begin());
        auto const result = state.rows.advance(target, extinction, travel);
        if (state.exchange) {
            state.couple(dt);
            batch.materialSolves += cells();
        }
        state.time = next;
        lastDt = dt;
        ++state.steps;
        state.pending = a.levels && schedule.due(state.steps);
        batch.updates += cells();
        batch.diffusion.cycles += result.cycles;
        batch.diffusion.relativeResidual = std::max(
            batch.diffusion.relativeResidual, result.relativeResidual);
    }
    batch.haloBytes = state.rows.bytes() - bytes;
    batch.haloPackets = state.rows.packets() - packets;
    return batch;
}

}    // namespace fld
