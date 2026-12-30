#include <algorithm>
#include <climits>
#include <cmath>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "compton_gas.hpp"
#include "compton_quadrature.hpp"
#include "constants.hpp"
#include "grrad_cuda_exchange.hpp"
#include "grrad_cuda_exchange_data.hpp"
#include "grrad_cuda_kinetics.hpp"
#include "grrad_cuda_ps.hpp"
#include "kompaneets.hpp"
#include "lepton_transport.hpp"

namespace grrad::gpu {
namespace collisions {
namespace {

template <std::size_t n>
void quadrature(RuleNode (&out)[n]) {
    using Rule = dg_detail::Rule<n, Quadrature::gaussLegendre>;
    for (std::size_t i = 0; i < n; ++i) {
        out[i] = {static_cast<double>(Rule::nodes[i]), static_cast<double>(Rule::weights[i])};
    }
}

template <int rank>
Table collisionTable() {
    Table table{};
    quadrature(table.gauss4);
    quadrature(table.gauss6);
    quadrature(table.gauss8);
    quadrature(table.gauss10);
    quadrature(table.gauss12);
    for (int i = 0; i < 6; ++i) {
        table.cosines[i] = std::cos((i + .5) * std::numbers::pi / 6);
    }
    auto const rays = radiation::angular::directions<rank>({}, false);
    for (std::size_t i = 0; i < rays.size() / 2; ++i) {
        auto const &r = rays[2 * i];
        std::copy_n(r.lab.begin(), 3, table.axes[i]);
        table.axes[i][3] = 2 * r.weight;
    }
    return table;
}

void fill(Site &site, auto const &cell) {
    std::copy_n(cell.geometry.begin(), 6, site.metric);
    site.logAlpha = cell.geometry[fo_ccz4::logAlpha];
    site.logPhi = cell.geometry[fo_ccz4::logPhi];
    std::copy_n(cell.gas.begin(), 5, site.gas);
}

void validate(double dt) {
    if (!(dt >= 0 && std::isfinite(dt))) {
        throw std::invalid_argument("GR CUDA exchange requires a finite nonnegative timestep");
    }
}

template <class GasCell>
int gray(std::span<GasCell> cells, std::span<double> packed, Opacity const &op, double dt) {
    validate(dt);
    if (packed.size() % 4 || packed.size() / 4 != cells.size()) {
        throw std::invalid_argument("GR CUDA exchange needs four M1 fields per cell");
    }
    if (!(op.gamma > 1 && op.gamma <= 2 && op.absorption >= 0 && op.scattering >= 0 &&
            op.radiationConstant >= 0 && std::isfinite(op.absorption + op.scattering) &&
            std::isfinite(op.radiationConstant))) {
        throw std::invalid_argument("Invalid GR CUDA exchange material");
    }
    if (cells.empty()) {
        return 0;
    }
    constexpr bool magnetic = std::is_same_v<GasCell, MagneticCell>;
    std::vector<std::conditional_t<magnetic, Magnetized, Gray>> inputs(cells.size());
    std::vector<Result> results(cells.size());
    for (std::size_t i = 0; i < cells.size(); ++i) {
        auto &input = inputs[i];
        fill(input.site, cells[i]);
        std::copy_n(packed.data() + 4 * i, 4, input.radiation);
        if constexpr (magnetic) {
#ifndef NDEBUG
            if (!std::isfinite(cells[i].gas[grmhd::cleaning])) {
                throw std::domain_error("Invalid GRMHD cleaning field");
            }
#endif
            std::copy_n(cells[i].gas.begin() + grmhd::magnetic, 3, input.magnetic);
        }
    }
    solve(inputs.data(), results.data(), cells.size(),
        {op.absorption, op.scattering, op.radiationConstant, op.gamma, dt});
    int iterations = 0;
    for (std::size_t i = 0; i < cells.size(); ++i) {
        int const status = results[i].iterations;
        if (status == -1) {
            throw std::domain_error("Invalid GR CUDA exchange data in cell " + std::to_string(i));
        }
        if (status < 0) {
            throw std::runtime_error("GR CUDA Newton solve failed in cell " + std::to_string(i) +
                " with status " + std::to_string(status));
        }
        iterations = std::max(iterations, status);
    }
    // Download just the new radiation. Apply the same packed increment
    // with opposite signs to the conserved gas fields after all cells pass.
    for (std::size_t i = 0; i < cells.size(); ++i) {
        if (results[i].iterations == 0) {
            continue;
        }
        auto *before = packed.data() + 4 * i;
        auto const &after = results[i].radiation;
        auto &gas = cells[i].gas;
        gas[valencia::tau] += before[0] - after[0];
        for (int j = 0; j < 3; ++j) {
            gas[j] += before[j + 1] - after[j + 1];
        }
        std::copy_n(after, 4, before);
    }
    return iterations;
}

} // namespace

int spectrum(std::span<Cell const> cells, std::span<double> packed, std::span<double> bins,
    std::span<Cell> output, std::span<valencia::Conserved> gasRate,
    std::span<radiation::FrequencyGroup const> frequencies, radiation::PairModel const &model,
    double mu, double gamma, int fields, bool rate, double dt) {
    validate(dt);
    auto const groups = frequencies.size();
    auto const n = cells.size();
    if ((rate ? gasRate.size() : output.size()) != n || !groups ||
        (fields != 4 && fields != 9 && fields != 16 && fields != 25) ||
        (n == 0 ? !packed.empty() || !bins.empty() :
            bins.size() % n || packed.size() % n || packed.size() / n % fields ||
                packed.size() / n / fields != groups)) {
        throw std::invalid_argument("Inconsistent GR CUDA spectral batch dimensions");
    }
    if (!n) {
        return 0;
    }
    std::vector<Site> sites(n);
    std::vector<Local> local(n);
    for (std::size_t i = 0; i < n; ++i) {
        fill(sites[i], cells[i]);
    }
    std::vector<double> bands(packed.begin(), packed.end()), pairs(bins.begin(), bins.end());
    Layout const layout{n, packed.size() / n, bins.size() / n, fields, rate};
    auto const packedBins = layout.abundances;
    auto const counts = packedBins ? model.counts() : 0;
    if (packedBins ? packedBins != model.bins() ||
            (model.leptonTransport && packedBins != counts + model.freeBins() * (fields - 1)) :
            model.positronium || !model.gammas.empty() || model.cutoff != 0) {
        throw std::invalid_argument("Invalid GR CUDA pair layout");
    }
    if (!(mu > 0 && std::isfinite(mu) && gamma > 1 && gamma <= 2)) {
        throw std::invalid_argument("Invalid GR CUDA gas parameters");
    }
    if (n > INT_MAX || groups > INT_MAX || packedBins > INT_MAX ||
        groups * groups > std::size_t(INT_MAX / fields) || counts + groups > 46340 ||
        (counts + 1) * groups > INT_MAX / 38 || packedBins * groups > INT_MAX) {
        throw std::length_error("GR CUDA collision matrix too large");
    }
    if (model.leptonTransport) {
        for (std::size_t i = 0; i < n; ++i) {
            if (!radiation::leptons::admissible(bins.subspan(i * packedBins, packedBins), model)) {
                throw std::domain_error("Invalid GR CUDA lepton moments");
            }
        }
    }
    std::vector<Band> grid;
    static Table const low = collisionTable<3>(), high = collisionTable<4>();
    auto const c = getCodeConstants();
    double lower = 0, width = 0;
    grid.reserve(groups);
    for (auto const &group : frequencies) {
        if (std::isfinite(group.upper)) {
            width = group.upper - lower;
        }
        grid.push_back({lower + width / 2, group.upper, group.absorption});
        lower = group.upper;
    }
    Model physics{};
    physics.n = int(groups);
    physics.m = fields == 25 ? 76 : 52;
    physics.fields = fields;
    physics.bins = int(counts);
    physics.gamma = gamma;
    physics.c = c.c;
    physics.mu = mu;
    physics.amu = c.amu;
    physics.kB = c.kB;
    physics.aR = c.aR;
    physics.rest = radiation::kompaneets::electronTemperature(c);
    physics.b = counts ? radiation::pairMassUnit(mu, c) : 0;
    physics.chi = frequencies.front().scattering;
    physics.rate = rate;
    physics.bands = grid.data();
    physics.gammas = model.gammas.empty() ? nullptr : model.gammas.data();
    physics.table = fields == 25 ? &high : &low;
    physics.freeBins = counts ? int(model.freeBins()) : 0;
    physics.cutoff = model.cutoff;
    physics.alpha = radiation::fineStructure;
    physics.timeUnit = getUnits().code2s() / c.c;
    physics.leptonScattering = model.leptonScattering;
    physics.leptonTransport = model.leptonTransport;
    physics.photoionization = model.photoionization;
    physics.relativisticPositronium = model.relativisticPositronium;
    physics.anisotropicThreePhoton = model.anisotropicThreePhoton;
    physics.inverseThreePhoton = model.inverseThreePhoton;
    physics.anisotropicLeptons = model.anisotropicLeptons;
    physics.cooling = model.cooling;
    if (model.inverseThreePhoton) {
        // Factor out code units in extended range. Apply the exponent only
        // after combining with the zone density on the device.
        long double const me = radiation::electronMass();
        long double const length = c.hbar / (me * c.c);
        physics.quantumMantissa = static_cast<double>(
            std::frexp(length * length * length / me, &physics.quantumExponent));
    }
    std::unique_ptr<PsData> ps;
    if (model.positronium) {
        ps = std::make_unique<PsData>();
        preparePs(*ps, physics);
        physics.ps = ps.get();
    }
    int const iterations = transform(sites.data(), local.data(), bands.data(), pairs.data(),
        layout, dt, physics);
    if (!rate && dt == 0) {
        return 0;
    }
    for (auto const &cell : local) {
        if (!(cell.lapse > 0)) {
            throw std::domain_error("Invalid GR CUDA spectral result");
        }
    }
    for (std::size_t i = 0; i < n; ++i) {
        auto const &q = local[i].gas;
        if (rate) {
            gasRate[i] = {q[0], q[1], q[2], 0, q[3]};
        } else {
            auto &gas = output[i].gas;
            std::copy_n(q, 3, gas.begin());
            gas[valencia::tau] = q[3];
        }
    }
    std::copy(bands.begin(), bands.end(), packed.begin());
    std::copy(pairs.begin(), pairs.end(), bins.begin());
    return iterations;
}

} // namespace collisions

int exchange(std::span<Cell> cells, std::span<double> packed, Opacity const &opacity, double dt) {
    return collisions::gray(cells, packed, opacity, dt);
}

int exchange(std::span<MagneticCell> cells, std::span<double> packed, Opacity const &opacity, double dt) {
    return collisions::gray(cells, packed, opacity, dt);
}

} // namespace grrad::gpu
