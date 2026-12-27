#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "grrad_cuda_exchange.hpp"
#include "grrad_cuda_exchange_data.hpp"

namespace grrad::gpu {
namespace collisions {
namespace {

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
            if (!std::isfinite(cells[i].gas[grmhd::cleaning])) {
                throw std::domain_error("Invalid GRMHD cleaning field");
            }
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
    std::span<Cell> output, std::span<valencia::Conserved> gasRate, std::size_t groups,
    int fields, bool rate, double dt, Reaction reaction, void *context) {
    validate(dt);
    auto const n = cells.size();
    if ((rate ? gasRate.size() : output.size()) != n || fields < 4 || !groups ||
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
    int const iterations = transform(sites.data(), local.data(), bands.data(), pairs.data(),
        layout, dt, reaction, context);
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
