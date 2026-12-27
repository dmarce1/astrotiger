// Only model-independent quadrature, lifetimes and bound-state constants
// are host inputs. The finite-momentum projection and reactions run on CUDA.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>

#include "grrad_cuda_kinetics.hpp"
#include "grrad_cuda_ps.hpp"
#include "positronium.hpp"
#include "three_photon.hpp"

namespace grrad::gpu::collisions {
namespace {

namespace ps = radiation::angular::pairs::ps;

// Immutable single-photon Ore-Powell marginal, exactly as in boundStates.
auto const &marginal() {
    static auto const values = [] {
        std::array<double, 128> result{};
        double total = 0;
        radiation::angular::pairs::threePhoton(1., 1.e-6, [&](double x, double weight) {
            double const y = x * (result.size() - 1);
            auto const i = std::min(result.size() - 2, static_cast<std::size_t>(y));
            result[i] += (1 - (y - i)) * weight;
            result[i + 1] += (y - i) * weight;
            total += weight;
        });
        for (double &value : result) {
            value /= total;
        }
        return result;
    }();
    return values;
}

} // namespace

void preparePs(PsData &data, Model const &model) {
    static_assert(ps::alpha == 7.2973525643e-3);
    bool const rel = model.relativisticPositronium;
    int const channels = model.bins - model.freeBins;
    if (channels != 2 && channels != 6 && channels != 12) {
        throw std::invalid_argument("Invalid CUDA positronium level count");
    }
    auto const &values = marginal();
    std::copy(values.begin(), values.end(), data.marginal);
    for (int i = 0; i < 20; ++i) {
        auto const &point = ps::detail::radial()[i];
        data.radial[i][0] = point[0];
        data.radial[i][1] = point[1];
    }
    for (int i = 0; i < channels / 2; ++i) {
        auto const state = ps::channel(2 * i, rel);
        auto &level = data.levels[i];
        level.n = ps::principal(state.level);
        level.l = ps::multiplicity(state.level) / 2;
        level.defect = ps::energyDefect(state);
        level.edge = ps::ionizationEdge(state);
        data.mass[2 * i] = data.mass[2 * i + 1] = 2 - level.defect;
        if (rel) {
            auto const &b = ps::radial::bound(state.level);
            level.nodes = b.nodes;
            level.k = b.k;
            level.radialNorm = b.norm * std::pow(2*b.k, b.lambda+1);
            for (int j = 0; j < 4; ++j) {
                double const c = 2*(j + ps::shift(j)) + 2;
                double const d = ps::shift(b.l) - ps::shift(j);
                level.gamma[j] = std::tgamma(c + d);
            }
            level.residue = b.residue;
            std::copy(b.laguerre.begin(), b.laguerre.end(), level.laguerre);
            level.contact = ps::projection::contactFactor(state.level);
            for (int j = 0; j < 3; ++j) {
                level.cascade[j] = ps::radial::cascade(state.level, static_cast<ps::Level>(j));
            }
        }
    }
    if (!rel) {
        return;
    }
    auto const &coefficients = ps::radial::cotangent;
    std::copy(coefficients.begin(), coefficients.end(), data.cotangent);
    using Rule = dg_detail::Rule<8, Quadrature::gaussLegendre>;
    for (int j = 0; j < 4; ++j) {
        data.shifts[j] = ps::shift(j);
        data.logGamma[j] = std::lgamma(2*(j + data.shifts[j]) + 2);
        double const z = Rule::nodes[j + 4], radial = std::sqrt(1 - z * z);
        for (int i = 0; i < 8; ++i) {
            double const phi = std::numbers::pi * (i + .5) / 8;
            auto &point = data.directions[8 * j + i];
            point[0] = radial * std::cos(phi);
            point[1] = radial * std::sin(phi);
            point[2] = z;
            point[3] = Rule::weights[j + 4] / 8;
        }
    }
}

} // namespace grrad::gpu::collisions
