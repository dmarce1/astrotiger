#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "grrad_spectrum.hpp"

namespace grrad {

double spectralFactor(std::span<radiation::FrequencyGroup const> groups) {
    double lower = 0;
    double bound = 0;
    if (groups.empty() || groups.back().upper != std::numeric_limits<double>::infinity()) {
        throw std::invalid_argument("GR radiation bands must cover [0, infinity)");
    }
    for (std::size_t i = 0; i + 1 < groups.size(); ++i) {
        double const upper = groups[i].upper;
        if (!(upper > lower && std::isfinite(upper))) {
            throw std::invalid_argument("GR radiation band edges must increase strictly");
        }
        // On a ray only one face is outgoing. The open last band's factor
        // is one, also attained by the first interval when it has a neighbor.
        bound = std::max(bound, upper / (upper - lower));
        lower = upper;
    }
    return bound;
}

void redshift(std::span<radiation::FrequencyGroup const> groups, std::span<double const> positive,
    std::span<double const> negative, std::span<double> rate) {
    spectralFactor(groups);
    if (rate.empty() || rate.size() % groups.size() || positive.size() != rate.size() ||
        negative.size() != rate.size()) {
        throw std::invalid_argument("GR radiation needs one angular array per frequency band");
    }
    detail::redshiftValidated(groups, positive, negative, rate);
}

void detail::redshiftValidated(std::span<radiation::FrequencyGroup const> groups,
    std::span<double const> positive, std::span<double const> negative, std::span<double> rate) {
    // Endeve et al., ORNL/TM-2014/571, (A.8)-(A.10). The energy weight gives
    // the gray work term and -d_nu(nu * dln(nu)/dt * I_nu). One numerical
    // flux per internal edge makes the energy-space divergence telescope.
    std::size_t const fields = rate.size() / groups.size();
    double lower = 0;
    for (std::size_t i = 0; i + 1 < groups.size(); ++i) {
        double const edge = groups[i].upper;
        // Flat I_nu in finite bands. In the semi-infinite band use the
        // integrable tail I_nu = I_band * edge / nu^2.
        double const left = edge / (edge - lower);
        double const right = i + 2 == groups.size() ? 1 : edge / (groups[i + 1].upper - edge);
        for (std::size_t j = i * fields; j < (i + 1) * fields; ++j) {
            double const flux = left * positive[j] + right * negative[j + fields];
            rate[j] -= flux;
            rate[j + fields] += flux;
        }
        lower = edge;
    }
}

} // namespace grrad
