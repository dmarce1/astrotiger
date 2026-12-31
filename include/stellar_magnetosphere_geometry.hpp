// Pointwise coupling for the evolving-geometry verification problem.
// All vectors are Eulerian contravariant coordinate components unless noted.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

#include "fo_ccz4.hpp"
#include "fo_ccz4_metric.hpp"

namespace stellar {

struct Electromagnetic {
    using Vector = std::array<double, 3>;
    using State = fo_ccz4::State;

    fo_ccz4::Metric metric;
    double alpha, phi2, volume, energy;
    Vector electric, magnetic, lowerE{}, lowerB{}, momentum{}, raised{};

    // Conservative Maxwell variables are sqrt(gamma) E^i and sqrt(gamma) B^i.
    Electromagnetic(State const &g, Vector d, Vector b)
      : metric(g)
      , alpha(std::exp(g[fo_ccz4::logAlpha]))
      , phi2(std::exp(2 * g[fo_ccz4::logPhi]))
      , volume(std::sqrt(metric.det / (phi2 * phi2 * phi2))) {
        for (int i = 0; i < 3; ++i) {
            electric[i] = d[i] / volume;
            magnetic[i] = b[i] / volume;
            for (int j = 0; j < 3; ++j) {
                double const factor = metric.g[i][j] / (phi2 * volume);
                lowerE[i] += factor * d[j];
                lowerB[i] += factor * b[j];
            }
        }
        energy = 0.5 * (dot(electric, lowerE) + dot(magnetic, lowerB));
        for (int i = 0; i < 3; ++i) {
            int const j = (i + 1) % 3, k = (i + 2) % 3;
            momentum[i] = volume * (electric[j] * magnetic[k] - electric[k] * magnetic[j]);
            raised[i] = (lowerE[j] * lowerB[k] - lowerE[k] * lowerB[j]) / volume;
        }
    }

    // Paschalidis & Shapiro (2013), Eqs. 56–58. Physical spatial curls
    // of E_i, B_i, WITHOUT lapse or shift. Return Eulerian j^i, not the
    // coordinate transport current alpha j^i - rho beta^i.
    Vector current(State const &g, double rho, Vector curlE, Vector curlB) const {
        double const scale = std::max({std::abs(magnetic[0]), std::abs(magnetic[1]),
            std::abs(magnetic[2])});
        if (scale == 0) {
            return {};
        }
        Vector e, b, el, bl;
        for (int i = 0; i < 3; ++i) {
            e[i] = electric[i] / scale;
            b[i] = magnetic[i] / scale;
            el[i] = lowerE[i] / scale;
            bl[i] = lowerB[i] / scale;
        }
        double const invB2 = 1 / dot(b, bl);
        double const parallel = dot(bl, curlB) - dot(el, curlE) - 2 * scale * curvature(g, e, b);
        Vector result;
        for (int i = 0; i < 3; ++i) {
            int const j = (i + 1) % 3, k = (i + 2) % 3;
            double const drift = (el[j] * bl[k] - el[k] * bl[j]) / volume;
            result[i] = invB2 * (rho * drift + parallel * b[i]);
        }
        return result;
    }

    // Exterior only. GRMHD already includes the EM stress in the interior.
    // The OctoII vacuum K equation retains the Ricci scalar.
    void addSource(State &rate, fo_ccz4::Parameters const &p = {}) const {
        using namespace fo_ccz4;
        double const factor = 8 * std::numbers::pi * alpha;
        rate[K] -= factor * energy;    // trace of spatial Maxwell stress is U
        rate[theta] -= factor * p.e * p.e * energy;
        for (int i = 0; i < 3; ++i) {
            double const connection = -2 * factor * raised[i] / phi2;
            rate[gammaHat + i] += connection;
            if (!p.frozenShift) {
                rate[driver + i] += connection;
            }
            for (int j = i; j < 3; ++j) {
                rate[at(i, j)] += factor * (phi2 * (lowerE[i] * lowerE[j] + lowerB[i] * lowerB[j])
                    - (2. / 3) * metric.g[i][j] * energy);
            }
        }
    }

    // Source of sqrt(gamma) U, excluding boundary flux.
    double geometricWork(State const &g) const {
        double const contraction = energy * g[fo_ccz4::K] -
            curvature(g, electric, electric) - curvature(g, magnetic, magnetic);
        double gradient = 0;
        for (int i = 0; i < 3; ++i) {
            gradient += raised[i] * g[fo_ccz4::A + i];
        }
        return alpha * volume * (contraction - gradient);
    }

private:
    static double dot(Vector const &x, Vector const &y) {
        return x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
    }

    double curvature(State const &g, Vector const &a, Vector const &b) const {
        double result = 0;
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                double const kij = g[fo_ccz4::at(i, j)] + metric.g[i][j] * g[fo_ccz4::K] / 3;
                result += a[i] * b[j] * kij;
            }
        }
        return result / phi2;
    }
};

}    // namespace stellar
