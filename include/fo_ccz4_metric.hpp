#pragma once

#include <array>
#include <cmath>
#include <stdexcept>

#include "fo_ccz4.hpp"

namespace fo_ccz4 {

// The conformal metric can have nonunit determinant inside a predictor.
struct Metric {
    using Matrix = std::array<std::array<double, 3>, 3>;
    Matrix g, inv;
    double det;

    explicit Metric(auto const &u) {
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                g[i][j] = u[metric(i, j)];
            }
        }
        for (int i = 0; i < 3; ++i) {
            int const j = (i + 1) % 3, k = (i + 2) % 3;
            inv[i][i] = g[j][j] * g[k][k] - g[j][k] * g[j][k];
            inv[i][j] = inv[j][i] = g[i][k] * g[j][k] - g[i][j] * g[k][k];
        }
        det = g[0][0] * inv[0][0] + g[0][1] * inv[0][1] + g[0][2] * inv[0][2];
        if (!(g[0][0] > 0 && inv[2][2] > 0 && det > 0 && std::isfinite(det))) {
            throw std::domain_error("FO-CCZ4 needs a positive definite spatial metric");
        }
        double const scale = 1 / det;
        for (auto &row : inv) {
            for (double &v : row) {
                v *= scale;
            }
        }
    }

    double trace(auto const &u, int start) const {
        double result = 0;
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                result += inv[i][j] * u[start + metric(i, j)];
            }
        }
        return result;
    }

    Matrix raiseBoth(State const &u, int start) const {
        Matrix mixed{}, raised{};
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                for (int l = 0; l < 3; ++l) {
                    mixed[i][j] += inv[i][l] * u[start + metric(l, j)];
                }
            }
        }
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                for (int l = 0; l < 3; ++l) {
                    raised[i][j] += mixed[i][l] * inv[l][j];
                }
            }
        }
        return raised;
    }
};

} // namespace fo_ccz4
