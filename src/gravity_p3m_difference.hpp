// Particle-only mesh correction to a joint gas + particle P3M solve.
#pragma once

#include <array>
#include <cmath>
#include <numbers>
#include <span>
#include <vector>

#include "gravity_p3m.hpp"
#include "gravity_p3m_grid.hpp"

namespace gravity::detail::grid_p3m {

class Difference {
    std::vector<double> const cloud;
    std::vector<double> cosine;
    std::array<double, 9> w = shortKernel();

public:
    explicit Difference(int n) : cloud(p3m::cloudFilter(n)), cosine(cloud.size()) {
        for (int i = 0; i <= n / 2; ++i)
            cosine[i] = 2 * std::cos(2 * std::numbers::pi * i / n);
        // Subtract the grid's compact potential, including its self cell.
        for (double &weight : w)
            weight /= -double(n) * n * n;
    }

    // Both FFT layouts have contiguous nonnegative z frequencies. Transform
    // the radius-three stencil analytically, avoiding another slab exchange.
    // Opposite shifts by one contribute x = 2 cos(t), by two X = x² - 2.
    void multiply(auto *row, int i, int j, std::span<double const> grid, double factor) const {
        double const x = cosine[i], y = cosine[j], X = x * x - 2, Y = y * y - 2;
        double const sum = x + y, product = x * y, outer = X + Y, cross = x * Y + y * X;
        double const c0 = w[0] + w[1] * sum + w[2] * product + w[4] * outer + w[5] * cross + w[8] * X * Y;
        double const c1 = w[1] + w[2] * sum + w[3] * product + w[5] * outer + w[6] * cross;
        double const c2 = w[4] + w[5] * sum + w[6] * product + w[8] * outer;
        double const a = factor * cloud[i] * cloud[j], b = factor * grid[i] * grid[j];
        double const xy = double(i) * i + double(j) * j;
        if (xy == 0)
            row[0][0] = row[0][1] = 0.;
        for (int k = xy == 0; k < int(cloud.size()); ++k) {
            double const z = cosine[k];
            double const pairs = (c2 * z + c1) * z + (c0 - 2 * c2);
            double const weight = (a * cloud[k] - b * grid[k]) / (xy + double(k) * k) + pairs;
            row[k][0] *= weight;
            row[k][1] *= weight;
        }
    }
};

}    // namespace gravity::detail::grid_p3m
