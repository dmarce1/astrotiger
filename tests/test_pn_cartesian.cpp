#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "pn_cartesian.hpp"

namespace {

void near(double value, double reference) {
    if (!(std::abs(value - reference) < 5.e-13 * (1 + std::abs(reference)))) {
        throw std::runtime_error("Incorrect Cartesian P_N result");
    }
}

void rejects(auto action) {
    try {
        action();
    } catch (std::invalid_argument const&) {
        return;
    }
    throw std::runtime_error("Missing Cartesian P_N argument check");
}

void isotropic() {
    radiation::PnCartesian const pn(0);
    std::array<double, 1> f;
    for (int axis = 0; axis < 3; ++axis) {
        f[0] = 1;
        pn.flux(std::array{2.}, f, axis);
        near(f[0], 0.);
    }
    std::array const u{1., 2., 3., 4., 5., 6., 7., 8.};
    std::array<double, 8> out{};
    pn.transport(u, out, {2, 2, 2}, .1, 10., 1.e6, 2.);
    if (out != u) {
        throw std::runtime_error("Cartesian P0 diffused a nonuniform profile");
    }
    rejects([&] { pn.transport(u, out, {2, 2, 2}, .1, -1.); });
}

// Independent evaluation of a beam's moments. At every degree below
// truncation its flux is the beam direction times the moment itself.
void beam(int degree) {
    radiation::PnCartesian const pn(degree);
    std::size_t const fields = (degree + 1) * (degree + 1);
    if (pn.fields() != fields) {
        throw std::runtime_error("Incorrect Cartesian P_N field count");
    }
    std::vector<double> u(fields), f(fields), top(fields), g(fields);
    for (double z : {-.63, .27, .85}) {
        double const phi = 1.23 + z, radius = std::sqrt(1 - z * z);
        std::array const direction{radius * std::cos(phi), radius * std::sin(phi), z};
        for (int l = 0; l <= degree; ++l) {
            int const i = l * (l + 1);
            u[i] = std::sqrt(2 * l + 1) * std::legendre(l, z);
            for (int m = 1; m <= l; ++m) {
                double const scale =
                    std::sqrt(2 * (2 * l + 1) * std::tgamma(l - m + 1) / std::tgamma(l + m + 1));
                double const p = scale * std::assoc_legendre(l, m, z);
                u[i + m] = p * std::cos(m * phi);
                u[i - m] = p * std::sin(m * phi);
            }
        }
        for (int axis = 0; axis < 3; ++axis) {
            pn.flux(u, f, axis);
            near(f[0], direction[axis]);
            if (degree == 1) {
                for (int d = 0; d < 3; ++d) {
                    constexpr int index[] = {3, 1, 2};
                    near(f[index[d]], d == axis ? 1 / std::numbers::sqrt3 : 0.);
                }
            }
            auto const start = std::size_t(degree * degree);
            for (std::size_t i = 0; i < start; ++i) {
                near(f[i], direction[axis] * u[i]);
            }
            // Highest degree is fixed by symmetry and zero diagonal block.
            for (std::size_t i = start; i < fields; ++i) {
                top[i] = 1;
                pn.flux(top, g, axis);
                top[i] = 0;
                double expected = 0;
                for (std::size_t j = 0; j < start; ++j) {
                    expected += g[j] * u[j];
                }
                near(f[i], expected);
                for (std::size_t j = start; j < fields; ++j) {
                    near(g[j], 0.);
                }
            }
        }
    }
}

void periodic(int degree) {
    radiation::PnCartesian const pn(degree);
    std::size_t const fields = pn.fields();
    std::array<std::size_t, 3> const shape{3, 4, 5};
    std::size_t constexpr cells = 60;
    std::vector<double> u(cells * fields), out(u.size()), f(fields), left(fields), right(fields);
    for (std::size_t i = 0; i < u.size(); ++i) {
        u[i] = i % fields ? .01 * std::sin(.7 * i) : 2 + .1 * std::cos(.3 * i);
    }
    // c*dt/R = .1, dx = .5, chi = 5
    pn.transport(u, out, shape, .5, .05, 5., 2., 4.);
    auto expected = u;
    for (std::size_t cell = 0; cell < cells; ++cell) {
        auto const i = cell * fields;
        std::copy_n(u.data() + i, fields, left.data());
        std::size_t stride = 1;
        for (int d = 0; d < 3; ++d) {
            auto const next =
                (cell / stride + 1) % shape[d] ? cell + stride : cell - (shape[d] - 1) * stride;
            auto const j = next * fields;
            std::copy_n(u.data() + j, fields, right.data());
            for (std::size_t k = 0; k < fields; ++k) {
                right[k] += left[k];
            }
            pn.flux(right, f, d);
            for (std::size_t k = 0; k < fields; ++k) {
                double const transfer = .1 * (f[k] + u[i + k] - u[j + k]);
                expected[i + k] -= transfer;
                expected[j + k] += transfer;
            }
            stride *= shape[d];
        }
    }
    double energyChange = 0;
    for (std::size_t i = 0; i < u.size(); ++i) {
        near(out[i], i % fields ? expected[i] / 1.5 : expected[i]);
        if (i % fields == 0) {
            energyChange += out[i] - u[i];
        }
    }
    near(energyChange, 0.);
    std::ranges::fill(u, 0.);
    for (std::size_t i = 0; i < cells; ++i) {
        u[i * fields] = 1;
    }
    pn.transport(u, out, {1, 2, 30}, 1., .4, 1.e6);
    for (std::size_t i = 0; i < u.size(); ++i) {
        near(out[i], u[i]);
    }
}

}    // namespace

int main() {
    isotropic();
    for (int degree : {1, 2, 3, 4, 8}) {
        beam(degree);
        periodic(degree);
    }
    rejects([] { radiation::PnCartesian(-1); });
    radiation::PnCartesian const pn(2);
    std::vector<double> u(18), out(18);
    rejects([&] { pn.transport(u, out, {2, 1, 1}, 1., 1.1); });
    rejects([&] { pn.transport(u, out, {1, 1, 1}, 1., .1); });
    rejects([&] { pn.transport(u, out, {2, 1, 1}, 1., .1, -.1); });
    rejects([&] { pn.transport(u, u, {2, 1, 1}, 1., .1); });
}
