#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "nodal_gravity.hpp"

namespace {

TEST(NodalGravity, CornerMassAndCoincidentTraces) {
    // An LGL corner has relative volume (1/6)^3 and is midway between
    // eight cell centers. Check both a padded and an unpadded domain.
    for (int side : {4, 6}) {
        int const n = side == 4 ? 8 : 16;
        nodal::IsolatedGravity field(side, 2 * side, 1.);
        gravity::Solver direct(
            n, n, {.boundary = gravity::Boundary::james, .order = 4, .symmetricCycles = 24});
        std::vector<double> density(n * n * n);
        int const left = n / 2 - 1;
        for (int i : {left, left + 1})
            for (int j : {left, left + 1})
                for (int k : {left, left + 1})
                    density[(i * n + j) * n + k] = 1.;
        direct.solve(density);
        double expected = 0;
        for (int i : {left, left + 1})
            for (int j : {left, left + 1})
                for (int k : {left, left + 1})
                    expected += direct.potential(i, j, k) / 8;

        auto const trace = [side](int x, int y, int z) {
            int const center = side / 2;
            int const elem = ((center - x) * side + center - y) * side + center - z;
            return std::size_t(64 * elem + 3 * (16 * x + 4 * y + z));
        };
        auto const rho = [&](std::size_t i) { return i == trace(0, 0, 0) ? 1728. : 0.; };
        std::vector<double> phi(side * side * side * 64);
        std::vector<std::array<double, 3>> g(phi.size());
        field.solve(rho, phi, g);
        EXPECT_NEAR(phi[trace(0, 0, 0)], expected, 1.e-12);
        for (int x : {0, 1})
            for (int y : {0, 1})
                for (int z : {0, 1}) {
                    EXPECT_EQ(phi[trace(x, y, z)], phi[trace(0, 0, 0)]);
                    EXPECT_EQ(g[trace(x, y, z)], g[trace(0, 0, 0)]);
                }
    }
}

void checkReciprocity(int side, int degree, bool independent = false) {
    using Line = DgNodal<double, 1, 4, Quadrature::gaussLobatto>;
    nodal::IsolatedGravity field(side, 1., 1., 24, true,
        {.degree = degree, .james = degree > 0, .independent = independent});
    ASSERT_TRUE(field.reciprocal());
    std::vector<double> a(64 * side * side * side), b(a.size());
    auto const left = [](std::size_t i) { return i % 13 == 0 ? 2. : 0.; };
    auto const right = [](std::size_t i) { return i % 71 == 0 ? 0. : 1. / (1 + i % 19); };
    field.solve(left, a);
    field.solve(right, b);
    long double ab = 0, ba = 0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        double const w =
            Line::weights[i / 16 % 4] * Line::weights[i / 4 % 4] * Line::weights[i % 4];
        ab += w * left(i) * b[i];
        ba += w * right(i) * a[i];
    }
    EXPECT_LT(ab, 0.);
    EXPECT_LT(std::abs(ab - ba), 1.e-14 * std::abs(ab));
    EXPECT_THROW(field.solve(left, {}), std::invalid_argument);
}

TEST(NodalGravity, WeightedReciprocity) {
    checkReciprocity(4, 0);
}

TEST(NodalGravity, HermiteWeightedReciprocity) {
    for (int degree : {1, 2, 3})
        for (int side : {2, 4, 6, 8})
            checkReciprocity(side, degree);
}

// A reciprocal field shared by two traces must also be insensitive
// to which trace supplied a given mass. Exercise a corner and a face
// whose two elements have different stencil origins.
TEST(NodalGravity, ReciprocalHermiteCoincidentTraces) {
    for (int degree : {1, 2, 3}) {
        constexpr int side = 8;
        nodal::IsolatedGravity field(side, 3., 1., 24, true, {.degree = degree, .james = true});
        ASSERT_TRUE(field.reciprocal());
        std::vector<double> phi(64 * side * side * side), other(phi.size());
        std::vector<std::array<double, 3>> force(phi.size());
        auto const compare = [&](std::size_t a, std::size_t b) {
            field.solve([&](std::size_t i) { return i == a ? 1. : 0.; }, phi, force);
            EXPECT_EQ(phi[a], phi[b]);
            EXPECT_EQ(force[a], force[b]);
            field.solve([&](std::size_t i) { return i == b ? 1. : 0.; }, other);
            EXPECT_EQ(phi, other);
        };
        constexpr int base = 64 * ((3 * side + 3) * side + 3);
        compare(base + 63, base + 64 * (side * side + side + 1));
        compare(base + 16 * 3 + 4 + 2, base + 64 * side * side + 4 + 2);
    }
}

TEST(NodalGravity, IndependentJamesExchange) {
    // Nine DG elements pad to 32 gravity centers, exercising the full odd filters.
    for (int degree : {1, 2, 3})
        for (int side : {3, 4, 9}) {
            SCOPED_TRACE(::testing::Message() << "degree=" << degree << " side=" << side);
            checkReciprocity(side, degree, true);
        }
}

TEST(NodalGravity, IndependentJamesSharedFace) {
    // The padded 16-cell grid gives the two elements distinct stencil origins.
    // Select different interior LGL coordinates in the tangential directions.
    constexpr int side = 5;
    constexpr int base = 64 * ((1 * side + 2) * side + 3);
    constexpr int left = base + 3 * 16 + 4 + 2, right = base + 64 * side * side + 4 + 2;
    std::vector<double> phi(64 * side * side * side), other(phi.size());
    std::vector<std::array<double, 3>> g(phi.size());
    for (int degree : {1, 2, 3}) {
        SCOPED_TRACE(degree);
        nodal::IsolatedGravity field(
            side, 3., 1., 24, true, {.degree = degree, .james = true, .independent = true});
        field.solve([](std::size_t i) { return i == left ? 1. : 0.; }, phi, g);
        EXPECT_EQ(phi[left], phi[right]);
        EXPECT_EQ(g[left], g[right]);
        field.solve([](std::size_t i) { return i == right ? 1. : 0.; }, other);
        EXPECT_EQ(phi, other);
    }
}

TEST(NodalGravity, IndependentJamesHighFrequencyBinding) {
    using Line = DgNodal<double, 1, 4, Quadrature::gaussLobatto>;
    constexpr int side = 4;
    std::vector<double> phi(64 * side * side * side);
    for (int degree : {1, 2, 3}) {
        nodal::IsolatedGravity field(
            side, 1., 1., 24, true, {.degree = degree, .james = true, .independent = true});
        // Alternate along one axis and then all three. Each signed perturbation
        // has zero LGL mean and equal values on coincident endpoint traces.
        for (bool diagonal : {false, true}) {
            auto const rho = [=](int i) {
                int const e = i / 64, q = i % 64;
                int phase = 3 * (e / (side * side)) + q / 16;
                if (diagonal)
                    phase += 3 * (e / side % side + e % side) + q / 4 % 4 + q % 4;
                return phase % 2 ? -1. : 1.;
            };
            field.solve(rho, phi);
            long double energy = 0;
            for (std::size_t i = 0; i < phi.size(); ++i) {
                auto const &w = Line::weights;
                energy += w[i / 16 % 4] * w[i / 4 % 4] * w[i % 4] * rho(i) * phi[i];
            }
            EXPECT_TRUE(std::isfinite(energy) && energy < 0)
                << "degree=" << degree << " diagonal=" << diagonal << " energy=" << energy;
        }
    }
}

TEST(NodalGravity, IndependentJamesInvalidOptions) {
    auto const construct = [](nodal::HermiteOptions options) {
        nodal::IsolatedGravity field(3, 1., 1., 24, true, options);
    };
    EXPECT_THROW(construct({.degree = 1, .independent = true}), std::invalid_argument);
    EXPECT_THROW(
        construct({.degree = 0, .james = true, .independent = true}), std::invalid_argument);
    EXPECT_THROW(
        construct({.degree = 4, .james = true, .independent = true}), std::invalid_argument);
    EXPECT_THROW(construct({.degree = 1, .finiteVolume = true, .james = true, .independent = true}),
        std::invalid_argument);
}

TEST(NodalGravity, ReciprocalHermitePolynomialTransfer) {
    using Line = DgNodal<double, 1, 4, Quadrature::gaussLobatto>;
    constexpr int n = 32;
    constexpr double h = .375;
    for (int degree : {1, 2, 3})
        for (int p = 0; p <= 3; ++p) {
            std::array<double, n> deposit{};
            for (int base = 0; base < n; base += 2) {
                nodal::detail::HermiteTransfer const op(n, base, h, degree);
                for (int q = 0; q < 4; ++q) {
                    double const u = base + 1 + Line::nodes[q] - n / 2;
                    double value = 0, gradient = 0;
                    for (int k = 0; k < op.count; ++k) {
                        double const t = op.first + k + .5 - n / 2;
                        value += op.value[q][k] * std::pow(t, p);
                        gradient += op.slope[q][k] * std::pow(t, p);
                        deposit[op.first + k] += op.value[q][k] * Line::weights[q] * std::pow(u, p);
                    }
                    EXPECT_NEAR(value, std::pow(u, p), 1e-11);
                    EXPECT_NEAR(gradient, p ? p * std::pow(u, p - 1) / h : 0., 5e-11);
                }
            }
            // Check both phases of the repeating LGL mesh for constant and
            // linear mass moments in the bulk, away from boundary closures.
            if (p <= 1)
                for (int i = 8; i < n - 8; ++i)
                    EXPECT_NEAR(deposit[i], std::pow(i + .5 - n / 2, p), 1e-13) << degree;
        }
}

// The two centers see mirrored LGL offsets. Check the deposited Taylor
// coefficients before applying the inverse or adding different channels.
using PhaseMoments = std::array<std::array<long double, 8>, 2>;
PhaseMoments phaseMoments(int degree, int j, int mixed = 0) {
    using Line = DgNodal<double, 1, 4, Quadrature::gaussLobatto>;
    using Transfer = nodal::detail::HermiteTransfer;
    constexpr int n = 64;
    PhaseMoments coeff{};
    for (int base = 0; base < n; base += 2) {
        Transfer const b(n, base, .375, degree, j, mixed);
        for (int phase = 0; phase < 2; ++phase) {
            int const i = n / 2 + phase;
            if (i < b.first || i >= b.first + b.count)
                continue;
            for (int q = 0; q < 4; ++q) {
                long double const x = base + .5L + Line::nodes[q] - i;
                long double t = Line::weights[q] * b.value[q][i - b.first];
                for (int k = 0; k < 8; ++k) {
                    coeff[phase][k] += t;
                    t *= x / (k + 1);
                }
            }
        }
    }
    return coeff;
}

TEST(NodalGravity, IndependentJamesBothPhases) {
    using Transfer = nodal::detail::HermiteTransfer;
    for (int degree : {1, 2, 3}) {
        for (int j = 0; j <= degree; ++j) {
            SCOPED_TRACE(::testing::Message() << "degree=" << degree << " channel=" << j);
            auto const coeff = phaseMoments(degree, j);
            for (int k = 0; k <= 5; ++k) {
                EXPECT_NEAR(coeff[0][k], coeff[1][k], 1.e-12) << k;
                if (k < j || (j + k) % 2)
                    EXPECT_NEAR(coeff[0][k], 0., 1.e-12) << k;
            }
            // Check the independently derived leading density scale.
            constexpr double scale2[3][4] = {{1, 1. / 40}, {1, 23. / 800, 103. / 192000 + 1. / 640},
                {1, 149. / 4800, 9061. / 11520000 + 43. / 19200,
                    431. / 643680000 + 21. / 2980 / 4 * 149. / 4800}};
            EXPECT_NEAR(coeff[0][j], std::sqrt(scale2[degree - 1][j]), 1.e-13);
            // The new cross terms vanish through these upper powers.
            // Apply its actual return stencil to the smooth (phase mean)
            // part of the deposit, including powers six and seven.
            if (j < 2)
                continue;
            auto const m = degree == 2 ? Transfer::projection<2>(j) : Transfer::projection<3>(j);
            auto const row = Transfer::filter(6, j, m.quadratic, m.quartic, false, degree);
            for (int p = j; p <= j + 4; p += 2) {
                long double sum = 0;
                for (int i = -6; i <= 6; ++i) {
                    long double w = row[6 + i] * .5L;
                    for (int k = p; k >= 0; --k) {
                        sum += w * (coeff[0][k] + coeff[1][k]);
                        w *= static_cast<long double>(i) / (p - k + 1);
                    }
                }
                EXPECT_NEAR(sum * std::sqrt(m.gain), p == j ? 1. : 0., 1.e-11) << p;
            }
        }
    }
}

TEST(NodalGravity, IndependentJamesMixedTransfers) {
    using nodal::detail::transferIndex;
    using Transfer = nodal::detail::HermiteTransfer;
    // Exercise the actual table construction, including the compact bypass.
    auto const full = nodal::detail::makeTransfers(16, 32, 1., 3, true);
    auto const compact = nodal::detail::makeTransfers(8, 16, 1., 3, true);
    ASSERT_EQ(full.count, 4);
    ASSERT_EQ(full.rows.size(), 6 * 16);
    ASSERT_EQ(compact.rows.size(), 4 * 8);
    for (int mixed : {0, 1, 2}) {
        Transfer const expected(32, 16, 1., 3, 1, mixed);
        auto const &actual = full(1, mixed, 0)[8];
        EXPECT_EQ(actual.value, expected.value);
        EXPECT_EQ(actual.slope, expected.slope);
        EXPECT_EQ(compact(1, mixed, 0).data(), compact(1, 0, 0).data());
    }
    std::array<PhaseMoments, 6> coeff{};
    for (int j = 0; j < 4; ++j)
        coeff[j] = phaseMoments(3, j);
    for (int mixed : {1, 2}) {
        SCOPED_TRACE(mixed);
        auto &m = coeff[3 + mixed];
        m = phaseMoments(3, 1, mixed);
        for (int phase : {0, 1})
            for (int k = 0; k <= 5; ++k)
                EXPECT_NEAR(m[phase][k], coeff[1][phase][k], 1.e-12) << phase << " " << k;
        Transfer const b(64, 32, .375, 3, 1, mixed);
        for (int i = 0; i < mixed; ++i) {
            Transfer const other(64, 32, .375, 3, 1, i);
            EXPECT_NE(b.value, other.value);
            EXPECT_NE(b.slope, other.slope);
        }
    }
    // For density varying only along x the two constant transverse factors
    // must annihilate every mixed source, leaving the axial table unchanged.
    for (int a = 0; a < 4; ++a)
        for (int b = 0; b < 4; ++b)
            for (int c = 0; c < 4; ++c) {
                SCOPED_TRACE(::testing::Message() << a << " " << b << " " << c);
                int const expected = a != 1 || !(b || c) ? a : (b == 1 || c == 1 ? 4 : 5);
                EXPECT_EQ(transferIndex(a, b, c, false), a);
                EXPECT_EQ(transferIndex(a, b, c, true), expected);
                int const y = transferIndex(b, a, c, true), z = transferIndex(c, a, b, true);
                ASSERT_LT(unsigned(y), coeff.size());
                ASSERT_LT(unsigned(z), coeff.size());
                for (int p : {0, 1})
                    for (int q : {0, 1})
                        EXPECT_NEAR(coeff[y][p][0] * coeff[z][q][0], b || c ? 0. : 1., 1.e-12);
            }
}

// A unit upper Hermite basis isolates each added return stencil. Its
// smooth moments through power six (H2) or seven (H3) must vanish.
TEST(NodalGravity, IndependentJamesUpperCoupling) {
    using Transfer = nodal::detail::HermiteTransfer;
    auto const check = []<int N>(int mixed) {
        SCOPED_TRACE(mixed);
        for (int upper = 2; upper <= N; ++upper) {
            typename gravity::Hermite<N>::Row w{};
            w[upper] = 1;
            Transfer::Filter row{};
            Transfer::addFirst<N>(row.data() + 6, w, 0, mixed);
            std::array<long double, 8> moment{};
            for (int i = -6; i <= 6; ++i) {
                long double term = row[i + 6];
                for (int k = 0; k <= upper + 4; ++k) {
                    moment[k] += term;
                    term *= static_cast<long double>(i) / (k + 1);
                }
            }
            for (int k = 0; k <= upper + 4; ++k)
                EXPECT_NEAR(moment[k], 0., 2.e-12) << N << " " << upper << " " << k;
        }
    };
    check.operator()<2>(0);
    for (int mixed : {0, 1, 2})
        check.operator()<3>(mixed);
}

// Run the paired transfers with the identity in place of the grid solve.
// Each derivative must annihilate lower powers on both center phases. The
// complete round trip must recover the polynomial and its physical gradient.
TEST(NodalGravity, IndependentJamesMoments) {
    using Line = DgNodal<double, 1, 4, Quadrature::gaussLobatto>;
    using Transfer = nodal::detail::HermiteTransfer;
    constexpr int n = 64;
    constexpr double h = .375;
    for (int degree : {1, 2, 3}) {
        for (int p = 0; p <= 5; ++p) {
            SCOPED_TRACE(::testing::Message() << "degree=" << degree << " power=" << p);
            std::array<double, 4> value{}, slope{};
            for (int j = 0; j <= degree; ++j) {
                std::array<double, n> source{};
                for (int base = 0; base < n; base += 2) {
                    Transfer const b(n, base, h, degree, j);
                    for (int q = 0; q < 4; ++q) {
                        double const u = base + Line::nodes[q] - n / 2;
                        for (int k = 0; k < b.count; ++k)
                            source[b.first + k] +=
                                b.value[q][k] * Line::weights[q] * std::pow(u, p);
                    }
                }
                if (j > p)
                    for (int i = n / 2 - 2; i < n / 2 + 2; ++i)
                        EXPECT_NEAR(source[i], 0., 1.e-13) << j;
                Transfer const b(n, n / 2, h, degree, j);
                for (int q = 0; q < 4; ++q)
                    for (int k = 0; k < b.count; ++k) {
                        value[q] += b.value[q][k] * source[b.first + k];
                        slope[q] += b.slope[q][k] * source[b.first + k];
                    }
            }
            for (int q = 0; q < 4; ++q) {
                double const u = Line::nodes[q];
                double v = std::pow(u, p);
                double g = p ? p * std::pow(u, p - 1) / h : 0.;
                if (degree == 1 && p > 3) {
                    // For quartics and quintics a cubic is exact only at
                    // the knots. Use the analytical Hermite remainder.
                    double const center = q == 0 ? -1. : q == 3 ? 1. : 0.;
                    double const t = u - center;
                    double const root = t * t - .25;
                    double const factor = p == 4 ? 1. : u + 4 * center;
                    v -= root * root * factor;
                    g -= (4 * t * root * factor + (p == 5 ? root * root : 0.)) / h;
                }
                EXPECT_NEAR(value[q], v, p <= 3 ? 1.e-12 : 2.e-10);
                EXPECT_NEAR(slope[q], g, p <= 3 ? 2.e-11 : 1.e-9);
            }
        }
    }
}

// One DG element contains two gravity centers. A plane wave scatters into
// the incident mode and its pi-shifted alias. Apply the fourth-order inverse
// to both modes and check the returned force, including the coincident traces.
TEST(NodalGravity, IndependentJamesOddResponse) {
    using Line = DgNodal<double, 1, 4, Quadrature::gaussLobatto>;
    using Complex = std::complex<double>;
    constexpr int base = 32;
    constexpr int samples = 240;
    constexpr double peakLimit[] = {.537, .532, .435};
    constexpr double rmsLimit[] = {.167, .166, .114};
    for (int degree : {1, 2, 3}) {
        SCOPED_TRACE(degree);
        double peak = 0, sum = 0;
        for (int n = 1; n <= samples; ++n) {
            double const k = std::numbers::pi * n / (2 * samples);
            std::array<Complex, 4> rho{}, g{};
            for (int q = 0; q < 4; ++q)
                rho[q] = std::polar(1., k * (1 + Line::nodes[q]));
            for (int j = 0; j <= degree; ++j) {
                nodal::detail::HermiteTransfer const b(64, base, 1., degree, j);
                for (double w : {k, k + std::numbers::pi}) {
                    double const s = std::sin(.5 * w);
                    double const symbol = -4 * s * s * (1 + s * s / 3);
                    Complex source{};
                    std::array<Complex, 4> slope{};
                    for (int i = 0; i < b.count; ++i) {
                        auto const z = std::polar(1., w * (b.first + i - base + .5));
                        for (int q = 0; q < 4; ++q) {
                            source += .5 * Line::weights[q] * b.value[q][i] * rho[q] * std::conj(z);
                            slope[q] += b.slope[q][i] * z;
                        }
                    }
                    for (int q = 0; q < 4; ++q)
                        g[q] -= slope[q] * source / symbol;
                }
            }
            for (int q = 0; q < 4; ++q) {
                double const error = std::abs(k * g[q] - Complex(0, 1) * rho[q]);
                sum += error * error;
                peak = std::max(peak, error);
                if (degree == 3 && 2 * samples % n == 0) {
                    int const elements = 2 * samples / n;
                    constexpr double limit[] = {.039, .003, .0015};
                    if (elements >= 3 && elements <= 5)
                        EXPECT_LT(error, limit[elements - 3])
                            << elements << " elements per wavelength, node " << q;
                }
            }
        }
        EXPECT_LT(peak, peakLimit[degree - 1]);
        EXPECT_LT(std::sqrt(sum / (4 * samples)), rmsLimit[degree - 1]);
    }
}

// Compact smooth sphere with 4 pi G = 1 and rho = max(1-r^2,0)^4.
// Compare at all LGL nodes, including coincident traces and box corners.
std::array<double, 2> sphereErrors(int side, nodal::HermiteOptions hermite) {
    using Line = DgNodal<double, 1, 4, Quadrature::gaussLobatto>;
    using Vector = std::array<double, 3>;
    constexpr double length = 3;
    nodal::IsolatedGravity field(side, length, 1 / (4 * std::numbers::pi), 24, true, hermite);
    std::vector<double> phi(64 * side * side * side);
    std::vector<Vector> g(phi.size());
    auto const position = [=](std::size_t i) {
        int cell = i / 64, q = i % 64;
        Vector x;
        for (int d = 2; d >= 0; --d, cell /= side, q /= 4)
            x[d] = length / side * (cell % side - side / 2 + .5 * (1 + Line::nodes[q % 4]));
        return x;
    };
    auto const radius = [](Vector const &x) { return std::hypot(x[0], x[1], x[2]); };
    auto const density = [&](std::size_t i) {
        double const r = radius(position(i));
        return std::pow(std::max(0., 1 - r * r), 4);
    };
    field.solve(density, phi, g);
    std::array<double, 2> error{};
    for (std::size_t i = 0; i < phi.size(); ++i) {
        auto const x = position(i);
        double const r = radius(x), t = std::min(1., r * r);
        double const core = 1. / 3 + t * (-4. / 5 + t * (6. / 7 + t * (-4. / 9 + t / 11)));
        double const radial = r <= 1 ? core : core / (r * r * r);
        double const potential = -r * r * radial - std::pow(1 - t, 5) / 10;
        if (!std::isfinite(phi[i]) || !std::isfinite(g[i][0]) || !std::isfinite(g[i][1]) ||
            !std::isfinite(g[i][2]))
            throw std::runtime_error("Nonfinite sphere solution");
        error[0] = std::max(error[0], std::abs(phi[i] - potential));
        for (int d = 0; d < 3; ++d)
            error[1] = std::max(error[1], std::abs(g[i][d] + radial * x[d]));
    }
    return error;
}

TEST(NodalGravity, HermiteSphereRefinement) {
    for (bool fv : {false, true}) {
        nodal::HermiteOptions const options{.degree = 1, .finiteVolume = fv};
        auto const coarse = sphereErrors(8, options), fine = sphereErrors(16, options);
        EXPECT_LT(fine[0], coarse[0] / 10);
        EXPECT_LT(fine[0], 1.1e-5);
        EXPECT_LT(fine[1], coarse[1] / 10);
        EXPECT_LT(fine[1], 4e-5);
    }
}

TEST(NodalGravity, ReciprocalHermiteSphereRefinement) {
    nodal::HermiteOptions const options{.degree = 1, .james = true};
    auto const coarse = sphereErrors(8, options), fine = sphereErrors(16, options);
    EXPECT_LT(fine[0], coarse[0] / 10);
    EXPECT_LT(fine[0], 1.e-5);
    EXPECT_LT(fine[1], coarse[1] / 10);
    EXPECT_LT(fine[1], 7.e-5);
}

TEST(NodalGravity, IndependentJamesSphereRefinement) {
    for (int degree : {1, 2, 3}) {
        SCOPED_TRACE(degree);
        nodal::HermiteOptions const options{.degree = degree, .james = true, .independent = true};
        auto const coarse = sphereErrors(8, options), fine = sphereErrors(16, options);
        EXPECT_LT(fine[0], coarse[0] / 10);
        EXPECT_LT(fine[0], 2.e-5);
        EXPECT_LT(fine[1], coarse[1] / 10);
        EXPECT_LT(coarse[1], 8.7e-4);
        EXPECT_LT(fine[1], 4.7e-5);
    }
}

}    // namespace
