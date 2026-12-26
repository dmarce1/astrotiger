#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <valarray>

#include <gtest/gtest.h>

#include "amr_simd.hpp"
#include "mhd_state.hpp"

namespace {

template <typename T>
using State = MHDState<T, 3>;

template <size_t count>
void checkFace(double ch, RiemannSolver solver) {
    using Gas = State<double>;
    std::array<std::array<double, count>, Gas::fieldCount()> left, right, reference;
    for (size_t q = 0; q < count; ++q) {
        // Mix left- and right-going supersonic states with fan interiors.
        double const v = q % 3 == 0 ? 3. : q % 3 == 1 ? -3. : 0.04 * q;
        double const bn = q % 2 ? 0. : 0.35;
        auto const l = Gas::fromPrimitive(1 + 0.01 * q, {v, -0.2, 0.1}, 1.2,
            {bn, 0.1, 0.3}, ch == 0 ? 0. : 0.05);
        auto const r = Gas::fromPrimitive(0.8, {v - 0.1, 0.11, -0.2}, 0.73,
            {ch == 0 ? bn : bn - 0.05, -0.25, 0.23});
        auto const flux = solveRiemannProblem(l, r, 0, ch, solver);
        for (int f = 0; f < Gas::fieldCount(); ++f) {
            left[f][q] = l[f];
            right[f][q] = r[f];
            reference[f][q] = flux[f];
        }
    }
    // The hydro solver uses the same in-place layout for its face projection.
    amr::simd_detail::faceFlux<State>(left, left, right,
        [&](auto const &l, auto const &r, size_t) { return solveRiemannProblem(l, r, 0, ch, solver); });
    for (int f = 0; f < Gas::fieldCount(); ++f)
        for (size_t q = 0; q < count; ++q)
            EXPECT_NEAR(left[f][q], reference[f][q], 1.e-13 * std::max(1., std::abs(reference[f][q])))
                << "field " << f << " node " << q;
}

TEST(AmrSimd, MortarFluxMatchesScalarOnEveryNode) {
    for (auto const solver : {RiemannSolver::hll, RiemannSolver::hlld})
        for (double ch : {0., 2.}) {
            checkFace<3>(ch, solver);
            checkFace<4>(ch, solver);
            checkFace<16>(ch, solver);
        }
}

TEST(AmrSimd, ParallelFieldFaceBesideExtremePressureMatchesScalar) {
    using V = std::experimental::native_simd<double>;
    using Gas = State<double>;
    for (double scale : {1.e-160, 1.e160}) {
        // In ordinary lanes the sound and normal Alfven speeds coincide
        // to roundoff. Only the first lane needs a scaled discriminant.
        std::array<Gas, V::size()> left, right;
        State<V> l, r;
        for (size_t i = 0; i < V::size(); ++i) {
            double const rho = i ? 1. : scale;
            double const b = std::sqrt(rho);
            left[i] = Gas::fromPrimitive(rho, {0.1, 0., 0.}, rho / Gas::adiabaticIndex(),
                {b, 1.e-15 * b, 0.});
            right[i] = Gas::fromPrimitive(0.9 * rho, {-0.1, 0., 0.}, 0.7 * rho,
                {b, 0., 0.});
            for (int f = 0; f < Gas::fieldCount(); ++f) {
                l[f][i] = left[i][f];
                r[f][i] = right[i][f];
            }
        }
        auto const speeds = l.eigenvalues(0);
        auto const flux = solveRiemannProblem(l, r, 0, 0., RiemannSolver::hlld);
        for (size_t i = 0; i < V::size(); ++i) {
            auto const bounds = left[i].eigenvalues(0);
            for (size_t k = 0; k < bounds.size(); ++k)
                EXPECT_NEAR(speeds[k][i], bounds[k], 1.e-13);
            auto const ref = solveRiemannProblem(left[i], right[i], 0, 0., RiemannSolver::hlld);
            for (int f = 0; f < Gas::fieldCount(); ++f) {
                double const unit = f < 5 ? left[i][3] : left[i][5];
                EXPECT_NEAR(flux[f][i], ref[f], 1.e-13 * unit) << "field " << f << " lane " << i;
            }
        }
    }
}

TEST(AmrSimd, StageUpdateIncludesShortRowsAndTails) {
    constexpr size_t width = std::experimental::native_simd<double>::size();
    for (size_t count = 1; count <= 2 * width + 1; ++count) {
        std::valarray<double> values(count), saved(count), rates(count);
        for (size_t i = 0; i < count; ++i) {
            values[i] = 0.125 * i;
            saved[i] = 1. + 0.5 * i;
            rates[i] = 0.25 - i;
        }
        amr::simd_detail::update(values, saved, rates, 0.125, 0.25);
        for (size_t i = 0; i < count; ++i)
            EXPECT_EQ(values[i], saved[i] + 0.25 * ((0.125 * i - saved[i]) + 0.125 * rates[i]));
    }
}

TEST(AmrSimd, PotentialStageMatchesModalStage) {
    constexpr size_t count = 2 * std::experimental::native_simd<double>::size() + 1;
    std::array<double, count> values, saved, rates;
    for (size_t i = 0; i < count; ++i) {
        values[i] = 0.125 * i;
        saved[i] = 1. + 0.5 * i;
        rates[i] = 0.25 - i;
    }
    std::valarray<double> modal(values.data(), count);
    amr::simd_detail::update(modal, std::valarray<double>(saved.data(), count),
        std::valarray<double>(rates.data(), count), 0.125, 0.25);
    amr::simd_detail::update(values, saved, rates, 0.125, 0.25);
    for (size_t i = 0; i < count; ++i)
        EXPECT_EQ(values[i], modal[i]);
}

TEST(AmrSimd, UniformMaximumClampsPhysicalFacesAndWrapsPeriodicFaces) {
    constexpr int lanes = std::experimental::native_simd<double>::size();
    for (int width : {1, 2, 3, 2 * lanes + 3})
        for (int stride : {1, 3, lanes, lanes + 1}) {
            int const span = width * stride;
            std::valarray<double> energy(3 * span), result(3 * span);
            for (int i = 0; i < 3 * span; ++i)
                energy[i] = double((i * 31 + width) % 83);
            for (bool physical : {false, true}) {
                amr::simd_detail::directionalMaximum(energy, result, width, stride, physical);
                for (int i = 0; i < 3 * span; ++i) {
                    int const wrap = physical ? stride : span;
                    int const lo = i - stride + (i % span < stride ? wrap : 0);
                    int const hi = i + stride - (i % span >= span - stride ? wrap : 0);
                    EXPECT_EQ(result[i], std::max({energy[i], energy[lo], energy[hi]}));
                }
            }
        }
}

template <int D>
void checkEnergyMaximum() {
    constexpr int width = std::experimental::native_simd<double>::size();
    for (int n = 1; n <= 2 * width + 1; ++n) {
        typename Box<D, int>::Point lo, hi;
        lo.fill(3);
        hi.fill(6);
        hi.back() = 3 + n;
        Box<D, int> const box(lo, hi);
        auto const padded = box.pad(1);
        std::valarray<double> energy(padded.volume()), result(box.volume());
        for (size_t i = 0; i < energy.size(); ++i)
            energy[i] = double((i * 71 + n) % 137);
        amr::simd_detail::energyMaximum(box, energy, result);
        forEach(box, [&](auto const &x) {
            double maximum = 0;
            forEach(Box<D, int>(-1, 2), [&](auto const &delta) {
                auto y = x;
                for (int d = 0; d < D; ++d)
                    y[d] += delta[d];
                maximum = std::max(maximum, energy[padded.flatten(y)]);
            });
            EXPECT_EQ(result[box.flatten(x)], maximum);
        });
    }
}

TEST(AmrSimd, MaximumIncludesEveryHaloCornerAndStopsAtRowEnds) {
    checkEnergyMaximum<2>();
    checkEnergyMaximum<3>();
}

}    // namespace
