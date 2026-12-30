#pragma once

#include <cfenv>
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

#include "gravity.hpp"

namespace signed_gravity {

inline constexpr int width = 8;
inline constexpr double smallG = 0x1p-1000;
inline constexpr double referenceG = 0x1p24;

// Scale the source by 2^1024 and G by its inverse. Every potential,
// acceleration, cycle and relative residual should be unchanged.
inline bool compare(auto &field, auto &reference, int firstPlane, auto const &solve) {
    constexpr int n = width;
    bool ok = true;
    for (int pass = 0; pass < 4; ++pass) {
        auto control = reference.scalarSource();
        auto extreme = field.scalarSource();
        for (std::size_t k = 0; k < control.size(); ++k) {
            auto const i = std::size_t(firstPlane) * n * n + k;
            double x = .75;
            if (!pass)
                x = i == 0 ? -.75 : .75;
            else if (pass == 1)
                x = i == n * n * n - 1 ? .75 : -.75;
            else if (pass == 2)
                x = (i & 1) ? -.75 : .75;
            else
                x = 0x1.fffffffffffffp-1;
            control[k] = x;
            extreme[k] = std::ldexp(x, 1024);
        }
        auto const expected = solve(reference, control);
        std::feclearexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO);
        auto const actual = solve(field, extreme);
        ok &= actual == expected;
        if constexpr (requires { field.background(); })
            ok &= std::ldexp(field.background(), -1024) == reference.background();
        for (int i = firstPlane; i < firstPlane + int(control.size()) / (n*n); ++i)
            for (int j = 0; j < n; ++j)
                for (int k = 0; k < n; ++k) {
                    double const p = field.potential(i, j, k);
                    auto const g = field.acceleration(i, j, k);
                    ok &= std::isfinite(p) && p == reference.potential(i, j, k);
                    ok &= g == reference.acceleration(i, j, k);
                    for (double x : g)
                        ok &= std::isfinite(x);
                    if (!pass && !i && !j && !k)
                        ok &= p != 0.;
                }
        ok &= !std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO);
    }
    return ok;
}

inline bool scalar(gravity::Method method) {
    auto make = [=](double constant) {
        return gravity::Solver(width, 1., {.boundary = gravity::Boundary::periodic,
            .gravitationalConstant = constant, .method = method});
    };
    auto field = make(smallG);
    auto reference = make(referenceG);
    bool const same = compare(field, reference, 0, [](auto &solver, auto source) {
        auto const result = solver.solve(source);
        return std::pair{result.final.cycles, result.final.relativeResidual};
    });
    // The scalar source need not alias the solver workspace.
    std::vector<double> values(width * width * width, 0x1.8p1023);
    values.front() = -values.front();
    field.solve(values);
    return same && values.front() == -0x1.8p1023 && values.back() == 0x1.8p1023;
}

}    // namespace signed_gravity
