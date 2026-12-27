#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>

#include <gtest/gtest.h>

#include "species.hpp"

namespace donor_cases {

// The unit here is one representable double, so an absolute tolerance or
// an ULP-based near comparison would hide the loss of an entire component.
inline void check(auto const &advect) {
    constexpr double d = std::numeric_limits<double>::denorm_min();
    for (bool reverse : {false, true}) {
        for (int scenario = 0; scenario < 7; ++scenario) {
            SCOPED_TRACE(::testing::Message() << scenario << " reversed=" << reverse);
            // Three .6d debits, zero DG residual, three limited corrections,
            // rounded-up donor fraction, exact subnormal, 4:1 mortar and a mortar correction.
            bool const dg = scenario == 1 || scenario == 2 || scenario == 6;
            int const faces = scenario < 3 ? 3 : 1;
            double const amount = (scenario == 2 || scenario == 6) ? 0. : scenario == 3 ? 2.9 :
                scenario == 4 ? .5 : .3;
            double const mass = scenario == 3 ? 3. : 1.;
            double const scale = scenario >= 5 ? 4. : 1.;
            species::Block b;
            b.resize(2, 4);
            b.density = {2 * d, 0., 0., 0., mass, 1., 1., 1.};
            b.begin(3);
            if (dg) {
                b.start(1, 1, 1);
                b.trial.density = b.density;
                b.limited = true;
            }
            std::array<double, 4> rho{mass - amount * faces, 1., 1., 1.};
            for (int j = 1; j <= faces; ++j) {
                rho[j] += amount * scale;
                if (dg) {
                    auto const t = b.transfer(0, j);
                    t[0] = (reverse ? -d : d) * (scenario == 6 ? 3 : 1);
                    t[1] = (reverse ? -amount : amount) - t[0];
                }
            }
            auto const blocks = [&](auto const &visit) { visit(b, rho); };
            auto const edges = [&](auto const &visit) {
                for (int j = 1; j <= faces; ++j) {
                    auto t = dg ? b.transfer(0, j) : species::Transfer{};
                    if (reverse) {
                        t.right = 1. / scale;
                        visit(b, j, -amount * scale, b, 0, -amount, t);
                    } else {
                        t.left = 1. / scale;
                        visit(b, 0, amount, b, j, amount * scale, t);
                    }
                }
            };
            advect(blocks, edges);
            double trace = b.density[0] / d;
            for (int j = 1; j <= faces; ++j)
                trace += (b.density[j] / d) / scale;
            EXPECT_EQ(trace, 2.);
            if (scenario == 4)
                EXPECT_EQ(b.density[1], d);
            for (std::size_t i = 0; i < rho.size(); ++i) {
                EXPECT_GE(b.density[i], 0.);
                EXPECT_GE(b.density[i + rho.size()], 0.);
                EXPECT_DOUBLE_EQ(b.density[i] + b.density[i + rho.size()], rho[i]);
            }
        }
    }
}

}    // namespace donor_cases
