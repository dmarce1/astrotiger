// Check the production M3 shortcut against every adjacent-node facet.
// Restrict q to the open continuous interval to exclude analytic ray closures.
#include <array>
#include <cmath>
#include <cstdio>

#include "gray_closure.hpp"

int main() {
    using radiation::gray::Rule;
    constexpr auto const& x = Rule::nodes;
    constexpr double b = x.back();
    int count[2]{};
    for (int i = -48; i <= 48; ++i) {
        double const f = i / 50.;
        for (int j = 1; j < 50; ++j) {
            double const p = f * f + (1 - f * f) * (j / 50.);
            double const lo = (f + p) * (f + p) / (1 + f) - p;
            double const hi = p - (f - p) * (f - p) / (1 - f);
            for (int s : {-1, 1}) {
                for (double a : {.5, .1, .02, .004, .0008, .00016, 3.2e-5, 6.4e-6, 1.28e-6}) {
                    double const q = s > 0 ? lo + (hi - lo) * a : hi - (hi - lo) * a;
                    bool expected = p < b * b;
                    for (int sign : {-1, 1}) {
                        double const mass = b + sign * f;
                        double const first = b * f + sign * p;
                        double const second = b * p + sign * q;
                        for (int k = 1; k < radiation::gray::n; ++k) {
                            expected &= second > (x[k] + x[k - 1]) * first - x[k] * x[k - 1] * mass;
                        }
                    }
                    bool const inside = radiation::axialM3Realizable(
                        {1, f, p, q}, radiation::M3Check::interior);
                    if (inside != expected) {
                        std::printf("Mismatch at %.17g %.17g %.17g\n", f, p, q);
                        return 1;
                    }
                    ++count[inside];
                }
            }
        }
    }
    std::printf("M3 polar support at %d nodes agrees for %d interior and %d unresolved inputs\n",
        radiation::gray::n, count[1], count[0]);
}
