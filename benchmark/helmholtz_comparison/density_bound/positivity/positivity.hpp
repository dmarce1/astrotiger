// Benchmark-only nodal Helmholtz repair for the periodic P2 Sedov sweep.
#pragma once

#include <cstddef>
#include <cstdio>
#include <experimental/simd>
#include <stdexcept>

#include "density_limiter.hpp"

namespace positivity {

// Zero is the checked mean. The supplied test reconstructs the polynomial
// from its original modes on every probe, just as the flux operator does.
template <class V>
V repair(auto const &synthesize, auto const &admissible) {
    using std::experimental::any_of;
    using std::experimental::where;
    V retained(1);
    for (;;) {
        auto const nodes = synthesize(retained);
        int q = 0;
        while (q < 16 && !any_of(!admissible(nodes, q)))
            ++q;
        if (q == 16)
            return retained;

        // Refine only the lanes rejected at this node. Leave other lanes
        // fixed, even if they are constrained at a different node.
        auto const failed = !admissible(nodes, q);
        V lo = retained, hi = retained;
        where(failed, lo) = V(0);
        for (int it = 0; it < 50; ++it) {
            V const mid = (lo + hi) * 0.5;
            auto const ok = admissible(synthesize(mid), q);
            where(ok, lo) = mid;
            where(!ok, hi) = mid;
        }
        if (any_of(failed && !(lo < retained)))
            throw std::runtime_error("Inadmissible Helmholtz mean during nodal repair");

        // Leave a 64-machine-epsilon relative margin for roundoff. Recheck all nodes,
        // including earlier ones, before accepting the common factor.
        where(failed, retained) = lo * (1.0 - 0x1p-46);
    }
}

template <class V>
void record(V const &factor, std::size_t first) {
    using namespace density_test;
    for (int lane = 0; lane < lanes<V>(); ++lane) {
        double const scale = get(factor, lane);
        if (!(scale >= 0 && scale <= 1))
            throw std::runtime_error("Invalid positivity factor");
        if (scale < 1)
            std::printf("positivity,%zu,%zu,%.17g\n", (checked - 1) / (width * width),
                first + lane, scale);
    }
}
}    // namespace positivity
