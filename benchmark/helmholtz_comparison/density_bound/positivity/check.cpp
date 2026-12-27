#include <array>
#include <experimental/simd>
#include <stdexcept>

#include "positivity.hpp"

int main() {
    // Independent known boundaries, including one valid lane and one with
    // two competing constraints. The tighter one can appear last.
    using V = std::experimental::fixed_size_simd<double, 4>;
    V first(1.5), last(1.5);
    first[0] = 0.75;
    last[0] = 0.25;
    last[1] = 0.999999;
    first[2] = 0.001;
    auto const test = [&](bool reverse) {
        auto const valid = [&](V const &scale, int node) {
            int const q = reverse ? 15 - node : node;
            return scale < (q == 0 ? first : q == 15 ? last : V(1.5));
        };
        V const result = positivity::repair<V>([](V const &t) { return t; }, valid);
        for (int q = 0; q < 16; ++q) {
            if (!std::experimental::all_of(valid(result, q)))
                throw std::runtime_error("Rejected node after limiting");
        }
        std::array<double, 4> const limit{0.25, 0.999999, 0.001, 1};
        for (int i = 0; i < 4; ++i) {
            if (!(result[i] > 0 && limit[i] - result[i] < 2e-14 && result[i] <= limit[i]))
                throw std::runtime_error("Wrong positivity factor");
        }
        if (result[3] != 1)
            throw std::runtime_error("Admissible SIMD neighbor changed");
    };
    test(false);
    test(true);
}
