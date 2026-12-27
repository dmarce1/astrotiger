#pragma once

#include "mcfld/units.hpp"

namespace mcfld {

// CGS quantities remain typed at the solver boundary. Independent products
// reduce as doubles so the compiler can vectorize without unsafe type punning.
template <class Quantity>
auto simdDot(Quantity const* a, Quantity const* b, size_t begin, size_t end) {
    double value = 0.0;
#pragma omp simd reduction(+ : value)
    for (size_t i = begin; i < end; ++i) {
        value += a[i].value() * b[i].value();
    }
    return make<decltype(Quantity{} * Quantity{})>(value);
}

}    // namespace mcfld
