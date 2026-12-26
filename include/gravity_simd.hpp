#pragma once

#if __has_include(<experimental/simd>)
#include <experimental/simd>

#include "box.hpp"
#include "simd.hpp"
#endif

namespace gravity::detail {

// Standalone gravity builds also work with a standard library without SIMD.
#if __has_include(<experimental/simd>)
using cell_simd::load;
using cell_simd::store;
#else
template <typename V>
inline V load(double const* p) {
    return *p;
}
inline void store(double* p, double value) {
    *p = value;
}
#endif

template <typename Index>
inline void forRow(Index first, Index end, auto const& visit) {
#if __has_include(<experimental/simd>)
    forEachSimd<double>(Box<1, Index>(first, end),
        [&]<typename V>(auto const& at) { visit.template operator()<V>(at[0]); });
#else
    for (Index i = first; i < end; ++i)
        visit.template operator()<double>(i);
#endif
}

}    // namespace gravity::detail
