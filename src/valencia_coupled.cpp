#include <algorithm>
#include <stdexcept>

#include "valencia_coupled.hpp"
#include "valencia_stress.hpp"

namespace valencia {

void Parameters::validate() const {
    gravity.validate();
    atmosphere.validate();
    if (atmosphere.maxMagnetization != 0) {
        throw std::invalid_argument("A magnetization ceiling requires GRMHD");
    }
    if (!(shockThreshold > 0 && shockThreshold <= 1)) {
        throw std::invalid_argument("Valencia requires 0 < shockThreshold <= 1");
    }
    if (!(gamma > 1 && gamma <= 2)) {
        throw std::invalid_argument("Valencia requires 1 < gamma <= 2");
    }
}

Conserved sources(fo_ccz4::State const &g, Point const &gas) {
    return detail::geometricSources<Conserved>(g, gas);
}

void addMatter(fo_ccz4::State &rate, Point const &gas, fo_ccz4::Parameters const &p) {
    valencia::detail::matterTerms(rate, gas, p);
}

fo_ccz4::Constraints constraints(fo_ccz4::State const &g, fo_ccz4::Gradient const &dg,
    Point const &gas) {
    return valencia::detail::residuals(g, dg, gas);
}

Coupled::Fluctuations Coupled::fluctuations(State const &l, State const &r, int axis,
    Parameters const &p) {
    Fluctuations result{};
    if (!p.fixedMetric) {
        auto const jump = fo_ccz4::fluctuations(l.geometry, r.geometry, axis, p.gravity);
        result.left.geometry = jump.left;
        result.right.geometry = jump.right;
    }
    Point const left(l.geometry, l.fluid, p.eos()), right(r.geometry, r.fluid, p.eos());
    auto const fl = left.flux(l.geometry, l.fluid, axis);
    auto const fr = right.flux(r.geometry, r.fluid, axis);
    auto const a = bounds(l.geometry, left, axis), b = bounds(r.geometry, right, axis);
    auto const shared = valencia::hll(l.fluid, r.fluid, fl, fr,
        std::min(a.lower, b.lower), std::max(a.upper, b.upper));
    for (std::size_t i = 0; i < shared.size(); ++i) {
        result.left.fluid[i] = shared[i] - fl[i];
        result.right.fluid[i] = fr[i] - shared[i];
    }
    return result;
}

} // namespace valencia
