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
    hllCorrections(l.geometry, l.fluid, r.geometry, r.fluid, p.eos(), axis,
        result.left.fluid, result.right.fluid);
    return result;
}

} // namespace valencia
