#pragma once

#include <array>
#include <cmath>
#include <numbers>
#include <type_traits>

#include <boost/units/base_units/angle/radian.hpp>
#include <boost/units/base_units/si/kelvin.hpp>
#include <boost/units/cmath.hpp>
#include <boost/units/derived_dimension.hpp>
#include <boost/units/io.hpp>
#include <boost/units/limits.hpp>
#include <boost/units/physical_dimensions/plane_angle.hpp>
#include <boost/units/physical_dimensions/temperature.hpp>
#include <boost/units/quantity.hpp>
#include <boost/units/systems/cgs.hpp>

namespace mcfld::units {

namespace bu = boost::units;
// CGS mechanics, supplemented by kelvin and radians for thermal radiation.
using CgsSystem = bu::make_system<bu::cgs::centimeter_base_unit, bu::cgs::gram_base_unit,
    bu::si::second_base_unit, bu::si::kelvin_base_unit, bu::angle::radian_base_unit>::type;
using DimensionlessUnit = bu::unit<bu::dimensionless_type, CgsSystem>;
using LengthUnit = bu::unit<bu::length_dimension, CgsSystem>;
using MassUnit = bu::unit<bu::mass_dimension, CgsSystem>;
using TimeUnit = bu::unit<bu::time_dimension, CgsSystem>;
using TemperatureUnit = bu::unit<bu::temperature_dimension, CgsSystem>;
using AngleUnit = bu::unit<bu::plane_angle_dimension, CgsSystem>;

template <class Unit, int Exponent>
using BasePower = std::conditional_t<Exponent == 0, bu::quantity<DimensionlessUnit>,
    decltype(bu::pow<Exponent>(bu::quantity<Unit>{}))>;
template <int L, int M, int S, int K = 0>
using Quantity = decltype(BasePower<LengthUnit, L>{} * BasePower<MassUnit, M>{} *
    BasePower<TimeUnit, S>{} * BasePower<TemperatureUnit, K>{});

using Length = Quantity<1, 0, 0>;
using Area = Quantity<2, 0, 0>;
using Volume = Quantity<3, 0, 0>;
using Time = Quantity<0, 0, 1>;
using Mass = Quantity<0, 1, 0>;
using Temperature = Quantity<0, 0, 0, 1>;
using Angle = bu::quantity<AngleUnit>;
using Density = Quantity<-3, 1, 0>;
using Velocity = Quantity<1, 0, -1>;
using SpecificEnergy = Quantity<2, 0, -2>;
using Energy = Quantity<2, 1, -2>;
using EnergyDensity = Quantity<-1, 1, -2>;
using Pressure = EnergyDensity;
using Momentum = Quantity<1, 1, -1>;
using MomentumDensity = Quantity<-2, 1, -1>;
using MassOpacity = Quantity<2, -1, 0>;
// Kramers mass-opacity coefficient: cm^5 g^-2 K^(7/2).
using KramersCoefficient =
    decltype(MassOpacity{} / Density{} * bu::pow<bu::static_rational<7, 2>>(Temperature{}));
using Extinction = Quantity<-1, 0, 0>;
using Power = Quantity<2, 1, -3>;
using EnergyFlux = Quantity<0, 1, -3>;
using SpecificHeat = Quantity<2, 0, -2, -1>;
using RadiationConstant = Quantity<-1, 1, -2, -4>;
using Frequency = Quantity<0, 0, -1>;
using Diffusivity = Quantity<2, 0, -1>;
using Action = Quantity<2, 1, -1>;
using Entropy = Quantity<2, 1, -2, -1>;
using StefanBoltzmannConstant = Quantity<0, 1, -3, -4>;

// Explicit numerical input in CGS; dimensional computation retains quantities.
template <class Q>
constexpr Q make(double value) {
    return Q::from_value(value);
}

using bu::abs;
using bu::cos;
using bu::isfinite;
using bu::pow;
using bu::sin;
using bu::sqrt;
using std::abs;
using std::cos;
using std::isfinite;
using std::sin;
using std::sqrt;

// Standard scalar intrinsics wrapped without changing the argument dimension.
template <class Q>
Q nextafter(Q from, Q to) {
    return make<Q>(std::nextafter(from.value(), to.value()));
}
template <class Q>
Q hypot(Q x, Q y) {
    return make<Q>(std::hypot(x.value(), y.value()));
}
template <class Q>
Q hypot(Q x, Q y, Q z) {
    return make<Q>(std::hypot(x.value(), y.value(), z.value()));
}

}    // namespace mcfld::units

namespace mcfld {

using namespace units;
template <class T>
using Vector3 = std::array<T, 3>;
using Vec3 = Vector3<double>;    // Dimensionless directions and normalized coordinates.
using Position = Vector3<Length>;
using VelocityVector = Vector3<Velocity>;
using MomentumVector = Vector3<Momentum>;
using MomentumDensityVector = Vector3<MomentumDensity>;

// Each field has its own dimension. Fluxes and time derivatives use the same
// structure with the corresponding product/quotient quantity types.
template <class Rho, class Mom, class E>
struct HydroFields {
    Rho density{};
    Vector3<Mom> momentum{};
    E energy{};
    // Auxiliary gas internal energy; the conservative total remains energy.
    E thermalEnergy{};
    bool operator==(HydroFields const&) const = default;
};

template <class R, class M, class E>
auto operator+(HydroFields<R, M, E> const& a, HydroFields<R, M, E> const& b) {
    return HydroFields<R, M, E>{a.density + b.density,
        {a.momentum[0] + b.momentum[0], a.momentum[1] + b.momentum[1],
            a.momentum[2] + b.momentum[2]},
        a.energy + b.energy, a.thermalEnergy + b.thermalEnergy};
}
template <class R, class M, class E>
auto operator-(HydroFields<R, M, E> const& a, HydroFields<R, M, E> const& b) {
    return HydroFields<R, M, E>{a.density - b.density,
        {a.momentum[0] - b.momentum[0], a.momentum[1] - b.momentum[1],
            a.momentum[2] - b.momentum[2]},
        a.energy - b.energy, a.thermalEnergy - b.thermalEnergy};
}
template <class R, class M, class E, class S>
auto operator*(HydroFields<R, M, E> const& a, S const& scale) {
    return HydroFields<decltype(a.density * scale), decltype(a.momentum[0] * scale),
        decltype(a.energy * scale)>{a.density * scale,
        {a.momentum[0] * scale, a.momentum[1] * scale, a.momentum[2] * scale}, a.energy * scale,
        a.thermalEnergy * scale};
}
template <class S, class R, class M, class E>
auto operator*(S const& scale, HydroFields<R, M, E> const& a) {
    return a * scale;
}
template <class R, class M, class E, class S>
auto operator/(HydroFields<R, M, E> const& a, S const& scale) {
    return HydroFields<decltype(a.density / scale), decltype(a.momentum[0] / scale),
        decltype(a.energy / scale)>{a.density / scale,
        {a.momentum[0] / scale, a.momentum[1] / scale, a.momentum[2] / scale}, a.energy / scale,
        a.thermalEnergy / scale};
}
using Conserved = HydroFields<Density, MomentumDensity, EnergyDensity>;

}    // namespace mcfld
