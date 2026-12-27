// Gray radiation benchmarks on a Cartesian cube with c = 1.
#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <numbers>
#include <stdexcept>
#include <string_view>
#include <vector>

#include "constants.hpp"
#include "ensman.hpp"
#include "gaussian_pulse.hpp"
#include "literature_initial.hpp"
#include "opacities.hpp"
#include "radiation_problems.hpp"
#include "volume_radiation_setup.hpp"

namespace problems::volume {
namespace {

    using std::numbers::pi;

    // The product of three one-dimensional integrals gives the exact fraction
    // in a Cartesian cell. Normalize on the actual box, including narrow sources
    // whose physical scale is smaller than one coarse cell.
    std::vector<double> gaussianProfile(int n, double dx, double radius) {
        std::vector<double> density(n);
        double const scale = 0.5 / (dx * std::erf(n * dx / (2 * radius)));
        for (int i = 0; i < n; ++i) {
            double const x = std::abs(i + 0.5 - 0.5 * n);
            density[i] = scale *
                (std::erfc((x - 0.5) * dx / radius) - std::erfc((x + 0.5) * dx / radius));
        }
        return density;
    }

    slab::Moment moments(int rank, double energy, double h) {
        slab::Moment u{energy, h, 0};
        u.p = u.m1().flux(0)[0];
        if (rank == 3 && h != 0)
            u.q = radiation::closeM2Slab(u.tensor()).q[0];
        return u;
    }

    // Rotate the axisymmetric tensor without choosing a transverse frame.
    // P_ii = E and Q_ijj = H_i fix both transverse coefficients.
    void rotate(State& state, Point const& n, slab::Moment const& u) {
        double const t = 0.5 * (u.e - u.p);
        double const b = 0.5 * (u.h - u.q);
        auto const p = [&](int i, int j) {
            return (u.p - t) * n[i] * n[j] + (i == j ? t : 0.);
        };
        auto const q = [&](int i, int j, int k) {
            double const trace =
                (i == j ? n[k] : 0.) + (i == k ? n[j] : 0.) + (j == k ? n[i] : 0.);
            return (u.q - 3 * b) * n[i] * n[j] * n[k] + b * trace;
        };
        state.radiation = {u.e, u.h * n[0], u.h * n[1], u.h * n[2], p(0, 0), p(0, 1),
            p(0, 2), p(1, 1), p(1, 2), q(0, 0, 0), q(0, 0, 1), q(0, 0, 2), q(0, 1, 1),
            q(0, 1, 2), q(1, 1, 1), q(1, 1, 2)};
    }

    State planarCell(slab::Cell const& cell) {
        State result;
        result.rho = cell.gas[1];
        if (result.rho > 0)
            result.velocity[0] = cell.gas[0] / result.rho;
        result.heat = cell.gas[2] - 0.5 * cell.gas[0] * result.velocity[0];
        result.radiation = cell.u.cubic();
        result.source = cell.source;
        return result;
    }

}    // namespace

Setup::Setup(std::string_view base, int order, int n, std::string_view mode)
  : rank(order)
  , width(n) {
    if (rank < 1 || rank > (base == "emitting_sphere" ? 4 : 3) || width < 4)
        throw std::invalid_argument("Unsupported Cartesian material radiation rank or width below 4");
    constexpr std::string_view names[]{"ensman_heating", "ensman_cooling", "subcritical_shock",
        "supercritical_shock", "radiating_blast", "equilibrium_sphere", "emitting_sphere",
        "su_olson", "advected_pulse", "pressure_tube", "radiative_acoustic", "dusty_shell",
        "marshak", "gaussian_pulse", "radiation_front", "radiation"};
    auto const key = std::ranges::find(names, base);
    if (key == std::end(names))
        throw std::invalid_argument("Unknown Cartesian radiation setup");
    kind_ = static_cast<Kind>(key - names);
    bool const literature = kind_ >= Kind::sphere && kind_ <= Kind::dust;
    if (!literature && !mode.empty())
        throw std::invalid_argument("Unsupported mode for Cartesian radiation setup");

    if (kind_ <= Kind::equilibrium) {
        using enum ensman::Case;
        constexpr ensman::Case cases[]{heating, cooling, subcritical, supercritical, blast, equilibrium};
        auto const problem = cases[static_cast<int>(kind_)];
        radial = problem != subcritical && problem != supercritical;
        if (problem != equilibrium) {
            auto const c = getCgsConstants();
            auto const& units = getUnits();
            speedUnit = 1 / c.c;
            lengthUnit = units.cm2code();
            timeUnit = units.s2code();
            densityUnit = units.g2code() / ipow(lengthUnit, 3);
            energyUnit = units.erg2code() / ipow(lengthUnit, 3);
            aR = c.aR * energyUnit;
            mu = ensman::kMu * ensman::kHydrogenMass / c.amu;
            cv = c.kB / ((gamma - 1) * ensman::kMu * ensman::kHydrogenMass * sqr(c.c));
            material = problem == heating || problem == cooling ? Material::thermal : Material::hydro;
        }
        length = (radial ? 2 : 1) * ensman::length(problem) * lengthUnit;
        origin = -0.5 * length;
        if (radial) {
            if (problem == equilibrium || problem == blast) {
                double const radius = problem == blast ? 1e12 : ensman::detail::bulbWidth;
                gaussian_ = gaussianProfile(n, length / n, radius * lengthUnit);
            }
        } else {
            // The extra cell is the fixed 10 K upstream reservoir.
            planar_.resize(n + 1);
            for (int i = 0; i <= n; ++i) {
                auto const state = ensman::initial(problem, i, n);
                auto& a = planar_[i];
                a.rho = densityUnit * state.rho;
                a.heat = energyUnit * state.heat;
                a.velocity[0] = speedUnit * state.velocity;
                a.radiation = moments(rank, energyUnit * state.energy,
                    energyUnit * speedUnit * state.flux).cubic();
            }
        }
        return;
    }

    if (literature) {
        using enum radtest::Test;
        constexpr radtest::Test cases[]{sphere, suOlson, pulse, tube, wave, dust};
        radtest::Setup p(cases[static_cast<int>(kind_) - static_cast<int>(Kind::sphere)], mode);
        radial = p.radial;
        length = (radial ? 2 : 1) * p.length;
        origin = radial ? -p.length : p.origin;
        timeUnit = p.time;
        densityUnit = p.density;
        energyUnit = p.energy;
        extinction_ = p.test == wave ? p.wave.extinction : p.opacity;
        if (p.test == sphere) {
            material = Material::bath;
            return;
        }
        if (p.test == suOlson) {
            material = Material::linear;
            sourceEnd = 10;
            extinction_ = 1;
        } else {
            material = Material::hydro;
            mu = p.mu;
            speedUnit = 1 / p.c.c;
            cv = p.gasConstant / ((gamma - 1) * sqr(p.c.c));
            aR = p.c.aR * energyUnit;
        }
        if (p.test == dust) {
            radius_ = p.r0;
            rhoFloor = p.rhoFloor * densityUnit;
            heatFloor = p.pressureFloor * energyUnit / (gamma - 1);
            gaussian_ = gaussianProfile(n, length / n, radtest::dustWidth(radius_));
            // One shared midpoint integral of 3 chi F/c, interpolated at
            // arbitrary radii. Resolve the shell even on a coarse cube.
            int const bins = std::max(128, n);
            double const dr = p.length / bins;
            column_.resize(bins + 1);
            for (int i = bins - 1; i >= 0; --i) {
                auto const [rho, h] =
                    radtest::dustProfile((i + 0.5) * dr, radius_, p.rhoFloor, p.c);
                column_[i] = column_[i + 1] + 3 * p.opacity * rho * h * dr;
            }
            return;
        }
        if (p.test == wave)
            p.wave.solve(rank);
        std::vector<slab::Cell> cells(n);
        auto const ends = rank == 3 ? radtest::initialize<3>(cells, p, length / n) :
            radtest::initialize<2>(cells, p, length / n);
        planar_.reserve(n + 2);
        for (auto const& cell : cells)
            planar_.push_back(planarCell(cell));
        if (p.test == tube) {
            planar_.push_back(planarCell(ends[1]));
            planar_.push_back(planarCell(ends[0]));
        }
        return;
    }

    auto const c = getCodeConstants();
    if (kind_ == Kind::marshak)
        material = Material::linear;
    if (kind_ == Kind::radiation) {
        material = Material::exchange;
        double const temperature = std::sqrt(std::sqrt(1e-4 / c.aR));
        mu = temperature * c.kB / ((gamma - 1) * c.amu * 0.01);
        aR = c.aR;
        cv = 0.01 / temperature;
    }
    planar_.resize(n);
    double const dx = 1. / n;
    GaussianPulse const pulse(0, dx);
    for (int i = 0; i < n; ++i) {
        auto& state = planar_[i];
        double const x = (i + .5) * dx;
        double e, h = 0;
        if (kind_ == Kind::gaussian) {
            e = pulse(x)[0];
        } else if (kind_ == Kind::marshak) {
            e = state.heat = 1e-12;
        } else if (kind_ == Kind::front) {
            double const hot = c.aR * ipow(5000., 4);
            double const fraction =
                std::max(0., std::min(i + 1., 0.75 * n) - std::max(double(i), 0.25 * n));
            e = hot * (fraction + 0.001 * (1 - fraction));
            h = hot * 0.9 * fraction;
        } else {
            double const z = pi * dx;
            e = 1e-4 * (1 + 0.25 * std::cos(2 * pi * x) * std::sin(z) / z);
            state.rho = 1;
            state.heat = 0.01;
            state.velocity[0] = 0.01;
        }
        state.radiation = moments(rank, e, h).cubic();
    }
}

State Setup::initial(int i, int j, int k) const {
    if (!radial) {
        if (i < 0)
            i = kind_ == Kind::tube ? width + 1 : width - 1;
        else if (i == width && int(planar_.size()) == width)
            i = 0;
        return planar_.at(i);
    }

    State result;
    double const dx = length / width;
    Point const x{(i + .5 - .5 * width) * dx, (j + .5 - .5 * width) * dx,
        (k + .5 - .5 * width) * dx};
    double const r = std::sqrt(sqr(x[0]) + sqr(x[1]) + sqr(x[2]));
    Point const normal = r > 0 ? Point{x[0] / r, x[1] / r, x[2] / r} : Point{1, 0, 0};
    auto const gaussian = [&] {
        if (i < 0 || j < 0 || k < 0 || i >= width || j >= width || k >= width)
            return 0.;
        return gaussian_[i] * gaussian_[j] * gaussian_[k];
    };

    if (kind_ == Kind::sphere) {
        // Turn on the source in vacuum. By t=5 even the longest ray
        // (corner to far limb, 2 sqrt(3) + 1) has reached steady state.
        // This avoids projecting narrow steady angular caps onto the
        // finite angular grid during initialization.
        result.rho = r < 1 ? 1 : 0;
        return result;
    }

    double e, h;
    if (kind_ == Kind::equilibrium) {
        auto const a = ensman::detail::equilibrium(r);
        e = a.energy;
        h = a.flux;
        result.source = ensman::detail::bulbPower * gaussian();
    } else if (kind_ == Kind::heating || kind_ == Kind::cooling) {
        bool const heating = kind_ == Kind::heating;
        auto const a = ensman::detail::staticSphere(
            r / lengthUnit, dx / lengthUnit, heating, getCgsConstants());
        result.rho = a.rho * densityUnit;
        e = a.energy * energyUnit;
        h = a.flux * speedUnit * energyUnit;
        result.heat = result.rho * cv * std::sqrt(std::sqrt(e / aR));
        // Share the first radial bin's luminosity over all cells touching
        // the center, symmetrically for both even and odd grid widths.
        if (heating && r < 0.95 * dx)
            result.source = 1.e38 * energyUnit / (timeUnit * ipow(dx, 3) * (width % 2 ? 1 : 8));
    } else {
        // Volume-sample narrow gas structures even when the entire core or
        // shell fits between cell centers. Average H projected onto the local
        // radial direction. Odd moments vanish in a cell centered at r = 0.
        bool const dust = kind_ == Kind::dust;
        auto const c = getCgsConstants();
        double const scale = dust ? radius_ / 8 : 1.e12 * lengthUnit / 4;
        int const samples = std::max(1, int(std::ceil(dx / scale)));
        double const step = dx / samples;
        auto const coordinate = [&](int d, int a) {
            return x[d] + (a + 0.5 - 0.5 * samples) * step;
        };
        double const weight = 1. / ipow(double(samples), 3);
        e = h = 0;
        double const bins = double(column_.size()) - 1;
        for (int ix = 0; ix < samples; ++ix) {
            double const a = coordinate(0, ix);
            for (int iy = 0; iy < samples; ++iy) {
                double const b = coordinate(1, iy);
                double const radiusXY2 = sqr(a) + sqr(b);
                double const projectionXY = normal[0] * a + normal[1] * b;
                for (int iz = 0; iz < samples; ++iz) {
                    double const z = coordinate(2, iz);
                    double const radius = std::sqrt(radiusXY2 + sqr(z));
                    double const projection = radius == 0 || r == 0 ? 0 :
                        (projectionXY + normal[2] * z) / radius;
                    if (dust) {
                        auto const [rho, flux] =
                            radtest::dustProfile(radius, radius_, rhoFloor / densityUnit, c);
                        double const index = std::min(bins, 2 * radius * bins / length);
                        int const l = std::min(int(bins) - 1, int(index));
                        double const column = std::lerp(column_[l], column_[l + 1], index - l);
                        result.rho += weight * rho * densityUnit;
                        h += weight * flux * projection * energyUnit;
                        e += weight * (flux / 0.95 + column) * energyUnit;
                    } else {
                        auto const state = ensman::detail::blast(
                            radius / lengthUnit, c, cv * sqr(c.c));
                        result.rho += weight * state.rho * densityUnit;
                        result.heat += weight * state.heat * energyUnit;
                        h += weight * state.flux * projection * energyUnit * speedUnit;
                        e += weight * state.energy * energyUnit;
                    }
                }
            }
        }
        if (dust) {
            result.rho = std::max(rhoFloor, result.rho);
            result.heat = std::max(heatFloor, result.rho * cv * std::sqrt(std::sqrt(e / aR)));
            result.source = radtest::dustPower * energyUnit * gaussian() / c.c;
        } else {
            // A one-time gas energy deposit, distinct from continuous emission.
            result.heat += 1.e47 * energyUnit * gaussian();
        }
    }
    if (rank > 1)
        e = std::max(e, std::abs(h) / .95);
    rotate(result, normal, moments(rank, e, h));
    return result;
}

Opacities Setup::opacity(double rho) const {
    switch (kind_) {
    case Kind::heating:
        return sphereOpacities(rho, kHeatingAbsorption);
    case Kind::cooling:
        return sphereOpacities(rho, kCoolingAbsorption);
    case Kind::subcritical:
    case Kind::supercritical:
    case Kind::blast:
        return shockOpacities(rho);
    case Kind::marshak:
        return kMarshakOpacities;
    case Kind::equilibrium:
    case Kind::gaussian:
        return kGaussianOpacities;
    case Kind::front:
        return {};
    case Kind::radiation:
        return {10, 40, 30};
    case Kind::suOlson:
        return {1, 1, 0, true};
    case Kind::sphere:
    case Kind::wave:
    case Kind::tube:
    case Kind::pulse:
    case Kind::dust: {
        double const chi = kind_ == Kind::wave ? extinction_ : extinction_ * rho / densityUnit;
        return {chi, chi, 0};
    }
    }
    throw std::logic_error("Unknown Cartesian opacity law");
}

Boundary Setup::boundary(int axis, int side) const {
    if (!radial && axis != 0)
        return Boundary::periodic;
    switch (kind_) {
    case Kind::marshak:
        return Boundary::marshak;
    case Kind::suOlson:
        return Boundary::reflect;
    case Kind::subcritical:
    case Kind::supercritical:
        return side < 0 ? Boundary::reflect : Boundary::fixed;
    case Kind::tube:
    case Kind::equilibrium:
        return Boundary::fixed;
    case Kind::blast:
        return Boundary::outflow;
    case Kind::heating:
    case Kind::cooling:
    case Kind::sphere:
    case Kind::dust:
        return Boundary::vacuum;
    default:
        return Boundary::periodic;
    }
}

double Setup::bath(int side) const {
    return side < 0 ? 4 : 1.e-12;
}

}    // namespace problems::volume
