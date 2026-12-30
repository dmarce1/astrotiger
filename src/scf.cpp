#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <memory>
#include <span>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

#include "scf.hpp"
#include "scf_cells.hpp"
#include "scf_flow.hpp"
#include "scf_mesa.hpp"
#include "scf_newton.hpp"
#include "scf_structure.ipp"

namespace scf {

std::array<double, 3> Model::velocity(double x, double y, double z) const {
    auto const& a = star[star[1].mass > 0 && x > l1.x];
    std::array<double, 3> v{-omega * y, omega * (x - axis), 0};
    if (a.flow) {
        auto const u = a.flow->relative(x, y, z, omega);
        for (int d = 0; d < 3; ++d)
            v[d] += u[d];
    }
    return v;
}

double Model::level(double x, double y, double z) const {
    auto const& a = star[star[1].mass > 0 && x > l1.x];
    return a.constant + (a.flow ? a.flow->correction(x, y, z, omega) : 0.);
}

double Model::primaryFraction(int i) const {
    if (i < 0 || i >= width)
        throw std::out_of_range("SCF slab index");
    if (!star[1].mass)
        return 1;
    return detail::Geometry((i + .5 - width / 2) * spacing, spacing, l1.x).left;
}

CellState Model::state(int i, int j, int k) const {
    if (i < 0 || i >= width || j < 0 || j >= width || k < 0 || k >= width)
        throw std::out_of_range("SCF cell index");
    if (reflectedX)
        i = std::min(i, width - 1 - i);
    auto const idx =
        (std::size_t(i) * width + std::max(j, width - 1 - j)) * width + std::max(k, width - 1 - k);
    double const rho = density.at(idx);
    if (!rho)
        return {};
    auto const it = std::lower_bound(averages.begin(), averages.end(), idx,
        [](Average const& avg, std::size_t key) { return avg.index < key; });
    if (it != averages.end() && it->index == idx)
        return {it->enthalpy, it->pressure, false};
    auto const& eos = star[component(i)].eos;
    return {eos.enthalpy(rho), eos.pressure(rho), eos.core(rho)};
}

namespace {
    using detail::Geometry;
    using detail::Measure;
    using detail::Vec;
    using Pair = std::array<double, 2>;

    bool commonBarotrope(Parameters const& p) {
        return p.contact > 0 && !p.star[0].coreIndex && !p.star[1].coreIndex;
    }

    bool useCentralH(Star const& s) {
        return s.coreIndex || !s.mesaProfile.empty();
    }
    bool sameProfile(Star const& a, Star const& b) {
        return a.mesaProfile == b.mesaProfile && a.mesaCoreRadius == b.mesaCoreRadius &&
            a.mesaParticle == b.mesaParticle && a.mesaRotation == b.mesaRotation &&
            a.mesaMass == b.mesaMass;
    }
    bool symmetric(Parameters const& p) {
        auto const &a = p.star[0], &b = p.star[1];
        return !p.binary ||
            (!p.star[0].mesaRotation && !p.star[1].mesaRotation && !p.freeMassRatio &&
                p.massRatio == 1 && a.index == b.index && sameProfile(a, b) &&
                a.coreIndex == b.coreIndex && a.densityJump == b.densityJump &&
                (!a.coreIndex || a.interface == b.interface) && (p.contact || a.fill == b.fill));
    }

    void validate(
        int n, double length, double mass, Parameters const& p, gravity::Options const& g) {
        if (n < 16 || (n & (n - 1)) || !positive(length) || !positive(mass) ||
            !positive(g.gravitationalConstant) || g.dimensions != 3 || g.hermiteDegree ||
            g.boundary == gravity::Boundary::periodic)
            throw std::invalid_argument("SCF requires isolated scalar 3D gravity, power-of-two "
                                        "width >= 16 and positive length, mass and G");
        if (!(p.relaxation > 0 && p.relaxation <= 1 && p.tolerance > 0 && p.tolerance < 1 &&
                p.maxIterations > 0 && p.size > 0 && p.size < 0.5 && p.size * n >= 4))
            throw std::invalid_argument(
                "Invalid SCF iteration controls or unresolved stellar size");
        check(p.star[0]);
        if ((p.star[0].mesaRotation || p.star[1].mesaRotation) &&
            (p.axisRatio != 1 || p.contact || (!p.binary && p.star[1].mesaRotation)))
            throw std::invalid_argument(
                "MESA rotation sets the shape and requires a single or detached model");
        if (!p.binary) {
            if (p.freeMassRatio || p.contact != 0 || !(p.axisRatio > 0 && p.axisRatio <= 1) ||
                p.massRatio != 1)
                throw std::invalid_argument(
                    "Single SCF star needs 0 < axisRatio <= 1 and no binary");
            return;
        }
        check(p.star[1]);
        if (p.star[0].mesaRotation || p.star[1].mesaRotation) {
            if (!(p.flowTolerance > 0 && p.flowTolerance < 1 && p.star[0].fill < 1 &&
                    p.star[1].fill < 1))
                throw std::invalid_argument(
                    "Rotating MESA binaries need detached fills and 0 < flowTolerance < 1");
        }
        if (!(p.massRatio > 0 && p.massRatio <= 1 && p.contact >= 0 && p.contact <= 1 &&
                p.axisRatio == 1))
            throw std::invalid_argument(
                "SCF binary requires 0 < massRatio <= 1 and 0 <= contact <= 1");
        if (p.contact) {
            if (!sameProfile(p.star[0], p.star[1]))
                throw std::invalid_argument("Shared SCF envelope requires identical MESA profiles, "
                                            "core cuts and particle settings");
            if (p.star[0].index != p.star[1].index)
                throw std::invalid_argument("Shared SCF envelope requires a common index");
            if (!p.freeMassRatio && !symmetric(p) && !commonBarotrope(p) &&
                !(p.star[1].coreIndex > p.star[1].index))
                throw std::invalid_argument("Asymmetric composite contact requires a secondary "
                                            "core with coreIndex > index");
        } else {
            if (p.freeMassRatio)
                throw std::invalid_argument("Free SCF mass ratio requires a shared envelope");
            for (auto const& s : p.star)
                if (!(s.fill > 0 && s.fill <= 1))
                    throw std::invalid_argument("SCF binary requires 0 < fill <= 1");
        }
    }

    double square(double x) {
        return x * x;
    }

    // Tensor cubic interpolation on the axis. The two transverse coordinates
    // are halfway between centers. Reflection reduces their 16 samples to 4.
    double axisValue(gravity::Solver const& g, int m, int i, bool polar = false) {
        auto const at = [&](int j, int k) {
            return polar ? g.potential(j, k, i) : g.potential(i, j, k);
        };
        return (81 * at(m, m) - 9 * (at(m + 1, m) + at(m, m + 1)) + at(m + 1, m + 1)) / 64;
    }

    double interpolate(gravity::Solver const& g, int m, double r, bool polar = false) {
        double const u = r + m - 0.5;
        int const i = std::clamp(static_cast<int>(u), 1, 2 * m - 3);
        double const t = u - i;
        auto const f = [&](int offset) { return axisValue(g, m, i + offset, polar); };
        return ((1 - t) * (2 - t) * (3 * (1 + t) * f(0) - t * f(-1)) +
                   t * (1 + t) * (3 * (2 - t) * f(1) - (1 - t) * f(2))) /
            6;
    }

    // Three-point vertex of an extremum on the line of centers.
    Saddle extremum(std::vector<double> const& v, int lo, int hi, double h, bool maximum) {
        int const n = static_cast<int>(v.size());
        if (lo < 0 || lo >= hi || hi > n)
            throw std::runtime_error("Unresolved SCF line of centers");
        int const i =
            static_cast<int>((maximum ? std::max_element(v.begin() + lo, v.begin() + hi) :
                                        std::min_element(v.begin() + lo, v.begin() + hi)) -
                v.begin());
        if (i == 0 || i == n - 1)
            throw std::runtime_error("SCF saddle outside grid, decrease scf.size");
        double const a = v[i - 1], b = v[i], c = v[i + 1];
        double const curvature = 2 * b - a - c;
        if (maximum ? !(b >= a && b >= c && curvature > 0) : !(b <= a && b <= c && curvature < 0))
            throw std::runtime_error("SCF requires two resolved potential wells and three saddles");
        double const delta = (c - a) / (2 * curvature);
        return {(i + 0.5 - n / 2 + delta) * h, b + (c - a) * delta / 4};
    }

    struct Iteration {
        int n, m;
        double h, volume, size, mass, gm, G;
        bool particles = false;
        Parameters p;
        bool mirror;
        int end, count;
        Pair target, center{};
        double trialRatio = 1;
        Model model;
        detail::Physical const* physical;
        gravity::Solver gravity;
        std::vector<double> line;

        Iteration(int width, double length, double totalMass, Parameters const& params,
            gravity::Options const& g, detail::Physical const* fixed = nullptr)
          : n(width)
          , m(n / 2)
          , h(length / n)
          , volume((params.binary ? 4 : 8) * h * h * h)
          , size(length * params.size)
          , mass(totalMass)
          , gm(g.gravitationalConstant * mass)
          , G(g.gravitationalConstant)
          , p(params)
          , mirror(symmetric(p))
          , end(mirror ? m : n)
          , count(p.binary && !mirror ? 2 : 1)
          , target{p.binary ? mass / (1 + p.massRatio) : mass,
                p.binary ? mass * p.massRatio / (1 + p.massRatio) : 0}
          , physical(fixed)
          , gravity(n, length, g)
          , line(n) {
            for (int s = 0; s < count; ++s) {
                if (p.star[s].mesaProfile.empty())
                    continue;
                auto& e = model.star[s].eos;
                if (physical) {
                    e.index = p.star[s].index;
                    e.amplitude = 1;
                    e.mesa = physical->profile[s];
                } else if (s && sameProfile(p.star[0], p.star[s]))
                    e = model.star[0].eos;
                else
                    e = Structure::make(p.star[s], 1., 1.);
            }
            model.width = n;
            model.spacing = h;
            model.density.resize(std::size_t(n) * n * n);
            center = {-size * target[1] / mass, size * target[0] / mass};
            model.l1.x = (center[0] + center[1]) / 2;
            // Positions are fixed in the corotating frame. The orbital
            // axis follows the combined gas+particle barycenter.
            for (int s = 0; s < (p.binary ? 2 : 1); ++s) {
                if (!p.star[s].mesaParticle)
                    continue;
                auto const& mesa = model.star[mirror ? 0 : s].eos.mesa;
                auto& point = model.star[s].particle;
                point = {target[s] * mesa->particleMassFraction(), center[s],
                    .5 * p.star[s].mesaCoreRadius * seedRadius(s)};
                if (!(positive(point.mass) && point.mass < target[s] && positive(point.softening)))
                    throw std::invalid_argument("Invalid MESA particle mass or softening");
                particles = true;
            }
        }

        double seedRadius(int s) const {
            if (physical)
                return physical->radius[s];
            return p.binary ? .38 * size * std::cbrt(2 * target[s] / mass) : size;
        }

        Pair gasTarget() const {
            return {
                target[0] - model.star[0].particle.mass, target[1] - model.star[1].particle.mass};
        }
        double gasMass() const {
            return mass - model.star[0].particle.mass - model.star[1].particle.mass;
        }
        double centroid(Measure const& t, int s) const {
            auto const& pt = model.star[s].particle;
            if (!pt.mass)
                return t.moment[s] / t.sum[s];
            return (t.moment[s] * volume + pt.mass * pt.x) / (t.sum[s] * volume + pt.mass);
        }
        double massRatio(Measure const& raw) const {
            if (!particles)
                return raw.ratio();
            double const dm = gasMass() / raw.total();
            return (dm * raw.sum[1] + model.star[1].particle.mass) /
                (dm * raw.sum[0] + model.star[0].particle.mass);
        }
        double pointPotential(double X, double yz2) const {
            double phi = 0;
            for (auto const& star : model.star) {
                auto const& pt = star.particle;
                if (pt.mass)
                    phi += pt.potential(std::sqrt(square(X - pt.x) + yz2), G);
            }
            return phi;
        }
        double singlePotential(double r, bool polar = false) const {
            return interpolate(gravity, m, r / h, polar) +
                model.star[0].particle.potential(std::abs(r), G);
        }

        double x(int i) const {
            return (i + 0.5 - m) * h;
        }

        std::size_t cell(int i, int j, int k) const {
            return (std::size_t(i) * n + j) * n + k;
        }

        int side(int i) const {
            return p.binary && x(i) > model.l1.x;
        }

        // Compute only a quadrant (octant for a single star or twins). Reflect
        // the source exactly, avoiding growth of an antisymmetric contact mode.
        void reflect(std::span<double> rho) const {
            for (int i = 0; i < end; ++i) {
                for (int j = m; j < n; ++j) {
                    auto const row = rho.begin() + cell(i, j, 0);
                    std::reverse_copy(row + m, row + n, row);
                }
                for (int j = 0; j < m; ++j)
                    std::copy_n(
                        rho.begin() + cell(i, n - j - 1, 0), n, rho.begin() + cell(i, j, 0));
                if (mirror)
                    std::copy_n(rho.begin() + cell(i, 0, 0), std::size_t(n) * n,
                        rho.begin() + cell(n - i - 1, 0, 0));
            }
        }

        void seed() {
            // Stiff contact stars have broad, nearly flat interiors. Start
            // close enough for the seed to have a resolved neck.
            bool const broad = p.freeMassRatio && p.star[0].index < 1;
            if (broad) {
                for (auto& z : center)
                    z *= .8;
                model.l1.x = (center[0] + center[1]) / 2;
            }
            Pair normal{};
            auto& rho = model.density;
            for (int i = 0; i < end; ++i) {
                int const s = side(i);
                double const radius =
                    broad ? .5 * size * std::cbrt(2 * target[s] / mass) : seedRadius(s);
                for (int j = m; j < n; ++j)
                    for (int k = m; k < n; ++k) {
                        double const r2 =
                            square(x(i) - center[s]) + square(x(j)) + square(x(k) / p.axisRatio);
                        double const z = std::max(0., 1 - r2 / square(radius));
                        auto const& mesa = model.star[s].eos.mesa;
                        double const profile = mesa ? mesa->seed(std::sqrt(r2) / radius) :
                            broad                   ? std::pow(z, p.star[0].index) :
                                                      z * z * z;
                        rho[cell(i, j, k)] = profile;
                        normal[s] += profile;
                    }
            }
            for (int i = 0; i < end; ++i) {
                int const s = side(i);
                if (!positive(normal[s]))
                    throw std::runtime_error("Unresolved SCF seed");
                double const scale = gasTarget()[s] / (volume * normal[s]);
                for (int j = m; j < n; ++j)
                    for (int k = m; k < n; ++k)
                        rho[cell(i, j, k)] *= scale;
            }
        }

        Geometry split(int i) const {
            return Geometry(x(i), h, mirror ? x(end) : model.l1.x);
        }

        // The same weights must be used to normalize, measure, and report
        // both components. Centroids use the centers of the cut subvolumes.
        Measure measure(std::span<double const> rho) const {
            Measure result;
            for (int i = 0; i < end; ++i) {
                double slice = 0;
                for (int j = m; j < n; ++j)
                    for (int k = m; k < n; ++k)
                        slice += rho[cell(i, j, k)];
                result.add(slice, split(i));
            }
            return result;
        }

#include "scf_rotation.ipp"

        Pair levels() {
            auto &a = model.star[0], &b = model.star[1];
            if (!p.binary) {
                double const equator = singlePotential(size);
                if (p.star[0].mesaRotation) {
                    rotation(0);
                    a.constant = equator - a.flow->correction(size, 0, 0, 0);
                    return {a.constant - singlePotential(0), 0};
                }
                a.constant = p.axisRatio == 1 ? equator : singlePotential(p.axisRatio * size, true);
                double const w2 = 2 * (equator - a.constant) / square(size);
                if (!(w2 >= 0))
                    throw std::runtime_error("SCF star requires nonnegative squared rotation");
                model.omega = std::sqrt(w2);
                return {a.constant - singlePotential(0), 0};
            }
            // Marcello et al. (2021), section 4.1. Fix orbital angular momentum
            // per reduced mass, moving the rotation axis with the barycenter.
            double const separation = center[1] - center[0];
            if (!(separation > 4 * h))
                throw std::runtime_error("Unresolved SCF binary separation");
            model.axis = mirror ? 0 : (target[0] * center[0] + target[1] * center[1]) / mass;
            model.omega = std::sqrt(gm * size) / square(separation);
            for (int i = 0; i < n; ++i)
                line[i] = axisValue(gravity, m, i) + (particles ? pointPotential(x(i), 0) : 0.) -
                    0.5 * square(model.omega * (x(i) - model.axis));
            // L1 is the local crest between the wells. At deep contact
            // the potential at a mass centroid may be higher than L1.
            std::array<Saddle, 5> extrema{};
            int found = 0;
            for (int i = 1; i + 1 < n; ++i) {
                bool const high = line[i] > line[i - 1] && line[i] >= line[i + 1];
                bool const low = line[i] < line[i - 1] && line[i] <= line[i + 1];
                if (!high && !low)
                    continue;
                if (found == 5 || high != (found % 2 == 0))
                    throw std::runtime_error("Invalid SCF sequence of orbital extrema");
                extrema[found++] = extremum(line, i, i + 1, h, high);
            }
            if (found != 5)
                throw std::runtime_error("SCF needs two wells and three resolved saddles");
            model.l3 = extrema[0];
            model.l1 = extrema[2];
            model.l2 = extrema[4];
            if (mirror)
                model.l1.x = 0;
            // A compact particle can lie between line samples. Evaluate
            // its well directly to avoid interpolating the steep spline.
            auto const well = [&](int s) {
                auto const& pt = model.star[s].particle;
                double const value = extrema[1 + 2 * s].potential;
                if (!pt.mass)
                    return value;
                if (!(s ? pt.x > model.l1.x : pt.x < model.l1.x))
                    throw std::runtime_error("SCF particle crossed L1");
                return std::min(value,
                    interpolate(gravity, m, pt.x / h) + pointPotential(pt.x, 0) -
                        .5 * square(model.omega * (pt.x - model.axis)));
            };
            double const ca = well(0), cb = well(1);
            double const inner = model.l1.potential;
            double const outer = std::min(model.l2.potential, model.l3.potential);
            if (!(inner < outer && inner > ca && inner > cb && center[0] < model.l1.x &&
                    model.l1.x < center[1]))
                throw std::runtime_error("Invalid SCF Roche geometry");
            if (p.contact)
                a.constant = b.constant = std::lerp(inner, outer, p.contact);
            else {
                a.constant = std::lerp(ca, inner, p.star[0].fill);
                b.constant = std::lerp(cb, inner, p.star[1].fill);
            }
            for (int s = 0; s < count; ++s)
                if (p.star[s].mesaRotation)
                    rotation(s);
            return {a.constant - ca, b.constant - cb};
        }

        std::size_t index(int i, int j, int k) const {
            return (std::size_t(i) * m + (j - m)) * m + (k - m);
        }

        std::size_t cells() const {
            return std::size_t(end) * m * m;
        }
        double unit() const {
            return gm / (n * h);
        }
        double weight() const {
            return std::sqrt(double(cells()));
        }

        // Use signed enthalpies, including neighboring vacuum cells. Only
        // the independent octant or quadrant enters the Newton vector.
        Vec field() {
            auto source = gravity.scalarSource();
            for (int i = 0; i < end; ++i)
                for (int j = m; j < n; ++j)
                    std::copy_n(
                        model.density.begin() + cell(i, j, m), m, source.begin() + cell(i, j, m));
            reflect(source);
            if (gravity.solve(source).outsideExpansion)
                throw std::runtime_error("SCF mass outside multipole expansion, reduce scf.size");
            Pair const central = levels();
            Vec u;
            u.reserve(cells() + 5);
            for (int i = 0; i < end; ++i) {
                double const constant = model.star[side(i)].constant;
                for (int j = m; j < n; ++j) {
                    auto const row = gravity.potentialRow(i, j);
                    double const level = constant +
                        .5 * square(model.omega) * (square(x(i) - model.axis) + square(x(j)));
                    if (auto const& flow = model.star[side(i)].flow) {
                        double const work = p.binary ? 0. : flow->correction(x(i), x(j), 0, 0);
                        for (int k = m; k < n; ++k) {
                            double const point =
                                particles ? pointPotential(x(i), square(x(j)) + square(x(k))) : 0.;
                            double const correction =
                                p.binary ? flow->correction(x(i), x(j), x(k), model.omega) : work;
                            u.push_back((level - row[k] - point + correction) / unit());
                        }
                    } else if (particles) {
                        for (int k = m; k < n; ++k)
                            u.push_back((level - row[k] -
                                            pointPotential(x(i), square(x(j)) + square(x(k)))) /
                                unit());
                    } else {
                        for (int k = m; k < n; ++k)
                            u.push_back((level - row[k]) / unit());
                    }
                }
            }
            // Scale positional unknowns in units of box length.
            double const scale = weight() / (n * h);
            u.push_back(10 * scale * model.l1.x);
            u.push_back(scale * model.l3.x);
            u.push_back(scale * model.l2.x);
            for (int s = 0; s < 2; ++s)
                u.push_back(useCentralH(p.star[s]) ? central[s] * weight() / unit() : 0.);
            return u;
        }

        struct Profile {
            double value;
            detail::Gradient gradient;
            double fraction;
            bool averaged;

            double mesaMean(Structure const& e, bool pressure) const {
                return fraction * mesaAverage(e, value, gradient, pressure);
            }
            double moment(double exponent) const {
                return fraction * detail::average(value, gradient, exponent);
            }
        };

        Profile profile(Vec const& u, int i, int j, int k, Structure const& eos) const {
            auto const t = index(i, j, k);
            double const value = u[t] * unit();
            // Keep the sharp core prescription. In particular never invert a
            // cell average in the density gap of a bipolytropic interface.
            Profile const point{value, {}, 1, false};
            if (eos.coreIndex && value > eos.interfaceH)
                return point;
            auto const dx = [&](int l) {
                if (l < 0 || l >= end)
                    return u[t];
                double const jump = model.star[side(i)].constant - model.star[side(l)].constant;
                return u[index(l, j, k)] + jump / unit();
            };
            detail::Gradient g{.5 * unit() * (dx(i + 1) - dx(i - 1)),
                .5 * unit() * ((j == n - 1 ? u[t] : u[t + m]) - (j == m ? u[t] : u[t - m])),
                .5 * unit() * ((k == n - 1 ? u[t] : u[t + 1]) - (k == m ? u[t] : u[t - 1]))};
            double const span = .5 * (std::abs(g[0]) + std::abs(g[1]) + std::abs(g[2]));
            if (value <= -span)
                return {0, {}, 0, false};
            double const lo = p.binary ? std::max(-.5, (model.l3.x - x(i)) / h) : -.5;
            double const hi = p.binary ? std::min(.5, (model.l2.x - x(i)) / h) : .5;
            if (hi <= lo)
                return {0, {}, 0, false};
            // For regular envelopes return continuously to midpoint sampling
            // inside the surface. Never taper a cut cell or a singular slope.
            if (eos.index >= 1 && value >= span && hi - lo == 1) {
                if (value >= 1.25 * span)
                    return point;
                for (auto& slope : g)
                    slope *= 5 - 4 * value / span;
            }
            double const shifted = value + .5 * (lo + hi) * g[0];
            g[0] *= hi - lo;
            return {shifted, g, hi - lo, true};
        }

        // Materialize a dimensionless signed enthalpy vector as unscaled
        // density. Outward rays terminate at their first vacuum gap.
        Measure invert(Vec const& u, std::span<double> rho) {
            auto const t = cells();
            double const du = unit() / weight();
            if (p.freeMassRatio &&
                ((useCentralH(p.star[0]) && !positive(u[t + 3])) ||
                    (useCentralH(p.star[1]) && !positive(u[t + 4]))))
                throw std::runtime_error("Invalid SCF central enthalpy trial");
            for (int s = 0; s < count; ++s) {
                auto& a = model.star[s];
                double const central = useCentralH(p.star[s]) ? u[t + 3 + s] * du : 1.;
                if (a.eos.mesa) {
                    // Keep one pressure law on both sides of the neck.
                    double const common = std::max(u[t + 3], u[t + 4]) * du;
                    a.eos.mesa->setScale(a.eos, physical ?
                        a.eos.mesa->enthalpyUnit() / physical->energyUnit :
                        (p.contact ? common : central));
                } else {
                    a.eos = Structure::make(p.star[s], central, 1.);
                }
            }
            Measure raw;
            for (int i = 0; i < end; ++i) {
                auto const& e = model.star[side(i)].eos;
                bool inside = p.binary ? x(i) + .5 * h > model.l3.x && x(i) - .5 * h < model.l2.x :
                                         std::abs(x(i)) - .5 * h < size;
                double slice = 0;
                for (int j = m; j < n; ++j) {
                    int k = m;
                    if (inside) {
                        for (; k < n; ++k) {
                            auto const pr = profile(u, i, j, k, e);
                            double const d = !pr.averaged ? e.density(pr.value) :
                                e.mesa                    ? pr.mesaMean(e, false) :
                                                            pr.moment(e.index);
                            if (!d)
                                break;
                            if (!positive(d))
                                throw std::runtime_error("Invalid SCF density trial");
                            rho[cell(i, j, k)] = d;
                            slice += d;
                        }
                        inside = k != m;
                        if (k == n || (inside && (i == 0 || i == n - 1 || j == n - 1)))
                            throw std::runtime_error("SCF surface reached the box boundary");
                    }
                    std::fill_n(rho.begin() + cell(i, j, k), n - k, 0.);
                }
                raw.add(slice, split(i));
            }
            for (int s = 0; s < count; ++s)
                if (!positive(raw.sum[s]))
                    throw std::runtime_error("SCF component has no bound mass");
            return raw;
        }

        void checkNeck() const {
            if (!p.contact)
                return;
            for (int s = 0; s < count; ++s) {
                auto const& a = model.star[s];
                if (a.eos.coreIndex && a.eos.interfaceH <= a.constant - model.l1.potential)
                    throw std::runtime_error("SCF core would cross the shared neck");
            }
        }

        double amplitude(Measure const& raw) const {
            double const A = gasMass() / (volume * raw.total());
            if (!positive(A))
                throw std::runtime_error("Invalid SCF density normalization");
            return A;
        }
        double factor(int i, Pair scale) const {
            return std::lerp(scale[1], scale[0], split(i).left);
        }

#include "scf_physical.ipp"

        bool step(bool warm = false) {
            auto const u = field();
            auto trial = gravity.scalarSource();
            auto const raw = invert(u, trial);
            checkNeck();
            Pair scale = mirror ? Pair{gasTarget()[0] / (volume * raw.total()), 0} :
                                  raw.scales(gasTarget(), volume);
            double mismatch = 0;
            if (physical) {
                mismatch = adjustSurface(scale);
            } else if (!mirror && commonBarotrope(p)) {
                trialRatio = massRatio(raw);
                mismatch = std::abs(trialRatio / p.massRatio - 1);
                if (mismatch <= p.tolerance)
                    scale[0] = scale[1] = amplitude(raw);
            } else if (p.contact && !mirror && !warm) {
                double const ratio = scale[0] / scale[1];
                mismatch = std::abs(ratio - 1);
                auto& f = p.star[1].interface;
                f = std::clamp(f * std::pow(ratio, .25 * p.relaxation), .001, .999);
                if (mismatch <= p.tolerance)
                    scale[0] = scale[1] = amplitude(raw);
            }
            if (p.binary)
                for (auto const& a : model.star)
                    if (a.flow)
                        mismatch = std::max(mismatch, a.flow->stretchError);
            model.defect = warm ? 0 : mismatch;
            mix(scale, trial);
            if (model.defect > p.tolerance || warm)
                return false;
            finish(scale, trial, u);
            return true;
        }

        void mix(Pair scale, std::span<double const> trial) {
            // Depth-one Anderson mixing (Walker and Ni, 2011). Store the
            // previous residual and damped update in two unused quadrants
            // of the output buffer. Limit extrapolation near surface changes.
            double numerator = 0, denominator = 0;
            auto& data = model.density;
            if (p.binary && model.iterations > 1) {
                for (int i = 0; i < end; ++i) {
                    double const a = factor(i, scale);
                    for (int j = m; j < n; ++j)
                        for (int k = m; k < n; ++k) {
                            auto const l = cell(i, j, k);
                            double const r = trial[l] * a - data[l];
                            double const d = data[l - m] - r;
                            numerator += r * d;
                            denominator += d * d;
                        }
                }
            }
            double const beta =
                denominator > 0 ? std::clamp(numerator / denominator, -0.5, 10.) : 0;
            Measure updated;
            Pair defect{};
            for (int i = 0; i < end; ++i) {
                double const a = factor(i, scale);
                double error = 0;
                double slice = 0;
                for (int j = m; j < n; ++j)
                    for (int k = m; k < n; ++k) {
                        auto const index = cell(i, j, k);
                        double const proposed = trial[index] * a;
                        double& rho = data[index];
                        double const r = proposed - rho;
                        error += std::abs(r);
                        double const relaxed = rho + p.relaxation * r;
                        if (!p.binary) {
                            rho = relaxed;
                            slice += rho;
                            continue;
                        }
                        double& last = data[cell(i, j - m, k)];
                        rho = std::max(0., relaxed + beta * (relaxed - last));
                        last = relaxed;
                        data[index - m] = r;
                        slice += rho;
                    }
                auto const g = split(i);
                updated.add(slice, g);
                defect[0] += g.left * error;
                defect[1] += g.right * error;
            }
            for (int s = 0; s < count; ++s) {
                if (!positive(updated.sum[s]) || !std::isfinite(defect[s]))
                    throw std::runtime_error("SCF iteration lost a component");
                center[s] = centroid(updated, s);
                model.defect = std::max(model.defect, defect[s] * volume / gasTarget()[s]);
            }
            if (mirror)
                center[1] = -center[0];
        }

#include "scf_finish.ipp"

        // Conservative second-order prolongation of cell averages. Minmod
        // keeps each of the eight children nonnegative, even at the surface.
        void restart(Model const& old) {
            int const d = old.width;
            if ((d != n && d != m) || old.density.size() != std::size_t(d) * d * d ||
                !(std::abs(old.spacing * d / (h * n) - 1) < 1.e-12 &&
                    std::abs(old.l1.x) < .5 * n * h))
                throw std::invalid_argument("Invalid SCF continuation grid or L1 plane");
            for (double v : old.density)
                if (!(v >= 0 && std::isfinite(v)))
                    throw std::invalid_argument("Invalid SCF continuation density");
            auto const at = [&](int i, int j, int k) {
                return old
                    .density[(std::size_t(std::clamp(i, 0, d - 1)) * d + std::clamp(j, 0, d - 1)) *
                            d +
                        std::clamp(k, 0, d - 1)];
            };
            for (int i = 0; i < n; ++i)
                for (int j = m; j < n; ++j)
                    for (int k = m; k < n; ++k) {
                        int const a = i / 2, b = j / 2, c = k / 2;
                        double const v = at(a, b, c);
                        auto const slope = [&](double l, double r, int pos) {
                            l = v - l;
                            r -= v;
                            return l * r > 0 ?
                                std::copysign(std::min(std::abs(l), std::abs(r)), l) *
                                    (pos % 2 ? .25 : -.25) :
                                0.;
                        };
                        model.density[cell(i, j, k)] = d == n ? at(i, j, k) :
                                                                v +
                                (slope(at(a - 1, b, c), at(a + 1, b, c), i) +
                                    slope(at(a, b - 1, c), at(a, b + 1, c), j) +
                                    slope(at(a, b, c - 1), at(a, b, c + 1), k));
                    }
            model.l1.x = old.l1.x;
        }

        void centers() {
            auto const t = measure(model.density);
            if (!positive(t.sum[0]) || !positive(t.sum[1]) ||
                !(std::abs(t.total() * volume / gasMass() - 1) < 1.e-9))
                throw std::runtime_error("Invalid mass in SCF continuation");
            for (int s = 0; s < 2; ++s) {
                target[s] = t.sum[s] * volume + model.star[s].particle.mass;
                center[s] = centroid(t, s);
            }
        }

        // Free q uses a single global normalization on every Newton map.
        // The central enthalpies also enter the vector for composite models.
        Vec proposal(Vec const& u) {
            auto const t = cells();
            double const dx = n * h / weight();
            model.l1.x = u[t] * dx / 10;
            model.l3.x = u[t + 1] * dx;
            model.l2.x = u[t + 2] * dx;
            if (!(model.l3.x < model.l1.x && model.l1.x < model.l2.x))
                throw std::runtime_error("Unordered SCF saddles");
            auto& rho = model.density;
            double const A = amplitude(invert(u, rho));
            for (int i = 0; i < n; ++i)
                for (int j = m; j < n; ++j)
                    for (int k = m; k < n; ++k)
                        rho[cell(i, j, k)] *= A;
            centers();
            double const oldPlane = model.l1.x;
            auto next = field();
            auto trial = gravity.scalarSource();
            auto const raw = invert(next, trial);
            checkNeck();
            double const a = amplitude(raw);
            Pair defect{};
            for (int i = 0; i < n; ++i) {
                auto const g = split(i);
                double error = 0;
                for (int j = m; j < n; ++j)
                    for (int k = m; k < n; ++k) {
                        auto const l = cell(i, j, k);
                        error += std::abs(a * trial[l] - rho[l]);
                    }
                defect[0] += g.left * error;
                defect[1] += g.right * error;
            }
            trialRatio = massRatio(raw);
            model.defect =
                std::max({defect[0] * volume / gasTarget()[0], defect[1] * volume / gasTarget()[1],
                    std::abs(trialRatio * target[0] / target[1] - 1),
                    std::abs(model.l1.x - oldPlane) / (n * h)});
            if (!std::isfinite(model.defect))
                throw std::runtime_error("Invalid SCF mass defect");
            return next;
        }

        bool freeRatio(Model const* initial) {
            if (initial)
                restart(*initial);
            else {
                // Use only the mass-constrained iteration to construct a seed.
                // No projected source participates in the Newton convergence test.
                seed();
                while (
                    p.star[0].index >= 1 && model.iterations < std::min(40, p.maxIterations / 2)) {
                    ++model.iterations;
                    step(true);
                    if (model.defect < 1.e-4)
                        break;
                }
                auto const scales = measure(model.density).scales(gasTarget(), volume);
                for (int i = 0; i < n; ++i) {
                    double const a = factor(i, scales);
                    for (int j = m; j < n; ++j)
                        for (int k = m; k < n; ++k)
                            model.density[cell(i, j, k)] *= a;
                }
            }
            centers();
            auto u = field();
            auto const residual = [&](Vec const& state) {
                auto out = proposal(state);
                for (std::size_t j = 0; j < out.size(); ++j)
                    out[j] = state[j] - out[j];
                return out;
            };
            auto r = proposal(u);
            while (model.iterations < p.maxIterations) {
                ++model.iterations;
                if (model.defect <= p.tolerance) {
                    // Re-solve gravity on the candidate itself. Keep the
                    // candidate's cuts, constants and rotation for the return
                    // value, rather than taking a further unchecked SCF step.
                    auto const l1 = model.l1, l2 = model.l2, l3 = model.l3;
                    auto const stars = model.star;
                    double const axis = model.axis, omega = model.omega;
                    proposal(r);
                    if (model.defect <= p.tolerance) {
                        model.l1 = l1;
                        model.l2 = l2;
                        model.l3 = l3;
                        model.star = stars;
                        model.axis = axis;
                        model.omega = omega;
                        auto trial = gravity.scalarSource();
                        double const a = amplitude(invert(r, trial));
                        finish({a, a}, trial, r);
                        return true;
                    }
                }
                if (model.iterations == p.maxIterations)
                    break;
                for (std::size_t j = 0; j < r.size(); ++j)
                    r[j] = u[j] - r[j];
                double const ref = detail::norm(r);
                auto const step = detail::correction(u, r, weight(), residual);
                double lambda = 1.;
                if (std::abs(step[cells()]) > .05 * weight())
                    lambda = .05 * weight() / std::abs(step[cells()]);
                for (int lineStep = 0;; ++lineStep) {
                    Vec trial = u;
                    detail::axpy(trial, lambda, step);
                    try {
                        // GMRES is done with r. Use it for the trial residual and
                        // keep the exact map and model together on acceptance.
                        auto next = proposal(trial);
                        for (std::size_t j = 0; j < r.size(); ++j)
                            r[j] = trial[j] - next[j];
                        if (detail::norm(r) < ref) {
                            u.swap(trial);
                            r.swap(next);
                            break;
                        }
                    } catch (std::runtime_error const&) {
                        // A full Newton step can temporarily lose one of the lobes.
                    }
                    if (lineStep == 12)
                        throw std::runtime_error("SCF Newton line search failed");
                    lambda *= .5;
                }
            }
            return false;
        }
    };
}    // namespace

Model detail::solvePhysical(int width, double totalMass, Parameters const& p,
    gravity::Options const& g, Physical const& physical) {
    validate(width, 1., totalMass, p, g);
    Iteration solution(width, 1., totalMass, p, g, &physical);
    solution.seed();
    for (int i = 1; i <= p.maxIterations; ++i) {
        solution.model.iterations = i;
        if (solution.step())
            return std::move(solution.model);
    }
    throw std::runtime_error("Physical MESA equilibrium did not converge, defect = " +
        std::to_string(solution.model.defect) + ". Check resolution and Roche-lobe overflow");
}

Model solve(int width, double length, double totalMass, Parameters const& parameters,
    gravity::Options gravity, Model const* initial) {
    validate(width, length, totalMass, parameters, gravity);
    if (initial && !parameters.freeMassRatio &&
        !(commonBarotrope(parameters) && !symmetric(parameters)))
        throw std::invalid_argument(
            "Continuation requires free q or asymmetric single-barotrope contact");
    Iteration solution(width, length, totalMass, parameters, gravity);
    auto& model = solution.model;
    if (parameters.freeMassRatio) {
        if (solution.freeRatio(initial))
            return std::move(model);
    } else {
        if (initial) {
            auto const target = solution.target;
            solution.restart(*initial);
            solution.centers();
            solution.target = target;
        } else {
            solution.seed();
        }
        for (int i = 0; i < parameters.maxIterations; ++i) {
            model.iterations = i + 1;
            if (solution.step())
                return std::move(model);
        }
    }
    std::ostringstream message;
    message.precision(12);
    message << "SCF did not converge, final defect = " << model.defect;
    if (!parameters.freeMassRatio && !solution.mirror && commonBarotrope(parameters))
        message << ", requested mass ratio = " << parameters.massRatio << ", common EOS predicts "
                << solution.trialRatio;
    throw std::runtime_error(message.str());
}

}    // namespace scf
