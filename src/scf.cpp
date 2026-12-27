#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

#include "scf.hpp"

namespace scf {

namespace {
    template <class T>
    T power(T x, double n) {
        if (n == 1.5)
            return x * std::sqrt(x);
        if (n == 1)
            return x;
        if (n == 3)
            return x * x * x;
        return std::pow(x, n);
    }

    // The amplitude can bring an out-of-range power back into range.
    // Keep the ordinary n <= 3 density loop in double precision.
    double scaledPower(double scale, double x, double n) {
        if (n <= 3 && x >= 0x1p-340 && x <= 0x1p340)
            return scale * power(x, n);
        return scale * power(static_cast<long double>(x), n);
    }

    double inversePower(double rho, double scale, double n) {
        if (rho >= 0x1p-500 && rho <= 0x1p500 && scale >= 0x1p-500 && scale <= 0x1p500)
            return power(rho / scale, 1 / n);
        return std::pow(static_cast<long double>(rho) / scale, 1.L / n);
    }

    bool positive(double x) {
        return x > 0 && std::isfinite(x);
    }

    void check(Star const& s) {
        if (!positive(s.index) || !(s.coreIndex >= 0 && std::isfinite(s.coreIndex)) ||
            !(s.densityJump >= 1 && std::isfinite(s.densityJump)) ||
            !(s.interface > 0 && s.interface < 1) || (!s.coreIndex && s.densityJump != 1))
            throw std::invalid_argument("SCF requires positive indices, 0 < interface < 1 and "
                                        "a density jump >= 1 only for bipolytropes");
    }
}    // namespace

Structure Structure::make(Star const& s, double centralH, double scale) {
    check(s);
    if (!positive(centralH) || !positive(scale))
        throw std::invalid_argument("SCF requires positive central enthalpy and amplitude");
    Structure e{s.index, s.coreIndex, scale};
    if (s.coreIndex) {
        e.interfaceH = s.interface * centralH;
        e.envelopeDensity = scaledPower(scale, e.interfaceH, s.index);
        e.coreDensity = s.densityJump * e.envelopeDensity;
        // P_i = rho_e H_i/(n_e+1) = rho_c h_ci/(n_c+1).
        e.coreH = (s.coreIndex + 1.L) * e.interfaceH / ((s.index + 1.L) * s.densityJump);
    }
    return e;
}

double Structure::density(double h) const {
    if (h <= 0)
        return 0;
    if (coreIndex && h > interfaceH) {
        // Form the ratio in extended range too, before the density scale
        // brings the polytropic power back into double range.
        if (coreH < 0x1p-500 || h > 0x1p500) {
            long double const delta = static_cast<long double>(h) - interfaceH;
            return coreDensity * power(1 + delta / coreH, coreIndex);
        }
        return scaledPower(coreDensity, 1 + (h - interfaceH) / coreH, coreIndex);
    }
    return scaledPower(amplitude, h, index);
}

double Structure::enthalpy(double rho) const {
    if (rho == 0)
        return 0;
    if (core(rho)) {
        if (rho < coreDensity)
            throw std::domain_error("Density inside the SCF core discontinuity");
        // The root itself may exceed double range before multiplying by coreH.
        if (coreDensity < 0x1p-500 || rho > 0x1p500 || coreIndex < 1) {
            long double const ratio = static_cast<long double>(rho) / coreDensity;
            return interfaceH + coreH * (std::pow(ratio, 1.L / coreIndex) - 1);
        }
        return interfaceH + coreH * (power(rho / coreDensity, 1 / coreIndex) - 1);
    }
    if (!(rho > 0))
        throw std::domain_error("Invalid SCF density");
    return inversePower(rho, amplitude, index);
}

double Structure::pressure(double rho) const {
    double const h = enthalpy(rho);
    long double const density = rho;
    return core(rho) ? density * (coreH + (h - interfaceH)) / (coreIndex + 1) :
                       density * h / (index + 1);
}

namespace {
    using Pair = std::array<double, 2>;

    bool commonPolytrope(Parameters const& p) {
        return p.contact > 0 && !p.star[0].coreIndex && !p.star[1].coreIndex;
    }

    bool symmetric(Parameters const& p) {
        auto const &a = p.star[0], &b = p.star[1];
        return !p.binary ||
            (p.massRatio == 1 && a.index == b.index && a.coreIndex == b.coreIndex &&
                a.densityJump == b.densityJump && (!a.coreIndex || a.interface == b.interface) &&
                (p.contact || a.fill == b.fill));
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
        if (!p.binary) {
            if (p.contact != 0 || !(p.axisRatio > 0 && p.axisRatio <= 1) || p.massRatio != 1)
                throw std::invalid_argument(
                    "Single SCF star needs 0 < axisRatio <= 1 and no binary");
            return;
        }
        check(p.star[1]);
        if (!(p.massRatio > 0 && p.massRatio <= 1 && p.contact >= 0 && p.contact < 1 &&
                p.axisRatio == 1))
            throw std::invalid_argument(
                "SCF binary requires 0 < massRatio <= 1 and 0 <= contact < 1");
        if (p.contact) {
            if (p.star[0].index != p.star[1].index)
                throw std::invalid_argument("Shared SCF envelope requires a common index");
            if (!symmetric(p) && !commonPolytrope(p) && !(p.star[1].coreIndex > p.star[1].index))
                throw std::invalid_argument("Asymmetric composite contact requires a secondary "
                                            "core with coreIndex > index");
        } else {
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
        double h, volume, size, mass, gm;
        Parameters p;
        bool mirror;
        int end, count;
        Pair target, center{};
        double trialRatio = 1;
        Model model;
        gravity::Solver gravity;
        std::vector<double> line;

        Iteration(int width, double length, double totalMass, Parameters const& params,
            gravity::Options const& g)
          : n(width)
          , m(n / 2)
          , h(length / n)
          , volume((params.binary ? 4 : 8) * h * h * h)
          , size(length * params.size)
          , mass(totalMass)
          , gm(g.gravitationalConstant * mass)
          , p(params)
          , mirror(symmetric(p))
          , end(mirror ? m : n)
          , count(p.binary && !mirror ? 2 : 1)
          , target{p.binary ? mass / (1 + p.massRatio) : mass,
                p.binary ? mass * p.massRatio / (1 + p.massRatio) : 0}
          , gravity(n, length, g)
          , line(n) {
            model.width = n;
            model.spacing = h;
            model.density.resize(std::size_t(n) * n * n);
            center = {-size * target[1] / mass, size * target[0] / mass};
            model.l1.x = (center[0] + center[1]) / 2;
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
            Pair normal{};
            auto& rho = model.density;
            for (int i = 0; i < end; ++i) {
                int const s = side(i);
                double const radius =
                    p.binary ? 0.38 * size * std::cbrt(2 * target[s] / mass) : size;
                for (int j = m; j < n; ++j)
                    for (int k = m; k < n; ++k) {
                        double const r2 =
                            square(x(i) - center[s]) + square(x(j)) + square(x(k) / p.axisRatio);
                        double const z = std::max(0., 1 - r2 / square(radius));
                        double const profile = z * z * z;
                        rho[cell(i, j, k)] = profile;
                        normal[s] += profile;
                    }
            }
            for (int i = 0; i < end; ++i) {
                int const s = side(i);
                if (!positive(normal[s]))
                    throw std::runtime_error("Unresolved SCF seed");
                double const scale = target[s] / (volume * normal[s]);
                for (int j = m; j < n; ++j)
                    for (int k = m; k < n; ++k)
                        rho[cell(i, j, k)] *= scale;
            }
        }

        Pair levels() {
            auto &a = model.star[0], &b = model.star[1];
            if (!p.binary) {
                double const equator = interpolate(gravity, m, size / h);
                a.constant = p.axisRatio == 1 ?
                    equator :
                    interpolate(gravity, m, p.axisRatio * size / h, true);
                double const w2 = 2 * (equator - a.constant) / square(size);
                if (!(w2 >= 0))
                    throw std::runtime_error("SCF star requires nonnegative squared rotation");
                model.omega = std::sqrt(w2);
                return {a.constant - interpolate(gravity, m, 0), 0};
            }
            // Marcello et al. (2021), section 4.1. Fix orbital angular momentum
            // per reduced mass, moving the rotation axis with the barycenter.
            double const separation = center[1] - center[0];
            if (!(separation > 4 * h))
                throw std::runtime_error("Unresolved SCF binary separation");
            model.axis = mirror ? 0 : (target[0] * center[0] + target[1] * center[1]) / mass;
            model.omega = std::sqrt(gm * size) / square(separation);
            for (int i = 0; i < n; ++i)
                line[i] =
                    axisValue(gravity, m, i) - 0.5 * square(model.omega * (x(i) - model.axis));
            int const left = m + static_cast<int>(std::floor(center[0] / h));
            int const right = m + static_cast<int>(std::floor(center[1] / h));
            model.l1 = extremum(line, left, right + 1, h, true);
            model.l3 = extremum(line, 0, left, h, true);
            model.l2 = extremum(line, right + 1, n, h, true);
            auto const cut = [&](Saddle saddle) {
                return m + static_cast<int>(std::round(saddle.x / h));
            };
            int const mid = cut(model.l1);
            double const ca = extremum(line, cut(model.l3), mid, h, false).potential;
            double const cb = extremum(line, mid, cut(model.l2), h, false).potential;
            double const inner = model.l1.potential;
            double const outer = std::min(model.l2.potential, model.l3.potential);
            if (!(inner < outer && inner > ca && inner > cb))
                throw std::runtime_error("Invalid SCF Roche geometry");
            if (p.contact)
                a.constant = b.constant = std::lerp(inner, outer, p.contact);
            else {
                a.constant = std::lerp(ca, inner, p.star[0].fill);
                b.constant = std::lerp(cb, inner, p.star[1].fill);
            }
            return {a.constant - ca, b.constant - cb};
        }

        bool step() {
            auto trial = gravity.scalarSource();
            for (int i = 0; i < end; ++i)
                for (int j = m; j < n; ++j)
                    std::copy_n(
                        model.density.begin() + cell(i, j, m), m, trial.begin() + cell(i, j, m));
            reflect(trial);
            if (gravity.solve(trial).outsideExpansion)
                throw std::runtime_error("SCF mass outside multipole expansion, reduce scf.size");
            Pair const central = levels();
            Pair normal{}, scale{};
            for (int s = 0; s < count; ++s) {
                auto& a = model.star[s];
                a.eos = Structure::make(p.star[s], central[s], 1);
                if (p.contact && a.eos.coreIndex &&
                    a.eos.interfaceH <= a.constant - model.l1.potential)
                    throw std::runtime_error("SCF core would cross the shared neck");
            }
            // Reuse the Poisson RHS for the trial density. At fixed x follow
            // the bound component outward from the axis, stopping at vacuum
            // before the centrifugal potential opens the exterior region.
            for (int i = 0; i < end; ++i) {
                int const s = side(i);
                auto const& a = model.star[s];
                bool inside =
                    p.binary ? x(i) > model.l3.x && x(i) < model.l2.x : std::abs(x(i)) <= size;
                for (int j = m; j < n; ++j) {
                    auto const row = gravity.potentialRow(i, j);
                    double const level = a.constant +
                        0.5 * square(model.omega) * (square(x(i) - model.axis) + square(x(j)));
                    int k = m;
                    if (inside) {
                        for (; k < n && row[k] < level; ++k) {
                            double const rho = a.eos.density(level - row[k]);
                            trial[cell(i, j, k)] = rho;
                            normal[s] += rho;
                        }
                        inside = k != m;
                        if (k == n || (inside && j == n - 1))
                            throw std::runtime_error("SCF surface reached the box boundary");
                    }
                    std::fill_n(trial.begin() + cell(i, j, k), n - k, 0.);
                }
            }
            for (int s = 0; s < count; ++s) {
                if (!positive(normal[s]))
                    throw std::runtime_error("SCF component has no bound mass");
                scale[s] = target[s] / (volume * normal[s]);
                if (!positive(scale[s]))
                    throw std::runtime_error("Invalid SCF density normalization");
            }
            double mismatch = 0;
            if (!mirror && commonPolytrope(p)) {
                // Project the intermediate Poisson sources onto the target masses
                // to suppress runaway transfer. One A cancels from the physical
                // mass ratio. Only a globally normalized proposal may converge.
                trialRatio = normal[1] / normal[0];
                mismatch = std::abs(trialRatio / p.massRatio - 1);
                if (mismatch <= p.tolerance) {
                    scale[0] = scale[1] = mass / (volume * (normal[0] + normal[1]));
                    if (!positive(scale[0]))
                        throw std::runtime_error("Invalid SCF common density normalization");
                }
            } else if (p.contact && !mirror) {
                // The secondary core boundary is free. Move it inward if the
                // primary envelope amplitude would give too much secondary mass.
                double const ratio = scale[0] / scale[1];
                mismatch = std::abs(ratio - 1);
                auto& f = p.star[1].interface;
                f = std::clamp(f * std::pow(ratio, 0.25 * p.relaxation), 0.001, 0.999);
                if (mismatch <= p.tolerance)
                    scale[1] = scale[0];
            }
            model.defect = mismatch;
            mix(scale, trial);
            if (model.defect > p.tolerance)
                return false;
            finish(scale, trial);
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
                    double const a = scale[side(i)];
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
            Pair moment{}, sum{}, defect{};
            for (int i = 0; i < end; ++i) {
                int const s = side(i);
                double slice = 0;
                for (int j = m; j < n; ++j)
                    for (int k = m; k < n; ++k) {
                        auto const index = cell(i, j, k);
                        double const proposed = trial[index] * scale[s];
                        double& rho = data[index];
                        double const r = proposed - rho;
                        defect[s] += std::abs(r);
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
                sum[s] += slice;
                moment[s] += x(i) * slice;
            }
            for (int s = 0; s < count; ++s) {
                if (!positive(sum[s]) || !std::isfinite(defect[s]))
                    throw std::runtime_error("SCF iteration lost a component");
                center[s] = moment[s] / sum[s];
                model.defect = std::max(model.defect, defect[s] * volume / target[s]);
            }
            if (mirror)
                center[1] = -center[0];
        }

        void finish(Pair scale, std::span<double const> trial) {
            // Return the unmixed EOS state, including exact vacuum and a sharp
            // density jump. The last gravity solve differs by at most the
            // reported relative source defect in the mass norm.
            for (int s = 0; s < count; ++s) {
                auto& e = model.star[s].eos;
                e.amplitude = scale[s];
                e.envelopeDensity *= scale[s];
                e.coreDensity *= scale[s];
            }
            for (int i = 0; i < end; ++i) {
                int const s = side(i);
                auto& a = model.star[s];
                if (p.contact && x(i) >= center[0] && x(i) <= center[1] && !trial[cell(i, m, m)])
                    throw std::runtime_error("SCF neck unresolved, increase grid width or contact");
                for (int j = m; j < n; ++j) {
                    auto const row = gravity.potentialRow(i, j);
                    double const v2 =
                        square(model.omega) * (square(x(i) - model.axis) + square(x(j)));
                    for (int k = m; k < n; ++k) {
                        auto const index = cell(i, j, k);
                        double const rho = trial[index] * scale[s];
                        model.density[index] = rho;
                        if (!rho)
                            continue;
                        double const dm = rho * volume;
                        a.mass += dm;
                        a.center += dm * x(i);
                        if (a.eos.core(rho))
                            a.coreMass += dm;
                        model.binding += 0.5 * dm * row[k];
                        model.kinetic += 0.5 * dm * v2;
                        model.pressureIntegral += volume * a.eos.pressure(rho);
                    }
                }
            }
            reflect(model.density);
            if (!p.binary) {
                model.star[0].center = 0;
                // A surface root beyond the corotation barrier would cut
                // off an unbound equatorial layer.
                double const r = size / h;
                double const slope =
                    (interpolate(gravity, m, r + 0.5) - interpolate(gravity, m, r - 0.5)) / h;
                if (!(slope > square(model.omega) * size))
                    throw std::runtime_error("SCF star exceeds the mass-shedding limit");
            } else if (mirror) {
                model.star[1] = model.star[0];
                model.star[1].center *= -1;
                model.binding *= 2;
                model.kinetic *= 2;
                model.pressureIntegral *= 2;
            }
            for (int s = 0; s < (p.binary ? 2 : 1); ++s) {
                auto& a = model.star[s];
                if (!positive(a.mass))
                    throw std::runtime_error("Invalid SCF component mass");
                a.center /= a.mass;
                if (a.eos.coreIndex && !(a.coreMass > 0 && a.coreMass < a.mass))
                    throw std::runtime_error("SCF core or envelope is unresolved");
            }
            if (!positive(-model.binding) || !positive(model.pressureIntegral))
                throw std::runtime_error("Invalid SCF binding energy or integrated pressure");
            model.virialError = std::abs(
                (2 * model.kinetic + 3 * model.pressureIntegral + model.binding) / model.binding);
        }
    };
}    // namespace

Model solve(int width, double length, double totalMass, Parameters const& parameters,
    gravity::Options gravity) {
    validate(width, length, totalMass, parameters, gravity);
    Iteration solution(width, length, totalMass, parameters, gravity);
    solution.seed();
    auto& model = solution.model;
    for (int i = 0; i < parameters.maxIterations; ++i) {
        model.iterations = i + 1;
        if (solution.step())
            return std::move(model);
    }
    std::ostringstream message;
    message.precision(12);
    message << "SCF did not converge, final defect = " << model.defect;
    if (!solution.mirror && commonPolytrope(parameters))
        message << ", requested mass ratio = " << parameters.massRatio << ", common EOS predicts "
                << solution.trialRatio;
    throw std::runtime_error(message.str());
}

}    // namespace scf
