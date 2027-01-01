#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <type_traits>

#include "grrad_boost.hpp"
#include "grrad_pair.hpp"
#include "grrad_spectrum.hpp"
#include "grrad_transport.hpp"
#include "grrad_validated.hpp"
#include "valencia_coupled.hpp"

namespace grrad {
namespace {

constexpr double sqrt3 = 1.73205080756887729353;

Vec first(std::span<double const> x, bool pn) {
    if (x.size() == 1) {
        return {};
    }
    return pn ? Vec{x[3] / sqrt3, x[1] / sqrt3, x[2] / sqrt3} : Vec{x[1], x[2], x[3]};
}

void add(Moments &sum, Moments const &m) {
    sum.energy += m.energy;
    for (int i = 0; i < 3; ++i) {
        sum.flux[i] += m.flux[i];
        for (int j = 0; j < 3; ++j) {
            sum.pressure[i][j] += m.pressure[i][j];
        }
    }
}

void checkSize(std::size_t n, std::span<double const> x) {
    if (x.size() != n) {
        throw std::invalid_argument("Wrong GR radiation field count");
    }
}

} // namespace

Transport::Transport(int degree, bool pn, int latitudes)
  : angles(degree, pn || degree == 0, latitudes), trapped(degree == 0 && !pn),
    local(fields()), intensity(angles.size()), values(fields()), face(3 * fields()),
    rates(fields()), gradients(fields()) {}

void Transport::pack(Frame const &frame, std::span<double const> x, std::span<double> u) const {
    checkSize(fields(), x);
    checkSize(fields(), u);
    auto const low = frame.pack(x[0], first(x, pn()));
    std::size_t const count = std::min(fields(), low.size());
    std::copy_n(low.begin(), count, u.begin());
    for (std::size_t k = count; k < fields(); ++k) {
        u[k] = frame.volume * x[k];
    }
}

void Transport::unpack(Frame const &frame, std::span<double const> u, std::span<double> x) const {
    checkSize(fields(), x);
    checkSize(fields(), u);
    double const inv = 1 / frame.volume;
    x[0] = inv * u[0];
    if (degree() == 0) {
        return;
    }
    Vec const f = frame.fromCov({inv * u[1], inv * u[2], inv * u[3]});
    for (int i = 0; i < 3; ++i) {
        x[i + 1] = pn() ? sqrt3 * f[(i + 1) % 3] : f[i];
    }
    for (std::size_t k = 4; k < fields(); ++k) {
        x[k] = inv * u[k];
    }
}


// For axial Mn, average the transverse factors at fixed x. At rank four
// the only nontrivial azimuthal averages are <cos^2>=1/2 and <cos^4>=3/8.
// For Pn the addition theorem converts P_l(n_x) to real spherical harmonics.
void Transport::packSlab(Frame const &frame, std::span<double const> axial, std::span<double> u) {
    checkSize(degree() + 1, axial);
    if (pn()) {
        angles.basis({1, 0, 0}, local);
        for (int l = 0; l <= degree(); ++l) {
            for (int k = l * l; k < (l + 1) * (l + 1); ++k) {
                local[k] *= axial[l];
            }
        }
    } else {
        std::ranges::fill(local, 0);
        for (int l = 0; l <= degree(); ++l) {
            local[l * l] = axial[l];
            if (l >= 2) {
                local[l * l + 3] = 0.5 * (axial[l - 2] - axial[l]);
            }
            if (l == 4) {
                local[23] = 0.375 * (axial[0] - 2 * axial[2] + axial[4]);
            }
        }
    }
    pack(frame, local, u);
}

void Transport::unpackSlab(Frame const &frame, std::span<double const> u, std::span<double> axial) {
    checkSize(degree() + 1, axial);
    unpack(frame, u, local);
    if (pn()) {
        angles.basis({1, 0, 0}, values);
    }
    for (int l = 0; l <= degree(); ++l) {
        if (pn()) {
            double sum = 0;
            for (int k = l * l; k < (l + 1) * (l + 1); ++k) {
                sum += values[k] * local[k];
            }
            axial[l] = sum / (2 * l + 1);
        } else {
            axial[l] = local[l * l];
        }
    }
}

void Transport::isotropic(Frame const &frame, double energy, std::span<double> u) {
    if (!(energy >= 0 && std::isfinite(energy))) {
        throw std::domain_error("Invalid isotropic radiation energy");
    }
    std::ranges::fill(local, 0);
    local[0] = energy;
    if (!pn() && degree() >= 2) {
        local[4] = local[7] = energy / 3;
        if (degree() == 4) {
            local[16] = local[23] = energy / 5;
            local[19] = energy / 15;
        }
    }
    pack(frame, local, u);
}

void Transport::beam(Frame const &frame, double energy, Vec const &direction, std::span<double> u) {
    if (!(energy >= 0 && std::isfinite(energy) && std::abs(dot(direction, direction) - 1) < 1.e-13)) {
        throw std::domain_error("A radiation beam requires a unit direction and E >= 0");
    }
    angles.basis(direction, local);
    for (double &v : local) {
        v *= energy;
    }
    pack(frame, local, u);
}

Moments Transport::evaluate(Frame const &frame, std::span<double const> u, std::span<double> rhs,
    std::span<double> flux, Material const &matter, State *gasGain,
    std::span<double> positive, std::span<double> negative) {
    matter.validate();
    return evaluateValidated(frame, u, rhs, flux, matter, gasGain, positive, negative);
}

Moments Transport::evaluateValidated(Frame const &frame, std::span<double const> u,
    std::span<double> rhs, std::span<double> flux, Material const &matter, State *gasGain,
    std::span<double> positive, std::span<double> negative) {
    std::size_t const nf = fields();
    checkSize(nf, rhs);
    if (!flux.empty()) {
        checkSize(3 * nf, flux);
    }
    bool const spectral = !positive.empty() || !negative.empty();
    if (spectral) {
        checkSize(nf, positive);
        checkSize(nf, negative);
        std::ranges::fill(positive, 0);
        std::ranges::fill(negative, 0);
    }
    unpack(frame, u, local);
    std::ranges::fill(rhs, 0);
    std::ranges::fill(flux, 0);
    double const alpha = frame.adm.lapse;
    double const energy = local[0];
    Vec const f = first(local, pn());
    Vec const &v = matter.velocity;
    double const extinction = matter.absorption + matter.scattering;
    double const w = lorentz(v);
    Moments m{energy, f};
    if (trapped) {
        m = m0(energy, v);
    } else if (!pn() && degree() == 1) {
        m = m1(energy, f);
    } else if (degree() < 2) {
        for (int i = 0; i < 3; ++i) {
            m.pressure[i][i] = energy / 3;
        }
    } else if (!pn()) {
        m.pressure = {{{local[4], local[5], local[6]}, {local[5], local[7], local[8]},
            {local[6], local[8], energy - local[4] - local[7]}}};
    }

    // Multiply the conservative Boltzmann equation by an angular basis
    // function and integrate by parts on S^2. The angular divergence gives
    // +grad(m).dn/dt. The frequency-integrated redshift contributes +m Q.
    auto const project = [&](Vec const &n, double weight) {
        Ray const ray = frame.ray(n);
        angles.basis(n, values, gradients);
        if (pn() && degree() >= 2) {
            for (int i = 0; i < 3; ++i) {
                for (int j = 0; j < 3; ++j) {
                    m.pressure[i][j] += weight * n[i] * n[j];
                }
            }
        }
        if (spectral) {
            auto const band = ray.drift > 0 ? positive : negative;
            for (std::size_t k = 0; k < nf; ++k) {
                band[k] += weight * ray.drift * values[k];
            }
        }
        double const loss = alpha * extinction * w * (1 - dot(v, n));
        double const density = frame.volume * weight;
        for (std::size_t k = 4; k < nf; ++k) {
            rhs[k] += density * (values[k] * (ray.drift - loss) + dot(gradients[k], ray.angular));
            if (!flux.empty()) {
                double const weighted = density * values[k];
                for (int d = 0; d < 3; ++d) {
                    flux[d * nf + k] += weighted * ray.velocity[d];
                }
            }
        }
    };
    if (nf > 4 || spectral) {
        if (!pn() && degree() <= 1) {
            // Integrate M1 and trapped M0 in the isotropic radiation frame.
            // I dOmega transforms with two powers of the Doppler factor.
            double const mag = std::hypot(m.flux[0], m.flux[1], m.flux[2]);
            if (energy > 0 && mag >= (1 - 8.e-15) * energy) {
                project({m.flux[0] / mag, m.flux[1] / mag, m.flux[2] / mag}, energy);
            } else if (energy > 0) {
                double const reduced = mag / energy;
                double const scale = 3 / (2 + std::sqrt(4 - 3 * reduced * reduced));
                Vec const rest{scale * (m.flux[0] / energy), scale * (m.flux[1] / energy),
                    scale * (m.flux[2] / energy)};
                double const gamma = lorentz(rest);
                double const j = energy * 3 / (4 * gamma * gamma - 1);
                for (std::size_t q = 0; q < angles.size(); ++q) {
                    Force const p = detail::boostVector(Force{1, angles.direction(q)}, rest, gamma);
                    Vec n = p.momentum;
                    for (double &a : n) {
                        a /= p.energy;
                    }
                    project(n, j * angles.weight(q) * p.energy * p.energy);
                }
            }
        } else if (auto const direction = angles.beam(local)) {
            project(*direction, energy);
        } else {
            angles.reconstruct(local, intensity);
            for (std::size_t q = 0; q < angles.size(); ++q) {
                project(angles.direction(q), angles.weight(q) * intensity[q]);
            }
        }
    }

    // Integrate isotropic emission and coherent in-scattering on a comoving
    // rule. The D^-3 lab emissivity and solid angle Jacobian leave E_lab/E'.
    if (nf > 4 && extinction != 0) {
        double const j = boost(m, {-v[0], -v[1], -v[2]}).energy;
        double const emission = alpha * frame.volume *
            (matter.absorption * matter.equilibrium + matter.scattering * j);
        for (std::size_t q = 0; q < angles.size(); ++q) {
            Force const p = detail::boostVector(Force{1, angles.direction(q)}, v, w);
            Vec n = p.momentum;
            for (double &a : n) {
                a /= p.energy;
            }
            angles.basis(n, values);
            double const gain = emission * angles.weight(q) * p.energy;
            for (std::size_t k = 4; k < nf; ++k) {
                rhs[k] += gain * values[k];
            }
        }
    }

    // Use the covariant momentum balance (no numerical angular derivatives)
    // and a single four-force for both sectors, including pure scattering.
    State const gravity = frame.geometry(m);
    State const source = extinction ? frame.source(detail::interactionValidated(m, matter)) : State{};
    if (gasGain) {
        *gasGain = {};
    }
    std::size_t const count = std::min(nf, source.size());
    for (std::size_t k = 0; k < count; ++k) {
        rhs[k] = gravity[k] + source[k];
        if (gasGain) {
            (*gasGain)[k] = -source[k];
        }
    }
    if (!flux.empty()) {
        for (int d = 0; d < 3; ++d) {
            auto const row = frame.flux(m, d);
            std::copy_n(row.begin(), count, flux.begin() + d * nf);
        }
    }
    return m;
}

namespace {
double driftBound(Frame const &frame) {
    // Bound |Q| by the physical acceleration norm and Frobenius
    // norm of K in the local orthonormal frame.
    Vec const a = frame.fromCov(frame.adm.dLapse);
    Mat mixed{};
    for (int i = 0; i < 3; ++i) {
        Vec row{};
        for (int j = 0; j < 3; ++j) {
            row[j] = frame.adm.extrinsic[fo_ccz4::metric(i, j)];
        }
        mixed[i] = frame.fromCov(row);
    }
    double square = 0;
    for (int i = 0; i < 3; ++i) {
        auto const k = frame.fromCov({mixed[0][i], mixed[1][i], mixed[2][i]});
        square += dot(k, k);
    }
    return std::sqrt(dot(a, a)) + frame.adm.lapse * std::sqrt(square);
}

struct Mesh {
    Shape shape;
    Vec halfCourant{};
    std::size_t cells = 1;

    Mesh(Shape dims, Vec const &dx, double dt) : shape(dims) {
        if (!(std::isfinite(dt) && dt >= 0)) {
            throw std::invalid_argument("Invalid GR radiation step");
        }
        for (int d = 0; d < 3; ++d) {
            if (dims[d] == 0 || cells > std::numeric_limits<std::size_t>::max() / dims[d]) {
                throw std::invalid_argument("Invalid GR radiation mesh");
            }
            cells *= dims[d];
            if (dims[d] > 1) {
                if (!(dx[d] > 0 && std::isfinite(dx[d]))) {
                    throw std::invalid_argument("Invalid radiation grid spacing");
                }
                halfCourant[d] = 0.5 * dt / dx[d];
            }
        }
    }

    void neighbors(std::size_t i, Shape &left, Shape &right) const {
        std::size_t stride = 1;
        for (int d = 0; d < 3; ++d) {
            auto const n = shape[d], j = (i / stride) % n;
            left[d] = j ? i - stride : i + (n - 1) * stride;
            right[d] = j + 1 < n ? i + stride : i - (n - 1) * stride;
            stride *= n;
        }
    }

    void check(double courant) const {
        if (!(courant <= 1 + 8 * std::numeric_limits<double>::epsilon())) {
            throw std::domain_error("GR radiation transport CFL exceeds one");
        }
    }
};

void initialize(std::size_t cells, std::size_t width, std::span<double const> input,
    std::span<double> output) {
    if (input.data() == output.data() || input.size() / cells != width ||
        input.size() % cells != 0 || output.size() != input.size()) {
        throw std::invalid_argument("Invalid GR radiation mesh storage");
    }
    std::ranges::copy(input, output.begin());
}

// Scatter the central parts of both adjacent fluxes, computing the local
// angular closure only once per cell. Add each LLF jump at the right face
// to both cells. One- and two-cell periodic axes need no special ghosts.
void viscosity(std::span<double const> u, std::span<double> out, std::size_t i,
    std::size_t j, std::size_t width, double factor) {
    for (std::size_t k = 0; k < width; ++k) {
        double const jump = factor * (u[j * width + k] - u[i * width + k]);
        out[i * width + k] += jump;
        out[j * width + k] -= jump;
    }
}

} // namespace

Moments Transport::updateCell(Frame const &frame, std::size_t cell, double dt,
    Material const &matter, std::span<double const> input, std::span<double> output, State &gain,
    std::span<radiation::FrequencyGroup const> groups, Shape const &left, Shape const &right,
    Vec const &halfCourant) {
    auto const bands = std::max<std::size_t>(1, groups.size());
    auto const nf = fields(), width = bands * nf;
    bool const spectral = bands > 1;
    if (!groups.empty() && (matter.absorption || matter.scattering)) {
        throw std::invalid_argument("Use exchangeSpectrum for frequency-dependent interactions");
    }
    if (spectral) {
        blue.resize(width);
        red.resize(width);
        migration.assign(width, 0);
    }
    Moments sum{};
    for (std::size_t b = 0; b < bands; ++b) {
        std::size_t const offset = cell * width + b * nf;
        auto const drift = [&](auto &buffer) {
            return spectral ? std::span<double>(buffer).subspan(b * nf, nf) : std::span<double>{};
        };
        State recoil{};
        auto const m = evaluateValidated(frame, input.subspan(offset, nf), rates, face, matter,
            &recoil, drift(blue), drift(red));
        add(sum, m);
        for (int k = 0; k < 4; ++k) {
            gain[k] += recoil[k];
        }
        for (std::size_t k = 0; k < nf; ++k) {
            output[offset + k] += dt * rates[k];
        }
        for (int d = 0; d < 3; ++d) {
            if (left[d] == right[d]) {
                continue;
            }
            for (std::size_t k = 0; k < nf; ++k) {
                double const f = halfCourant[d] * face[d * nf + k];
                output[left[d] * width + b * nf + k] -= f;
                output[right[d] * width + b * nf + k] += f;
            }
        }
    }
    if (spectral) {
        detail::redshiftValidated(groups, blue, red, migration);
        for (std::size_t b = 0; b < bands; ++b) {
            pack(frame, std::span<double const>(migration).subspan(b * nf, nf), rates);
            for (std::size_t k = 0; k < nf; ++k) {
                output[cell * width + b * nf + k] += dt * rates[k];
            }
        }
    }
    return sum;
}

// A scalar closure transports E with speed alpha F^i/E - beta^i. The
// full light-cone penalty would diffuse even a stationary isotropic pulse.
Vec Transport::speeds(std::span<fo_ccz4::State const> geometry,
    std::span<Material const> matter, double *maxDrift) const {
    Vec speed{};
    auto const count = trapped ? std::max(matter.size(), geometry.size()) : geometry.size();
    detail::forEachFrame(count, geometry, [&](std::size_t i, Frame const &frame) {
        if (degree() == 0) {
            Vec ratio{};
            if (trapped && !matter.empty()) {
                auto const &v = matter[matter.size() == 1 ? 0 : i].velocity;
                ratio = frame.toCoord(m0(1, v).flux);
            }
            for (int d = 0; d < 3; ++d) {
                double const a = frame.adm.lapse * ratio[d] - frame.adm.shift[d];
                speed[d] = std::max(speed[d], std::abs(a));
            }
        } else {
            for (int d = 0; d < 3; ++d) {
                speed[d] = std::max(speed[d], frame.speed(d));
            }
        }
        if (maxDrift) {
            *maxDrift = std::max(*maxDrift, driftBound(frame));
        }
    });
    return speed;
}

void Transport::advance(Shape shape, Vec const &dx, double dt,
    std::span<fo_ccz4::State const> geometry, std::span<double const> input,
    std::span<double> output, std::span<Material const> matter,
    std::span<radiation::FrequencyGroup const> groups, std::span<State> gasGain,
    std::span<Moments> stress) {
    Mesh const mesh(shape, dx, dt);
    auto const count = mesh.cells;
    if ((geometry.size() != count && geometry.size() != 1)
        || (!matter.empty() && matter.size() != 1 && matter.size() != count)
        || (!gasGain.empty() && gasGain.size() != count)
        || (!stress.empty() && stress.size() != count)) {
        throw std::invalid_argument("Inconsistent radiation geometry, material or output count");
    }
    std::size_t const width = fields() * std::max<std::size_t>(groups.size(), 1);
    initialize(count, width, input, output);
    double maxDrift = 0;
    Vec const speed = speeds(geometry, matter, groups.size() > 1 ? &maxDrift : nullptr);
    double const factor = groups.empty() ? 0 : spectralFactor(groups);
    mesh.check(2 * dot(speed, mesh.halfCourant) + dt * factor * maxDrift);
    detail::forEachPoint(count, geometry, matter, [&](std::size_t i, Frame const &frame, Material const &medium) {
        Shape left, right;
        mesh.neighbors(i, left, right);
        State gain{};
        auto const m = updateCell(frame, i, dt, medium, input, output, gain, groups, left, right,
            mesh.halfCourant);
        if (!stress.empty()) {
            stress[i] = m;
        }
        if (!gasGain.empty()) {
            gasGain[i] = gain;
        }
        for (int d = 0; d < 3; ++d) {
            if (right[d] != i) {
                viscosity(input, output, i, right[d], width, speed[d] * mesh.halfCourant[d]);
            }
        }
    });
}

void advanceCoupled(Transport &transport, Shape shape, Vec const &dx, double dt,
    std::span<Cell const> current, std::span<double const> radiation, std::span<Cell> next,
    std::span<double> updated, Opacity const &opacity, bool fixedMetric,
    fo_ccz4::Parameters const &gravity, std::span<radiation::FrequencyGroup const> groups) {
    transport.coupled(shape, dx, dt, current, radiation, next, updated, opacity,
        fixedMetric, gravity, groups);
}

void advanceCoupled(Transport &transport, Shape shape, Vec const &dx, double dt,
    std::span<Cell const> current, std::span<double const> radiation, std::span<Cell> next,
    std::span<double> updated, PairCurrent const &pairs, bool fixedMetric,
    fo_ccz4::Parameters const &gravity, std::span<radiation::FrequencyGroup const> groups) {
    transport.coupled(shape, dx, dt, current, radiation, next, updated, pairs,
        fixedMetric, gravity, groups);
}

template <class Model>
void Transport::coupled(Shape shape, Vec const &dx, double dt, std::span<Cell const> current,
    std::span<double const> radiation, std::span<Cell> next, std::span<double> updated,
    Model const &model, bool fixedMetric, fo_ccz4::Parameters const &gravity,
    std::span<radiation::FrequencyGroup const> groups) {
    constexpr bool pairs = std::is_same_v<Model, PairCurrent>;
    auto const &opacity = detail::grayOpacity(model);
    Mesh const mesh(shape, dx, dt);
    if (current.data() == next.data() || current.size() != mesh.cells || next.size() != mesh.cells) {
        throw std::invalid_argument("Invalid coupled radiation mesh");
    }
    if (degree() == 0) {
        throw std::invalid_argument("Gas momentum evolution requires at least a dipole");
    }
    if (!fixedMetric) {
        gravity.validate();
    }
    // Pair transport has zero gray opacity, but its M1 trial still has to lie in the cone.
    bool const grayM1 = groups.empty() && !pn() && degree() == 1;
    bool const exchangeActive = opacity.absorption != 0 || opacity.scattering != 0;
    if (exchangeActive && !groups.empty()) {
        throw std::invalid_argument("Gray opacity cannot be applied to frequency groups");
    }
    if (exchangeActive) detail::validateOpacity(opacity.absorption, opacity.scattering);
    double const factor = groups.empty() ? 0 : spectralFactor(groups);
    double maxDrift = 0;
    std::size_t const width = fields() * std::max<std::size_t>(1, groups.size());
    if constexpr (pairs) {
        model.validate(mesh.cells, radiation, updated);
        std::ranges::copy(model.current, model.next.begin());
    }
    initialize(mesh.cells, width, radiation, updated);
    std::ranges::copy(current, next.begin());
    Vec speed{};
    for (Cell const &cell : current) {
        Frame const frame(cell.geometry);
        if (groups.size() > 1) {
            maxDrift = std::max(maxDrift, driftBound(frame));
        }
        for (int d = 0; d < 3; ++d) {
            if (shape[d] > 1) {
                double const bound = fixedMetric ? frame.speed(d) :
                    std::max(frame.speed(d), fo_ccz4::maxSpeed(cell.geometry, d, gravity));
                speed[d] = std::max(speed[d], bound);
            }
        }
    }
    mesh.check(2 * dot(speed, mesh.halfCourant) + dt * factor * maxDrift);
    for (std::size_t i = 0; i < mesh.cells; ++i) {
        auto const &g = current[i].geometry;
        auto const &u = current[i].gas;
        Frame const frame(g);
        auto const gas = detail::gasPoint(model, g, u, i);
        Shape left, right;
        mesh.neighbors(i, left, right);
        State gain{};
        Material medium{};
        if (!grayM1 && exchangeActive) {
            medium = detail::thermalMaterial(opacity, frame, gas.primitive);
            detail::validateThermal(medium);
        }
        auto const stress = updateCell(frame, i, dt, medium, radiation, updated, gain,
            groups, left, right, mesh.halfCourant);
        auto local = valencia::sources(g, gas);
        local[valencia::tau] += gain[0];
        for (int k = 0; k < 3; ++k) {
            local[k] += gain[k + 1];
        }
        for (std::size_t k = 0; k < u.size(); ++k) {
            next[i].gas[k] += dt * local[k];
        }
        if (!fixedMetric) {
            auto rate = fo_ccz4::rhs(g, {}, gravity);
            valencia::addMatter(rate, gas, gravity);
            addMatter(rate, g, frame, stress, gravity);
            for (std::size_t k = 0; k < g.size(); ++k) {
                next[i].geometry[k] += dt * rate[k];
            }
        }
        for (int d = 0; d < 3; ++d) {
            std::size_t const j = right[d];
            if (j == i) {
                continue;
            }
            double const c = mesh.halfCourant[d];
            viscosity(radiation, updated, i, j, width, speed[d] * c);
            if constexpr (pairs) {
                viscosity(model.current, model.next, i, j, 1, speed[d] * c);
                double const flux = c * model.flux(i, gas, g, d);
                model.next[j] += flux;
                model.next[left[d]] -= flux;
            }
            auto const f = gas.flux(g, u, d);
            for (std::size_t k = 0; k < u.size(); ++k) {
                double const jump = c * speed[d] * (current[j].gas[k] - u[k]);
                next[i].gas[k] += jump;
                next[j].gas[k] -= jump;
                next[j].gas[k] += c * f[k];
                next[left[d]].gas[k] -= c * f[k];
            }
            if (!fixedMetric) {
                auto const jump = fo_ccz4::fluctuations(g, current[j].geometry, d, gravity);
                for (std::size_t k = 0; k < g.size(); ++k) {
                    next[i].geometry[k] -= 2 * c * jump.left[k];
                    next[j].geometry[k] -= 2 * c * jump.right[k];
                }
            }
        }
    }
    for (std::size_t i = 0; i < mesh.cells; ++i) {
        Cell &cell = next[i];
        if (!fixedMetric) {
            fo_ccz4::project(cell.geometry);
        }
        if (grayM1) {
            State rad;
            std::copy_n(updated.begin() + i * width, rad.size(), rad.begin());
            if (exchangeActive) {
                detail::exchangeValidated(cell.geometry, rad, cell.gas, opacity, dt);
                std::ranges::copy(rad, updated.begin() + i * width);
            } else {
                Frame(cell.geometry).m1(rad);
            }
        }
        detail::gasPoint(model, cell.geometry, cell.gas, i, true);
    }
}

} // namespace grrad
