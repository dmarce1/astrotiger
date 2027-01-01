#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

#include "grrad_diffusion.hpp"

namespace grrad {
namespace {

double length(Vec const &v) {
    return std::hypot(v[0], v[1], v[2]);
}

Vec scaled(Vec v, double scale) {
    for (double &x : v) {
        x *= scale;
    }
    return v;
}

void nonnegative(double x) {
    if (!(x >= 0 && std::isfinite(x))) {
        throw std::domain_error("GR diffusion requires finite nonnegative data");
    }
}

void checkSamples(double radial, double azimuth) {
    if (!(radial >= 0 && radial <= 1 && azimuth >= 0 && azimuth <= 1)) {
        throw std::domain_error("invalid GR packet direction samples");
    }
}

Vec sampleDirection(Vec const &axis, double mu, double azimuth) {
    int const pivot = std::abs(axis[0]) < .8 ? 0 : 1;
    Vec t = scaled(axis, -axis[pivot]);
    t[pivot] += 1;
    t = scaled(t, 1 / length(t));
    double const phi = 2 * std::numbers::pi * azimuth;
    double const sine = std::sqrt(std::max(0., 1 - mu * mu));
    double const a = sine * std::cos(phi), b = sine * std::sin(phi);
    Vec n{};
    for (int i = 0; i < 3; ++i) {
        int const j = (i + 1) % 3, k = (i + 2) % 3;
        n[i] = mu * axis[i] + a * t[i] + b * (axis[j] * t[k] - axis[k] * t[j]);
    }
    return n;
}

// First-order diffusion term of Coughlin & Begelman (2014), eq. 37.
// Project dJ into the fluid triad, then include the acceleration term.
Moments restDiffusion(Frame const &frame, double J, Vec const &v,
    DiffusionGradient const &gradient, double opacity, bool limited) {
    nonnegative(J);
    nonnegative(opacity);
    if (!limited && opacity == 0) {
        throw std::domain_error("ordinary GR diffusion needs positive extinction");
    }
    double const W = lorentz(v);
    Vec q = frame.fromCov(gradient.spatial);
    double const projection = W * (gradient.normal + W / (W + 1) * dot(v, q));
    for (int i = 0; i < 3; ++i) {
        q[i] += v[i] * projection + 4 * J * gradient.acceleration[i];
        if (!std::isfinite(q[i])) {
            throw std::domain_error("nonfinite GR diffusion gradient");
        }
    }
    Moments m{J};
    if (J == 0) {
        return m;
    }

    double const norm = length(q);
    double factor = 0, chi = 1. / 3;
    if (norm != 0) {
        if (limited) {
            // Levermore-Pomraning rational fit. Scale the numerator and
            // denominator together to include vacuum without dividing by kappa.
            double const scale = std::max(norm, opacity * J);
            double const x = norm / scale, y = opacity * J / scale;
            double const ratio = (2 * y + x) / (6 * y * y + (3 * y + x) * x);
            factor = ratio * x;
            chi = ratio * y + factor * factor;
        } else {
            factor = norm / (3 * opacity * J);
            if (factor * factor > chi) {
                throw std::domain_error("unrealizable ordinary GR diffusion flux");
            }
        }
        for (int i = 0; i < 3; ++i) {
            q[i] /= norm;
            m.flux[i] = -J * factor * q[i];
        }
    }
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            m.pressure[i][j] =
                .5 * J * ((i == j ? 1 - chi : 0) + (3 * chi - 1) * q[i] * q[j]);
        }
    }
    return m;
}

} // namespace

DiffusionGradient stationaryGradient(Frame const &frame, Vec const &spatial) {
    return {spatial, 0, frame.fromCov(scaled(frame.adm.dLapse, 1 / frame.adm.lapse))};
}

Moments diffusion(Frame const &frame, double J, Vec const &velocity,
    DiffusionGradient const &gradient, double opacity, bool limited) {
    return boost(restDiffusion(frame, J, velocity, gradient, opacity, limited), velocity);
}

DiffusionBalance diffusionBalance(Frame const &frame, Moments const &eulerian,
    Vec const &velocity, Vec const &acceleration, Mat const &expansion) {
    // Project -T^{mu nu}u_nu, retaining the time component of H after boosting.
    // See Rahman et al. (2019), eq. 28 integrated over frequency.
    Moments const rest = boost(eulerian, scaled(velocity, -1));
    Force const current = boost(Force{rest.energy, rest.flux}, velocity);
    Vec const spatial = frame.toCoord(current.momentum);
    double work = dot(acceleration, rest.flux);
    DiffusionBalance result{};
    result.density = frame.volume * current.energy;
    for (int i = 0; i < 3; ++i) {
        result.flux[i] = frame.volume * frame.adm.lapse * spatial[i] -
            frame.adm.shift[i] * result.density;
        for (int j = 0; j < 3; ++j) {
            work += rest.pressure[i][j] * expansion[i][j];
        }
    }
    result.work = -frame.volume * frame.adm.lapse * work;
    return result;
}

double advanceDiffusion(DiffusionBalance const &old, double divergence, double dt,
    Frame const &end, double newUnitDensity, double absorption, double equilibrium) {
    nonnegative(dt);
    nonnegative(absorption);
    nonnegative(equilibrium);
    if (!(newUnitDensity > 0 && std::isfinite(newUnitDensity))) {
        throw std::domain_error("invalid GR diffusion end closure");
    }
    double const depth = end.volume * end.adm.lapse * dt * absorption;
    double const J = (old.density + dt * (old.work - divergence) + depth * equilibrium) /
        (newUnitDensity + depth);
    if (!(J >= 0 && std::isfinite(J))) {
        throw std::domain_error("inadmissible GR diffusion step, reduce dt");
    }
    return J;
}

Force packetMomentum(Frame const &frame, Packet const &packet) {
    Vec const momentum = frame.fromCov(packet.momentum);
    double const energy = length(momentum);
    if (!(energy > 0 && std::isfinite(energy))) {
        throw std::domain_error("invalid photon momentum");
    }
    return {energy, momentum};
}

PacketRates packetRates(Frame const &frame, Packet const &packet, Vec const &velocity) {
    // Hamiltonian -p_t = alpha * sqrt(gamma^ij p_i p_j) - beta^i p_i.
    // Covariant spatial momenta include redshift even in dynamical metrics.
    auto const &[energy, momentum] = packetMomentum(frame, packet);
    Vec const n = scaled(momentum, 1 / energy);
    Vec const direction = frame.toCoord(n);
    auto const &adm = frame.adm;
    PacketRates rates{};
    rates.path = adm.lapse * lorentz(velocity) * (1 - dot(velocity, n));
    for (int i = 0; i < 3; ++i) {
        rates.velocity[i] = adm.lapse * direction[i] - adm.shift[i];
        rates.force[i] = -energy * adm.dLapse[i] + dot(packet.momentum, adm.dShift[i]);
        double metric = 0;
        for (int j = 0; j < 3; ++j) {
            for (int k = 0; k < 3; ++k) {
                metric += direction[j] * direction[k] * adm.dSpatial[i][fo_ccz4::metric(j, k)];
            }
        }
        rates.force[i] += .5 * energy * adm.lapse * metric;
    }
    return rates;
}

namespace {

Packet move(Packet const &start, PacketRates const &rates, double dt) {
    Packet end;
    for (int i = 0; i < 3; ++i) {
        end.position[i] = std::fma(dt, rates.velocity[i], start.position[i]);
        end.momentum[i] = std::fma(dt, rates.force[i], start.momentum[i]);
    }
    return end;
}

} // namespace

static PacketStep advanceSegment(Packet &packet, PacketMetric const &metric, double time, double dt,
    Vec const &velocity, double absorption, double scattering, double scatterDepth,
    double radial, double azimuth) {
    // The face-crossing search computes a fresh segment length at each probe.
    nonnegative(dt);
    PacketStep step{};
    if (dt == 0) {
        return step;
    }
    PacketRates const start = packetRates(metric(time, packet.position), packet, velocity);
    // Explicit midpoint integration of position, covariant momentum and optical
    // depth. Refine the time of an event so it samples the same path integral.
    auto midpoint = [&](double h) {
        Packet const half = move(packet, start, .5 * h);
        Frame const frame = metric(time + .5 * h, half.position);
        return packetRates(frame, half, velocity);
    };
    PacketRates rates = midpoint(dt);
    step.elapsed = dt;
    if (scattering > 0 && dt * (scattering * rates.path) >= scatterDepth) {
        step.scattered = true;
        double const path = scatterDepth / scattering;
        double lower = 0, upper = dt;
        step.elapsed = path / rates.path;
        for (int iteration = 0; iteration < 56; ++iteration) {
            rates = midpoint(step.elapsed);
            double const residual = step.elapsed * rates.path - path;
            if (std::abs(residual) <= 1.e-13 * path) {
                break;
            }
            if (residual < 0) {
                lower = step.elapsed;
            } else {
                upper = step.elapsed;
            }
            double const guess = path / rates.path;
            step.elapsed = guess > lower && guess < upper ? guess : .5 * (lower + upper);
        }
    }
    Packet end = move(packet, rates, step.elapsed);
    Frame const frame = metric(time + step.elapsed, end.position);
    Force const before = packetMomentum(frame, end);
    double const depth = absorption * rates.path * step.elapsed;
    double const survival = std::exp(-depth);
    if (step.scattered && survival != 0) {
        double const nu = survival * lorentz(velocity) *
            (before.energy - dot(velocity, before.momentum));
        Vec const n = sampleDirection({0, 0, 1}, 2 * radial - 1, azimuth);
        Force const after = boost(Force{nu, scaled(n, nu)}, velocity);
        end.momentum = frame.lower(after.momentum);
        step.deposited.energy = before.energy - after.energy;
        for (int i = 0; i < 3; ++i) {
            step.deposited.momentum[i] = before.momentum[i] - after.momentum[i];
        }
    } else {
        double const fraction = -std::expm1(-depth);
        step.deposited = {before.energy * fraction, scaled(before.momentum, fraction)};
        end.momentum = scaled(end.momentum, survival);
        step.scattered = false;
    }
    packet = end;
    return step;
}

PacketStep advancePacket(Packet &packet, PacketMetric const &metric, double time, double dt,
    Vec const &velocity, double absorption, double scattering, double scatterDepth,
    double radial, double azimuth) {
    nonnegative(absorption);
    nonnegative(scattering);
    nonnegative(scatterDepth);
    checkSamples(radial, azimuth);
    return advanceSegment(packet, metric, time, dt, velocity, absorption, scattering, scatterDepth,
        radial, azimuth);
}

HybridFace::Parameters::Parameters(int axis, int side, Vec const &v, double opacity,
    double width, double area)
  : axis(axis), side(side), velocity(v), opacity(opacity), width(width), area(area), w(lorentz(v)) {
    if (axis < 0 || axis >= 3 || (side != 1 && side != -1) ||
        !(width > 0 && area > 0 && opacity > 0 && std::isfinite(width) &&
            std::isfinite(area) && std::isfinite(opacity))) {
        throw std::domain_error("invalid GR diffusion interface");
    }
}

HybridFace::HybridFace(Frame const &geometry, int axis, int side, Vec const &v, double opacity,
    double width, double area)
  : HybridFace(geometry, Parameters(axis, side, v, opacity, width, area)) {}

HybridFace::HybridFace(Frame const &geometry, Parameters const &parameters)
  : frame(geometry)
  , velocity(parameters.velocity) {
    auto const &[axis, side, v, opacity, width, area, W] = parameters;
    // Transform the face covector (−s,n) from the Eulerian to the fluid triad.
    // Its contraction with a unit-energy comoving ray is b + a * mu.
    double const scale = std::sqrt(frame.inverse[axis][axis]);
    double const s = side * frame.adm.shift[axis] / (frame.adm.lapse * scale);
    if (!(std::abs(s) < 1)) {
        throw std::domain_error("GR diffusion interface must be timelike");
    }
    Vec normal{};
    normal[axis] = side / scale;
    normal = frame.fromCov(normal);
    double const vn = dot(v, normal);
    double const b = W * (vn - s);
    double const a = std::sqrt(1 - s * s + b * b);
    double const coefficient = W * (W / (W + 1) * vn - s);
    for (int i = 0; i < 3; ++i) {
        direction[i] = (normal[i] + coefficient * v[i]) / a;
    }
    cutoff = -b / a;

    // Upwind advection plus the two comoving half currents. The proper
    // distance between coordinate faces on the fluid slice is width/(scale*a).
    double const tau = opacity * width / (scale * a);
    double const k = 2 * a / (3 * tau);
    double const currents = .5 * (a + b * b / a);
    double const denominator = k + currents - std::min(b, 0.);
    probability = 2 * (k - std::min(b, 0.)) / denominator;
    if (!(probability >= 0 && probability <= 1)) {
        throw std::domain_error("GR interface requires transport on both sides");
    }
    double const leakage = currents * (k + std::max(b, 0.)) / denominator;
    rate = frame.adm.lapse * scale * leakage / (W * width);
    capacity = W * frame.volume * width * area;
}

Force HybridFace::transfer(double &J, Packet &packet, bool incident, double fraction,
    double radial, double azimuth) const {
    nonnegative(J);
    checkSamples(radial, azimuth);
    if (!(radial > 0 && fraction >= 0 && fraction <= 1)) {
        throw std::domain_error("invalid GR interface step or radial sample");
    }
    Force const in = incident ? packetMomentum(frame, packet) : Force{};
    double const W = lorentz(velocity);
    double const incoming = W * (in.energy - dot(velocity, in.momentum));
    if (incident) {
        Force const rest = boost(in, scaled(velocity, -1));
        if (!(dot(rest.momentum, direction) < cutoff * incoming)) {
            throw std::domain_error("incident GR packet does not enter diffusion");
        }
    }
    double const delta = incident ? incoming * fraction : -J * capacity * fraction;
    double const outgoing = incoming - delta;
    double const mu = cutoff + (1 - cutoff) * std::sqrt(radial);
    Vec const n = sampleDirection(direction, mu, azimuth);
    Force const out = boost(Force{outgoing, scaled(n, outgoing)}, velocity);

    // The reservoir has integrated Eulerian (E,F) = V J (4W²−1,4W²v)/3.
    // Its projection -u.P = V W J. Return the exact residual as gas recoil.
    double const inertia = 4 * W * delta / 3;
    Force recoil{};
    recoil.energy = in.energy - out.energy - (inertia - delta / (3 * W));
    for (int i = 0; i < 3; ++i) {
        recoil.momentum[i] = in.momentum[i] - out.momentum[i] - inertia * velocity[i];
    }
    J = incident ? J + delta / capacity : J * (1 - fraction);
    packet.momentum = frame.lower(out.momentum);
    return recoil;
}

Force HybridFace::admit(double &J, Packet &incident, double radial, double azimuth) const {
    return transfer(J, incident, true, probability, radial, azimuth);
}

Force HybridFace::release(double &J, Packet &outgoing, double dt, double radial,
    double azimuth) const {
    nonnegative(dt);
    return transfer(J, outgoing, false, rate * dt, radial, azimuth);
}

void advanceStaticDiffusion(std::span<double> J, std::span<Frame const> frames,
    std::span<Material const> material, int axis, double dx, double dt) {
    nonnegative(dt);
    if (J.empty() || frames.size() != J.size() || material.size() != J.size() ||
        axis < 0 || axis >= 3 || !(dx > 0 && std::isfinite(dx))) {
        throw std::invalid_argument("invalid static GR diffusion line");
    }
    auto resistance = [&](std::size_t i) {
        Frame const &frame = frames[i];
        Material const &gas = material[i];
        nonnegative(J[i]);
        gas.validate();
        double const k = gas.absorption + gas.scattering;
        if (
#ifndef NDEBUG
            !std::isfinite(k) ||
#endif
            !(k > 0) || gas.velocity != Vec{} ||
            frame.adm.shift != Vec{} || frame.adm.extrinsic != fo_ccz4::AdmData::Symmetric{}) {
            throw std::domain_error("static GR diffusion requires opaque, static data");
        }
        double const lapse = frame.adm.lapse;
        return 3 * k * lapse * lapse / (frame.volume * frame.inverse[axis][axis]);
    };

    // Solve for X = alpha^4 J. The conservative density is sqrt(gamma) alpha J
    // and the Killing energy flux is -sqrt(gamma) gamma^ii d_i X/(3 k alpha^2).
    // Add half-cell resistances across each face. Eliminate using row sums
    // instead of subtracting nearly equal diagonals at large diffusion CFL.
    struct Row {
        double weight, value;
    };
    std::vector<Row> rows;
    rows.reserve(J.size());
    double left = 0, incoming = 0;
    double r = resistance(0);
    for (std::size_t i = 0; i < J.size(); ++i) {
        Frame const &frame = frames[i];
        double const a = frame.adm.lapse;
        double const depth = a * dt * material[i].absorption;
        double const sum = frame.volume * (1 + depth) / (a * a * a) + left;
        double const rhs = frame.volume * a * (J[i] + depth * material[i].equilibrium) + incoming;
        double right = 0;
        if (i + 1 < J.size()) {
            double const next = resistance(i + 1);
            right = (2 * dt / (dx * dx)) / (r + next);
            r = next;
        }
        double const pivot = sum + right;
        if (!(pivot > 0 && std::isfinite(pivot) && std::isfinite(rhs))) {
            throw std::domain_error("singular static GR diffusion matrix");
        }
        rows.push_back({right / pivot, rhs / pivot});
        left = sum * rows.back().weight;
        incoming = rhs * rows.back().weight;
    }
    double X = 0;
    for (std::size_t i = J.size(); i-- > 0;) {
        X = rows[i].value + rows[i].weight * X;
        double const a2 = frames[i].adm.lapse * frames[i].adm.lapse;
        J[i] = X / (a2 * a2);
    }
}

Material implicitMaterial(Frame const &frame, Material const &matter, double dt,
    double derivative, double centering) {
    nonnegative(dt);
    nonnegative(derivative);
    matter.validate();
    if (!(centering >= .5 && centering <= 1)) {
        throw std::domain_error("invalid GR implicit Monte Carlo centering");
    }
    double const properTime = frame.adm.lapse * dt / lorentz(matter.velocity);
    double const f = 1 / (1 + centering * derivative * matter.absorption * properTime);
    Material effective = matter;
    effective.absorption *= f;
    effective.scattering += (1 - f) * matter.absorption;
    return effective;
}

Force emitPacket(Packet &packet, Frame const &frame, Material const &matter,
    double coordinateFourVolume, double radial, double azimuth) {
    nonnegative(coordinateFourVolume);
    checkSamples(radial, azimuth);
    matter.validate();
    double const nu = coordinateFourVolume * frame.volume * frame.adm.lapse *
        matter.absorption * matter.equilibrium;
    nonnegative(nu);
    Vec const n = sampleDirection({0, 0, 1}, 2 * radial - 1, azimuth);
    Force const photon = boost(Force{nu, scaled(n, nu)}, matter.velocity);
    packet.momentum = frame.lower(photon.momentum);
    return {-photon.energy, scaled(photon.momentum, -1)};
}

HybridStep advanceHybrid(std::span<Packet const> census, double J, HybridLayer const &input,
    PacketMetric const &metric, double time, double dt, std::mt19937_64 &rng,
    PacketDeposit const &deposit) {
    // A metric or deposit callback may update the caller's layer for the next step.
    HybridLayer const layer = input;
    nonnegative(dt);
    nonnegative(J);
    nonnegative(layer.emittingWidth);
    layer.stream.validate();
    int const axis = layer.axis;
    HybridFace::Parameters const parameters(axis, layer.side, layer.velocity, layer.opacity,
        layer.width, layer.area);
    auto uniform = [&]() {
        // Exactly representable interior samples independent of STL distributions.
        return (static_cast<double>(rng() >> 12) + .5) * 0x1p-52;
    };
    auto distance = [&](Packet const &p) {
        return layer.side * (p.position[axis] - layer.face[axis]);
    };

    // First sample the total leakage from the old reservoir. Re-entering
    // packets add to the next reservoir and cannot leak twice this step.
    HybridStep result{};
    result.J = J;
    double const birth = dt * uniform();
    Frame const faceFrame = metric(time + birth, layer.face);
    HybridFace const face(faceFrame, parameters);
    Packet emitted{layer.face, {}};
    double const radial = uniform(), azimuth = uniform();
    Force const recoil = face.release(result.J, emitted, dt, radial, azimuth);
    bool const emitting = emitted.momentum != Vec{};
    bool const thermal = dt > 0 && layer.emittingWidth > 0 && layer.stream.absorption > 0 &&
        layer.stream.equilibrium > 0;
    result.census.reserve(census.size() + emitting + thermal);
    if (emitting && deposit) {
        deposit(time + birth, layer.face, recoil);
    }

    auto transport = [&](Packet p, double elapsed) {
        if (!(distance(p) >= 0)) {
            throw std::domain_error("GR census starts inside the diffusion region");
        }
        for (unsigned events = 0; elapsed < dt; ++events) {
            if (events == 100000) {
                throw std::runtime_error("too many GR transport events, reduce dt");
            }
            double const now = time + elapsed;
            double const remaining = dt - elapsed;
            double const depth = -std::log(uniform());
            double const u = uniform(), w = uniform();
            Packet const initial = p;
            auto advance = [&](double h, double scattering) {
                p = initial;
                // stream was validated once above and uniform() draws strictly inside (0,1).
#ifndef NDEBUG
                return advancePacket(p, metric, now, h, layer.stream.velocity,
#else
                return advanceSegment(p, metric, now, h, layer.stream.velocity,
#endif
                    layer.stream.absorption, scattering, depth, u, w);
            };
            PacketStep step = advance(remaining, layer.stream.scattering);
            bool const enters = distance(p) < 0 || (distance(p) == 0 && distance(initial) > 0);
            if (enters) {
                // Locate the first crossing on the same midpoint trajectory.
                // No collision precedes it. The incident packet is attenuated
                // only up to the event, including when it starts on the face.
                double lo = 0, hi = step.elapsed;
                double const start = distance(initial);
                double const linear = hi * start / (start - distance(p));
                double h = linear;
                for (int i = 0; i < 56; ++i) {
                    step = advance(h, 0);
                    double const error = distance(p);
                    if (error == 0 || h == 0 || hi - lo <= 1.e-14 * remaining) {
                        break;
                    }
                    if (error < 0) {
                        hi = h;
                    } else {
                        lo = h;
                    }
                    h = .5 * (hi + lo);
                }
                p.position[axis] = layer.face[axis];
            }
            elapsed = step.elapsed >= remaining ? dt : elapsed + step.elapsed;
            if (deposit && (step.deposited.energy != 0 || step.deposited.momentum != Vec{})) {
                deposit(time + elapsed, p.position, step.deposited);
            }
            if (p.momentum == Vec{}) {
                return;
            }
            if (enters) {
                Frame const frame = metric(time + elapsed, p.position);
                double const r = uniform(), phi = uniform();
                Force const gain = HybridFace(frame, parameters).admit(result.J, p, r, phi);
                ++result.admissions;
                if (deposit) {
                    deposit(time + elapsed, p.position, gain);
                }
                if (p.momentum == Vec{}) {
                    return;
                }
            } else if (step.scattered) {
                ++result.scatterings;
            }
        }
        result.census.push_back(p);
    };
    if (emitting) {
        transport(emitted, birth);
    }
    if (thermal) {
        double const start = dt * uniform();
        Packet p{layer.face, {}};
        p.position[axis] += layer.side * uniform() * layer.emittingWidth;
        Frame const frame = metric(time + start, p.position);
        double const r = uniform(), phi = uniform();
        Force const gain = emitPacket(p, frame, layer.stream,
            layer.area * layer.emittingWidth * dt, r, phi);
        if (deposit) {
            deposit(time + start, p.position, gain);
        }
        if (p.momentum != Vec{}) {
            transport(p, start);
        }
    }
    for (Packet const &packet : census) {
        transport(packet, 0);
    }
    return result;
}

} // namespace grrad
