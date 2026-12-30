#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <random>
#include <span>
#include <stdexcept>
#include <vector>

#include "grrad_cuda_packet_data.cuh"
#include "grrad_cuda_packets.hpp"

namespace grrad::gpu {
namespace {

namespace raw = packets;
constexpr std::size_t batchSize = 1024;

raw::Vector vector(Vec const &v) {
    return std::bit_cast<raw::Vector>(v);
}

raw::Lower triad(Frame const &frame, bool inverse) {
    auto column = [&](Vec const &axis) {
        return inverse ? frame.fromCov(axis) : frame.lower(axis);
    };
    Vec const x = column({1, 0, 0}), y = column({0, 1, 0}), z = column({0, 0, 1});
    return {x[0], x[1], y[1], x[2], y[2], z[2]};
}

void nonnegative(double x) {
    if (!(x >= 0 && std::isfinite(x))) {
        throw std::domain_error("invalid GR CUDA packet or diffusion data");
    }
}

void segment(raw::Segment &s, Packet const &p, raw::Photon const &sample, Frame const &frame,
    Vec const &velocity, double h) {
    s.start = std::bit_cast<raw::Photon>(p);
    s.sample = sample;
    s.velocity = vector(velocity);
    s.duration = h;
    s.inverse = triad(frame, true);
    auto const &adm = frame.adm;
    s.lapse = adm.lapse;
    s.shift = vector(adm.shift);
    s.dLapse = vector(adm.dLapse);
    for (int i = 0; i < 3; ++i) {
        s.dShift[i] = vector(adm.dShift[i]);
        std::copy_n(adm.dSpatial[i].data(), 6, s.dSpatial[i]);
    }
}

struct Flight {
    raw::Travel ray;
    double dt;
};

struct Clock {
    std::size_t index;
    double path, lower, upper;
};

// The callback stays on the host. Each stage integrates all active paths
// on the GPU, including shorter retries for the scattering clock.
struct Transport {
    PacketMetric const &metric;
    Vec velocity;
    raw::Device device;
    std::vector<raw::Segment> stages;
    std::vector<raw::Travel> mid;
    std::vector<raw::Collision> collisions;
    std::vector<raw::Exchange> exchanges;
    std::vector<Clock> clocks;

    Transport(PacketMetric const &metric, Vec const &v) : metric(metric), velocity(v) {
        lorentz(v);
    }

    void trajectory(std::span<Packet const> start, double time, std::span<Flight> flights,
        std::span<Clock const> active = {}) {
        std::size_t const n = active.empty() ? start.size() : active.size();
        stages.resize(n);
        mid.resize(n);
        auto index = [&](std::size_t k) { return active.empty() ? k : active[k].index; };
        for (std::size_t k = 0; k < n; ++k) {
            std::size_t const i = index(k);
            auto const &p = start[i];
            segment(stages[k], p, std::bit_cast<raw::Photon>(p), metric(time, p.position),
                velocity, .5 * flights[i].dt);
        }
        device.run(stages.data(), mid.data(), n);
        for (std::size_t k = 0; k < n; ++k) {
            if (!(mid[k].path > 0)) {
                throw std::domain_error("invalid GR CUDA photon");
            }
            std::size_t const i = index(k);
            double const h = flights[i].dt;
            Frame const frame = metric(time + .5 * h, std::bit_cast<Vec>(mid[k].end.position));
            segment(stages[k], start[i], mid[k].end, frame, velocity, h);
        }
        device.run(stages.data(), mid.data(), n);
        for (std::size_t k = 0; k < n; ++k) {
            if (!(mid[k].path > 0)) {
                throw std::domain_error("invalid GR CUDA photon midpoint");
            }
            flights[index(k)].ray = mid[k];
        }
    }

    // An empty sample span requests ballistic propagation only. This lets
    // hybrid packets share CUDA work before the ordered random draws.
    void advance(std::span<Packet> photons, double time, double dt, double absorption,
        double scattering, std::span<PacketSample const> samples, std::span<PacketStep> steps,
        std::span<Flight> flights, bool predicted = false, bool generated = false) {
#ifndef NDEBUG
        generated = false;
#endif
        std::size_t const n = photons.size();
        for (std::size_t i = 0; i < n; ++i) {
            steps[i] = {};
            flights[i].dt = dt;
            if (!generated && !samples.empty()) {
                auto const &sample = samples[i];
                nonnegative(sample.scatterDepth);
                if (!(sample.radial >= 0 && sample.radial <= 1 &&
                        sample.azimuth >= 0 && sample.azimuth <= 1)) {
                    throw std::domain_error("invalid GR CUDA scattering samples");
                }
            }
        }
        if (!dt || !n) {
            return;
        }
        if (!predicted) {
            trajectory(photons, time, flights);
        }
        clocks.clear();
        if (scattering > 0) {
            for (std::size_t i = 0; i < n; ++i) {
                if (dt * (scattering * flights[i].ray.path) >= samples[i].scatterDepth) {
                    double const path = samples[i].scatterDepth / scattering;
                    steps[i].scattered = true;
                    clocks.push_back({i, path, 0, dt});
                    flights[i].dt = path / flights[i].ray.path;
                }
            }
        }
        for (int iteration = 0; iteration < 56 && !clocks.empty(); ++iteration) {
            trajectory(photons, time, flights, clocks);
            std::size_t next = 0;
            for (auto clock : clocks) {
                Flight &flight = flights[clock.index];
                double const residual = flight.dt * flight.ray.path - clock.path;
                if (std::abs(residual) <= 1.e-13 * clock.path) {
                    continue;
                }
                if (residual < 0) {
                    clock.lower = flight.dt;
                } else {
                    clock.upper = flight.dt;
                }
                double const guess = clock.path / flight.ray.path;
                flight.dt = guess > clock.lower && guess < clock.upper ?
                    guess : .5 * (clock.lower + clock.upper);
                clocks[next++] = clock;
            }
            clocks.resize(next);
        }
        if (!clocks.empty()) {
            throw std::runtime_error("GR CUDA packet clock failed to converge");
        }

        // The common transparent flight already has its final state from
        // the geodesic kernel. Preserve the endpoint metric validity check.
        if (!absorption && std::none_of(steps.begin(), steps.end(),
                [](PacketStep const &step) { return step.scattered; })) {
            for (std::size_t i = 0; i < n; ++i) {
                steps[i].elapsed = dt;
                auto const p = std::bit_cast<Packet>(flights[i].ray.end);
                packetMomentum(metric(time + dt, p.position), p);
                photons[i] = p;
            }
            return;
        }
        collisions.resize(n);
        exchanges.resize(n);
        for (std::size_t i = 0; i < n; ++i) {
            auto &step = steps[i];
            auto const &flight = flights[i];
            step.elapsed = flight.dt;
            auto const &end = flight.ray.end;
            Frame const frame = metric(time + flight.dt, std::bit_cast<Vec>(end.position));
            double const depth = absorption * flight.ray.path * flight.dt;
            double const survival = std::exp(-depth);
            step.scattered = step.scattered && survival != 0;
            raw::Collision &data = collisions[i];
            data = {end.momentum, vector(velocity), triad(frame, true), {}, survival,
                0, 0, 0, 0, step.scattered};
            if (step.scattered) {
                data.lower = triad(frame, false);
                double const angle = 2 * std::numbers::pi * samples[i].azimuth;
                data.mu = 2 * samples[i].radial - 1;
                data.cosine = std::cos(angle);
                data.sine = std::sin(angle);
            } else {
                data.absorbed = -std::expm1(-depth);
            }
        }
        device.run(collisions.data(), exchanges.data(), n);
        for (std::size_t i = 0; i < n; ++i) {
            auto const &event = exchanges[i];
            if (!std::isfinite(event.energyGain)) {
                throw std::domain_error("invalid GR CUDA photon endpoint");
            }
            steps[i].deposited = {event.energyGain, std::bit_cast<Vec>(event.impulse)};
            photons[i] = {std::bit_cast<Vec>(flights[i].ray.end.position),
                std::bit_cast<Vec>(event.momentum)};
        }
    }

    PacketStep single(Packet &packet, double time, double dt, double absorption,
        double scattering, PacketSample const &sample, Flight *trial = nullptr) {
        PacketStep result{};
        Flight f{};
        advance({&packet, 1}, time, dt, absorption, scattering, {&sample, 1}, {&result, 1},
            {trial ? trial : &f, 1}, trial != nullptr, true);
        return result;
    }
};

Force match(raw::Device &device, Frame const &frame, HybridFace::Parameters const &layer,
    double &J, Packet &packet, bool admit, double dt, double radial, double azimuth) {
    int const axis = layer.axis;
    Vec const &v = layer.velocity;
    // Use the same validated face coefficients as the scalar method. The
    // incoming projection, angular sampling and state changes run on device.
    HybridFace const face(frame, layer);
    double const fraction = admit ? face.acceptance() : face.leakage() * dt;
    if (!(fraction >= 0 && fraction <= 1)) {
        throw std::domain_error("invalid GR CUDA interface step");
    }
    double const w = layer.w, scale = std::sqrt(frame.inverse[axis][axis]);
    double const s = layer.side * frame.adm.shift[axis] / (frame.adm.lapse * scale);
    Vec normal{};
    normal[axis] = layer.side / scale;
    normal = frame.fromCov(normal);
    double const vn = dot(v, normal);
    double const b = w * (vn - s);
    double const a = std::sqrt(1 - s * s + b * b);
    double const coefficient = w * (w / (w + 1) * vn - s);
    for (int i = 0; i < 3; ++i) {
        normal[i] = (normal[i] + coefficient * v[i]) / a;
    }
    double const angle = 2 * std::numbers::pi * azimuth;
    raw::Match const input{triad(frame, false), triad(frame, true), vector(v), vector(normal),
        vector(packet.momentum), fraction, w * frame.volume * layer.width * layer.area,
        -b / a, J, radial, std::cos(angle), std::sin(angle), admit};
    raw::Transfer result;
    device.run(&input, &result, 1);
    nonnegative(result.J);
    J = result.J;
    packet.momentum = std::bit_cast<Vec>(result.exchange.momentum);
    return {result.exchange.energyGain, std::bit_cast<Vec>(result.exchange.impulse)};
}

} // namespace

void diffusionBatch(std::span<Frame const> frames, std::span<DiffusionCell const> cells,
    std::span<Moments> result) {
    if ((frames.size() != cells.size() && frames.size() != 1) || result.size() != cells.size()) {
        throw std::invalid_argument("GR CUDA diffusion batch size mismatch");
    }
    raw::Device device;
    std::size_t const maximum = std::min(batchSize, cells.size());
    std::vector<raw::Closure> input(maximum);
    std::vector<raw::Radiation> output(maximum);
    for (std::size_t offset = 0; offset < cells.size(); offset += maximum) {
        std::size_t const n = std::min(maximum, cells.size() - offset);
        for (std::size_t k = 0; k < n; ++k) {
            auto const &cell = cells[offset + k];
            auto const &frame = frames[frames.size() == 1 ? 0 : offset + k];
            nonnegative(cell.energy);
            nonnegative(cell.opacity);
            lorentz(cell.velocity);
            if (!cell.limited && !cell.opacity) {
                throw std::domain_error("ordinary GR CUDA diffusion needs positive extinction");
            }
            input[k] = {cell.energy, cell.opacity, cell.gradient.normal, vector(cell.velocity),
                vector(frame.fromCov(cell.gradient.spatial)), vector(cell.gradient.acceleration),
                cell.limited};
        }
        device.run(input.data(), output.data(), n);
        for (std::size_t k = 0; k < n; ++k) {
            nonnegative(output[k].energy);
            result[offset + k] = std::bit_cast<Moments>(output[k]);
        }
    }
}

void advancePackets(std::span<Packet> photons, PacketMetric const &metric, double time,
    double dt, Vec const &velocity, double absorption, double scattering,
    std::span<PacketSample const> samples, std::span<PacketStep> steps) {
    if (steps.size() != photons.size() || samples.size() != photons.size()) {
        throw std::invalid_argument("GR CUDA photon batch size mismatch");
    }
    nonnegative(dt);
    nonnegative(absorption);
    nonnegative(scattering);
    Transport engine(metric, velocity);
    std::vector<Flight> flights(std::min(batchSize, photons.size()));
    for (std::size_t offset = 0; offset < photons.size(); offset += batchSize) {
        std::size_t const n = std::min(photons.size() - offset, batchSize);
        engine.advance(photons.subspan(offset, n), time, dt, absorption, scattering,
            samples.subspan(offset, n), steps.subspan(offset, n), std::span(flights).first(n));
    }
}

PacketStep advancePacket(Packet &p, PacketMetric const &metric, double time, double dt,
    Vec const &velocity, double absorption, double scattering, double scatterDepth,
    double radial, double azimuth) {
    PacketSample const sample{scatterDepth, radial, azimuth};
    PacketStep result;
    advancePackets({&p, 1}, metric, time, dt, velocity, absorption, scattering,
        {&sample, 1}, {&result, 1});
    return result;
}

HybridStep advanceHybrid(std::span<Packet const> census, double J, HybridLayer const &layer,
    PacketMetric const &metric, double time, double dt, std::mt19937_64 &rng,
    PacketDeposit const &deposit) {
    nonnegative(dt);
    nonnegative(J);
    nonnegative(layer.emittingWidth);
    layer.stream.validate();
    int const axis = layer.axis;
    HybridFace::Parameters const parameters(axis, layer.side, layer.velocity, layer.opacity,
        layer.width, layer.area);
    Transport engine(metric, layer.stream.velocity);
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
    Packet emitted{layer.face, {}};
    double const radial = uniform(), azimuth = uniform();
    Force const recoil = match(engine.device, faceFrame, parameters, result.J, emitted, false,
        dt, radial, azimuth);
    bool const emitting = emitted.momentum != Vec{};
    bool const thermal = dt > 0 && layer.emittingWidth > 0 && layer.stream.absorption > 0 &&
        layer.stream.equilibrium > 0;
    result.census.reserve(census.size() + emitting + thermal);
    if (emitting && deposit) {
        deposit(time + birth, layer.face, recoil);
    }

    auto transport = [&](Packet p, double elapsed, Flight *trial = nullptr) {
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
                return engine.single(p, now, h, layer.stream.absorption, scattering,
                    {depth, u, w}, trial);
            };
            PacketStep step = advance(remaining, layer.stream.scattering);
            trial = nullptr;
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
                Force const gain = match(engine.device, frame, parameters, result.J, p, true, 0, r, phi);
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
    // The first full-flight predictor uses no random numbers. Batch these
    // independent stages, then finish events in census order so scatterings
    // and face returns draw exactly the original serial random stream.
    std::vector<Flight> predictor(std::min(batchSize, census.size()));
    for (std::size_t offset = 0; offset < census.size(); offset += batchSize) {
        std::size_t const n = std::min(census.size() - offset, batchSize);
        auto const input = census.subspan(offset, n);
        if (dt > 0) {
            for (std::size_t k = 0; k < n; ++k) {
                predictor[k].dt = dt;
            }
            engine.trajectory(input, time, std::span(predictor).first(n));
        }
        for (std::size_t k = 0; k < n; ++k) {
            transport(input[k], 0, &predictor[k]);
        }
    }
    return result;
}

} // namespace grrad::gpu
