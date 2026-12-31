#include <algorithm>
#include <cmath>
#include <limits>
#include <random>
#include <stdexcept>
#include <tuple>
#include <utility>

#include "physical_constants.hpp"
#include "curvature_synchrotron.hpp"
#include "kinetic_magnetic_pairs.hpp"
#include "polar_cap_cascade.hpp"

namespace radiation::cascade {
namespace {

using gap::c;
using gap::rest;
using magnetic::Mode;
constexpr double fieldUnit = magnetic::criticalGauss;
constexpr double lambda = PhysicalConstants::electronReducedComptonWavelength<double>();

void add(Light &dst, Light x) {
    dst.number += x.number;
    dst.energy += x.energy;
}

void add(gap::Flow &dst, gap::Flow x) {
    dst.electrons += x.electrons;
    dst.positrons += x.positrons;
    dst.energy += x.energy;
}

std::size_t band(double energy) {
    return std::upper_bound(lower.begin(), lower.end(), energy) - lower.begin() - 1;
}

// Tabulate the universal curvature function once, including both tails.
// Each entry carries a fraction of power and its number-weighted mean x.
struct Shape {
    struct Bin {
        double fraction, x;
    };
    std::vector<Bin> bins;
    double scale;

    explicit Shape(int resolution) {
        auto const orbit = emission::Orbit::curvature(1.e7);
        double const chi = 1.e5 * lambda;
        double const critical = 1.5e6 * chi;
        std::vector<double> edges{0};
        for (int i = -5 * resolution; i <= 5 * resolution; ++i) {
            edges.push_back(critical * std::exp2(double(i) / resolution));
        }
        edges.push_back(std::numeric_limits<double>::infinity());
        std::vector<emission::Rate> rates(edges.size() - 1);
        auto const spec = orbit.spectrum(1.e6, edges, rates);
        scale = spec.loss / (chi * chi);
        bins.reserve(rates.size());
        for (auto const &rate : rates) {
            bins.push_back({rate.power / spec.loss, rate.power / (rate.photons * spec.critical)});
        }
    }
};

struct Direction {
    double along, normal, binormal;    // local (+s, bend normal, binormal)
};

// Static geometry permits tracing once at emission. Only conversions and
// non-tangent escapes need individual events. The field is checked live.
struct Event {
    double due, s, epsilon, nx, ny;
    magnetic::Pair pair;
    bool decay;

    bool operator<(Event const &other) const {
        return due > other.due;
    }
};

// Combine curvature sources only inside one spatial link, propagation
// direction and critical-energy interval. Retain number and energy exactly.
struct Source {
    std::size_t link;
    int direction, group;
    double energy, scaled, moment;
    auto key() const {
        return std::tuple(link, direction, group);
    }
};

FieldLine validate(FieldLine line, Options const &options, std::vector<gap::Particle> const &initial) {
    auto const n = line.geometry.area.size();
    double const ds = line.geometry.ds;
    if (n == 0 || line.turn.size() != n || line.gauss.size() != n ||
        !(options.dt > 0 && options.dt <= ds / c && std::isfinite(n * ds)) ||
        options.bandsPerOctave < 1 || options.bandsPerOctave > 128 ||
        options.angleSteps < 1 || options.angleSteps > 1024 ||
        !(options.angleScale >= .9 && options.angleScale <= 1.1) ||
        !(options.electricRatio >= 0 && options.electricRatio <= .001) ||
        !options.packetLimit || initial.size() > options.packetLimit ||
        !(n * ds / (c * options.dt) < options.packetLimit)) {
        throw std::invalid_argument("Invalid cascade grid, time step, resolution or capacity");
    }
    for (double a : line.geometry.lapse) {
        if (a != 1) {
            throw std::invalid_argument("Use local flat proper distances and seconds");
        }
    }
    double total = 0;
    for (std::size_t i = 0; i < n; ++i) {
        total += std::abs(line.turn[i]);
        if (!(line.gauss[i] > 0 && line.gauss[i] <= 10 * fieldUnit && total <= .1)) {
            throw std::invalid_argument("Invalid guide field or excessive tube bend");
        }
    }
    for (auto const &p : initial) {
        if (p.p.perpendicular != 0) {
            throw std::invalid_argument("Cascade input leptons must be in the ground state");
        }
    }
    return line;
}

}    // namespace

struct Discharge::State {
    Options opt;
    double ds, length, flight;
    std::vector<double> field, turn;
    int orientation;
    gap::Tube tube;
    Shape shape;
    std::mt19937_64 random;
    std::vector<Source> sources;
    std::vector<Event> events;
    std::vector<std::array<Spectrum, 2>> arrivals;
    Record data;
    std::size_t tick = 0;
    double totalTurn = 0;
    bool failed = false;

    State(FieldLine line, double surface, Options options, std::vector<gap::Particle> initial)
      : opt(options)
      , ds(line.geometry.ds)
      , length(ds * line.gauss.size())
      , flight(c * opt.dt)
      , field(std::move(line.gauss))
      , turn(std::move(line.turn))
      , orientation(line.outwardB ? 1 : -1)
      , tube(std::move(line.geometry), surface, std::move(initial))
      , shape(opt.bandsPerOctave)
      , random(opt.seed)
      , arrivals(static_cast<std::size_t>(std::ceil(length / flight)) + 1) {
        for (double a : turn) {
            totalTurn += std::abs(a) * opt.angleScale;
        }
        checkField();
    }

    double uniform() {
        return double(random() >> 11) * 0x1p-53;
    }

    // No boost removes E_parallel. Require explicit permission and check
    // Katkov's small parameters at every accepted field endpoint.
    void checkField() {
        if (!opt.convert) {
            return;
        }
        for (std::size_t i = 0; i < field.size(); ++i) {
            double const e = std::abs(tube.electric(i + 1));
            double const ratio = e / field[i], delta = ratio * ratio * fieldUnit / field[i];
            if (ratio > opt.electricRatio || delta > .001 || e > 1.e-4 * fieldUnit) {
                throw std::domain_error("Magnetic-only conversion outside permitted parallel field");
            }
            data.maxRatio = std::max(data.maxRatio, ratio);
            data.maxDelta = std::max(data.maxDelta, delta);
            data.maxElectric = std::max(data.maxElectric, e);
        }
    }

    void push(Event const &event) {
        if (events.size() >= opt.packetLimit) {
            throw std::length_error("Cascade pending event capacity exceeded");
        }
        events.push_back(event);
        std::push_heap(events.begin(), events.end());
    }

    // Rotate the tangent through the prescribed planar arc. Hold the
    // longitudinal projection at launch fixed for ballistic 1-D transport.
    bool trace(double start, double eps, double weight, Direction n, Mode mode, bool decay, double born) {
        auto draw = [&] { return uniform(); };
        double depth;
        do {
            depth = -std::log1p(-uniform());
        } while (depth == 0);
        magnetic::Ray ray(eps, mode, weight, depth);
        double s = start;
        int const step = n.along > 0 ? 1 : -1;
        auto i = std::min(static_cast<std::size_t>(s / ds), field.size() - 1);
        if (step < 0 && i && s <= i * ds) {
            --i;
        }
        double const speed = std::abs(n.along);
        if (speed <= totalTurn) {
            throw std::domain_error("Convertible oblique photon requires transverse ray tracing");
        }
        while (i < field.size()) {
            double const edge = (i + (step > 0)) * ds;
            double const width = edge - s;
            if (width * step > 0) {
                double const angle = opt.angleScale * turn[i] * (width / ds);
                double const path = std::abs(width) / speed;
                // Split also at an extremum of sin(theta) (n_normal = 0).
                double const zero = std::atan(n.normal / n.along);
                double const split = angle != 0 ? zero / angle : -1;
                auto const at = [&](double f) {
                    return n.normal * std::cos(f * angle) - n.along * std::sin(f * angle);
                };
                double last = 0;
                double sine = std::hypot(n.normal, n.binormal);
                auto const part = [&](double f) {
                    double const finish = std::hypot(at(f), n.binormal);
                    double const before = ray.distanceCm();
                    magnetic::Segment const seg{path * (f - last) / c, field[i], 0, sine, finish,
                        orientation * step};
                    bool const hit = ray.advance(seg, draw, [&](magnetic::Pair const &pair) {
                        double const fraction = last + (pair.distanceCm - before) / path;
                        double const site = s + fraction * width;
                        double const x = at(fraction), y = n.binormal;
                        double const norm = std::hypot(x, y);
                        if (!(site > 0 && site < length && norm > 0)) {
                            throw std::domain_error("Unresolved conversion at tube boundary");
                        }
                        push({born + pair.distanceCm / c, site, eps, x / norm, y / norm,
                            pair, decay});
                    });
                    last = f;
                    sine = finish;
                    return hit;
                };
                for (int j = 1; j <= opt.angleSteps; ++j) {
                    double const end = double(j) / opt.angleSteps;
                    if ((last < split && split < end && part(split)) || part(end)) {
                        return true;
                    }
                }
                n = {n.along * std::cos(angle) + n.normal * std::sin(angle), at(1), n.binormal};
            }
            s = edge;
            if (!i && step < 0) {
                break;
            }
            i += step;
        }
        return false;
    }

    void launch(double s, double eps, double weight, Direction n, bool decay, double born) {
        bool const out = n.along > 0;
        if (opt.convert && eps * (std::hypot(n.normal, n.binormal) + totalTurn) >= 2) {
            // Medin & Lai's curvature polarization split. Treat the
            // spin-averaged fundamental as unpolarized.
            double const fraction = decay ? .5 : .875;
            bool const a = trace(s, eps, weight * fraction, n, Mode::parallel, decay, born);
            bool const b = trace(s, eps, weight * (1 - fraction), n, Mode::perpendicular, decay, born);
            if (a && b) {
                return;
            }
            weight *= a ? 1 - fraction : b ? fraction : 1;
        }
        double const distance = out ? length - s : s;
        if (decay) {
            double const travel = n.along == 0 ? std::numeric_limits<double>::infinity()
                                                : distance / (c * std::abs(n.along));
            magnetic::Pair empty{};
            empty.weight = weight;
            push({born + travel, out ? length : 0, eps, 0, 0, empty, true});
        } else {
            auto const delay = std::max<std::size_t>(1, std::ceil(distance / flight));
            auto &dst = arrivals[(tick + delay) % arrivals.size()][out][band(eps)];
            add(dst, {weight, weight * eps * rest});
        }
    }

    void emit() {
        sources.clear();
        auto const particles = tube.particles();
        for (std::size_t j = 0; j < particles.size(); ++j) {
            auto const &p = particles[j];
            double const gamma = p.p.gamma();
            if (gamma <= 10) {
                continue;
            }
            auto const i = std::min(std::size_t(p.s / ds), field.size() - 1);
            double const bend = lambda * (std::abs(turn[i]) / ds);
            if (bend == 0) {
                continue;
            }
            double const chi = gamma * gamma * bend;
            if (chi > .01 || gamma * bend > .1 * (field[i] / fieldUnit)) {
                throw std::domain_error("Quantum curvature emission or excessive guiding drift");
            }
            double const z = opt.dt * shape.scale * chi * chi / gamma;
            if (z > .1) {
                throw std::domain_error("Unresolved curvature cooling, reduce dt");
            }
            // Exact cooling at fixed radius. Use midpoint gamma for shape.
            double const loss = std::min(gamma - 10, -gamma * std::expm1(-std::log1p(3 * z) / 3));
            double const mid = gamma - .5 * loss;
            double const critical = 1.5 * mid * mid * mid * bend;
            double const u = std::abs(p.p.parallel);
            int const dir = p.p.parallel > 0 ? 1 : -1;
            double const energy = tube.cool(j, loss);
            if (energy == 0) {
                continue;
            }
            double const v = std::abs(p.p.parallel);
            double const extra = (1 / (gamma + u) + 1 / (gamma - loss + v)) / (u + v);
            data.curvatureImpulse += dir * (energy / rest) * extra;
            int const group = static_cast<int>(std::floor(opt.bandsPerOctave * std::log2(critical)));
            sources.push_back({i, dir, group, energy, energy / critical, p.s * energy});
        }
        std::sort(sources.begin(), sources.end(),
            [](Source const &a, Source const &b) { return a.key() < b.key(); });
        for (auto it = sources.begin(); it != sources.end();) {
            Source src = *it++;
            while (it != sources.end() && it->key() == src.key()) {
                src.energy += it->energy;
                src.scaled += it->scaled;
                src.moment += it->moment;
                ++it;
            }
            double const critical = src.energy / src.scaled;
            double const s = std::clamp(src.moment / src.energy, 0., std::nextafter(length, 0.));
            data.curvature.energy += src.energy;
            for (auto const &bin : shape.bins) {
                double const eps = bin.x * critical;
                double const count = src.energy * bin.fraction / (rest * eps);
                if (count > 0) {
                    data.curvature.number += count;
                    launch(s, eps, count, {double(src.direction), 0, 0}, false, tick * opt.dt);
                }
            }
        }
    }

    void consume(Event &event) {
        auto &[due, site, eps, x, y, pair, decay] = event;
        Light const packet{pair.weight, pair.weight * eps * rest};
        if (site == 0 || site == length) {
            add((site == 0 ? data.downward : data.upward)[band(eps)], packet);
            return;
        }
        if (tube.particles().size() + 2 > opt.packetLimit) {
            throw std::length_error("Cascade particle capacity exceeded");
        }
        if (pair.electron.level > 1 || pair.positron.level > 1) {
            throw std::domain_error("Missing decay kernel above first excited Landau level");
        }
        if (data.firstTime < 0) {
            data.firstTime = due;
            data.firstPosition = site;
            data.firstFlight = pair.distanceCm;
        }
        if (decay) {
            data.fromDecay += pair.weight;
        }
        add(data.absorbed, packet);
        for (bool minus : {true, false}) {
            auto const &l = minus ? pair.electron : pair.positron;
            if (l.level == 0) {
                continue;
            }
            // Conservative upper estimate of the spin-averaged 1->0
            // decay length (Baring et al. 2005, Eqs. 16-18).
            double const b = .5 * l.perpendicular * l.perpendicular;
            double const path = 2 * lambda * l.gamma() /
                (fineStructure * b * (1 - 1 / std::sqrt(1 + 2 * b)));
            if (path > .1 * flight) {
                throw std::domain_error("Fundamental decay is not prompt on this time grid");
            }
            auto const photon = magnetic::decayFundamental(pair, minus, [&] { return uniform(); });
            double const a = photon.transverse1 / photon.energy;
            double const b2 = orientation * photon.transverse2 / photon.energy;
            Direction const n{orientation * photon.parallel / photon.energy,
                a * x - b2 * y, a * y + b2 * x};
            add(data.cyclotron, {pair.weight, rest * photon.energy * pair.weight});
            launch(site, photon.energy, pair.weight, n, true, due);
        }
        // The converter has already subtracted both photon momenta.
        double const a = pair.weight * pair.recoil1, b = orientation * pair.weight * pair.recoil2;
        data.normalImpulse += a * x - b * y;
        data.binormalImpulse += a * y + b * x;
        data.injected += tube.inject(site, pair, orientation > 0);
    }

    void move(double dt, double current, int levels) {
        gap::Exchange step;
        try {
            step = tube.advance(dt, current);
        } catch (std::runtime_error const &) {
            if (levels == 0) {
                throw;
            }
            ++data.retries;
            move(.5 * dt, current, levels - 1);
            move(.5 * dt, current, levels - 1);
            return;
        }
        data.driver += step.driver;
        data.work += step.work;
        add(data.returned, step.returned);
        add(data.escaped, step.escaped);
        checkField();
    }

    void advance(double current) {
        if (failed || !std::isfinite(current)) {
            throw std::invalid_argument("Invalid cascade restart or current");
        }
        failed = true;
        emit();
        move(opt.dt, current, 12);
        ++tick;
        auto &arrived = arrivals[tick % arrivals.size()];
        for (std::size_t i = 0; i < lower.size(); ++i) {
            add(data.downward[i], arrived[0][i]);
            add(data.upward[i], arrived[1][i]);
        }
        arrived = {};
        while (!events.empty() && events.front().due <= tick * opt.dt) {
            std::pop_heap(events.begin(), events.end());
            auto next = events.back();
            events.pop_back();
            consume(next);
        }
        failed = false;
    }
};

Discharge::Discharge(FieldLine line, double surfaceE, Options options,
    std::vector<gap::Particle> initial) {
    auto checked = validate(std::move(line), options, initial);
    state_ = std::make_unique<State>(std::move(checked), surfaceE, options, std::move(initial));
}

Discharge::~Discharge() = default;

void Discharge::supply(gap::Sign sign, double weight, double outwardMomentum) {
    auto &s = *state_;
    if (s.failed || s.tube.particles().size() >= s.opt.packetLimit) {
        throw std::length_error("Invalid cascade restart or surface capacity exceeded");
    }
    auto const energy = s.tube.supply(sign, weight, {outwardMomentum});
    auto &flow = s.data.supply;
    (sign == gap::Sign::electron ? flow.electrons : flow.positrons) += weight;
    flow.energy += energy;
}

void Discharge::advance(double current) {
    state_->advance(current);
}

double Discharge::time() const {
    return state_->tick * state_->opt.dt;
}

gap::Tube const &Discharge::tube() const {
    return state_->tube;
}

Record const &Discharge::record() const {
    return state_->data;
}

Light Discharge::inFlight() const {
    Light light;
    for (auto const &slot : state_->arrivals) {
        for (auto const &spectrum : slot) {
            for (auto bin : spectrum) {
                add(light, bin);
            }
        }
    }
    for (auto const &event : state_->events) {
        add(light, {event.pair.weight, rest * event.pair.weight * event.epsilon});
    }
    return light;
}

}    // namespace radiation::cascade
