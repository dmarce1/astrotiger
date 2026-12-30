#include <algorithm>
#include <cassert>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <utility>

#include "polar_cap_gap.hpp"

namespace radiation::gap {
namespace {

constexpr double fourPi = 4 * std::numbers::pi;
constexpr double tolerance = 64 * std::numeric_limits<double>::epsilon();

bool positive(double x) {
    return x > 0 && std::isfinite(x);
}

double q(Sign sign) {
    return e * static_cast<int>(sign);
}

void count(Flow &flow, Particle const &particle, double alpha) {
    (particle.sign == Sign::electron ? flow.electrons : flow.positrons) += particle.weight;
    flow.energy += rest * particle.weight * alpha * particle.p.gamma();
}

double dot(Vector const &a, Vector const &b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

Vector cross(Vector const &a, Vector const &b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

}    // namespace

double Momentum::gamma() const {
    return std::sqrt(1 + parallel * parallel + perpendicular * perpendicular);
}

Geometry Geometry::uniform(std::size_t n, double ds, double area, double rho) {
    if (n == 0 || n >= std::vector<double>().max_size() - 1) {
        throw std::invalid_argument("Invalid polar gap link count");
    }
    return {ds, std::vector<double>(n, area), std::vector<double>(n + 1, 1),
        std::vector<double>(n + 1, rho)};
}

Tube::Tube(Geometry geometry, double surfaceE, std::vector<Particle> initial)
  : mesh_(std::move(geometry))
  , particles_(std::move(initial)) {
    auto const n = mesh_.area.size();
    if (!n || !positive(mesh_.ds) || !positive(n * mesh_.ds) || mesh_.lapse.size() != n + 1 ||
        mesh_.corotation.size() != n + 1 || !std::isfinite(surfaceE) ||
        !std::ranges::all_of(mesh_.area, positive) || !std::ranges::all_of(mesh_.lapse, positive)) {
        throw std::invalid_argument("Invalid polar gap geometry or field");
    }
    tapered_ = std::ranges::any_of(mesh_.area, [&](double a) { return a != mesh_.area[0]; });
    maxStep_ = mesh_.ds / (c * std::ranges::max(mesh_.lapse));
    for (auto const &particle : particles_) {
        validate(particle);
    }

    // Integrate Gauss once, using flux storage for the initial deposition.
    flux_.resize(n + 2);
    depositNodes(std::span(flux_).subspan(1));
    flux_[0] = mesh_.area.front() * surfaceE / fourPi;
    for (std::size_t i = 0; i <= n; ++i) {
        double const area = (i ? mesh_.area[i - 1] : 0) + (i < n ? mesh_.area[i] : 0);
        double const background = mesh_.corotation[i] * (.5 * mesh_.ds * area);
        flux_[i + 1] = flux_[i] + (flux_[i + 1] - background);
        if (!std::isfinite(flux_[i + 1])) {
            throw std::invalid_argument("Invalid polar gap charge");
        }
    }
    // Stationary corotation is now encoded in Gauss. Reuse the buffer.
    mid_ = std::move(mesh_.corotation);
    mid_.resize(n);
    charge_.resize(n + 2);
}

std::size_t Tube::link(double s) const {
    auto const i = std::min(static_cast<std::size_t>(s / mesh_.ds), mesh_.area.size() - 1);
    // Correct for division rounding at a node represented by i*ds.
    if (s < i * mesh_.ds) {
        return i - 1;
    }
    return i + (i + 1 < mesh_.area.size() && s >= (i + 1) * mesh_.ds);
}

double Tube::lapse(double s) const {
    auto const i = link(s);
    return std::lerp(mesh_.lapse[i], mesh_.lapse[i + 1], (s - i * mesh_.ds) / mesh_.ds);
}

void Tube::validate(Particle const &particle, bool surface) const {
    auto const &[s, p, weight, sign] = particle;
    if (!((surface ? s == 0 : positive(s)) && s < mesh_.area.size() * mesh_.ds && positive(weight) &&
            (sign == Sign::electron || sign == Sign::positron) && p.perpendicular >= 0 &&
            std::isfinite(p.gamma()) && (!tapered_ || p.perpendicular == 0))) {
        throw std::invalid_argument("Invalid lepton or nonzero pitch on a tapered tube");
    }
}

double Tube::supply(Sign sign, double weight, Momentum p) {
    Particle const particle{0, p, weight, sign};
    validate(particle, true);
    if (p.parallel <= 0) {
        throw std::invalid_argument("Surface supply must be outward");
    }
    particles_.push_back(particle);
    double const charge = weight * q(sign);
    flux_[0] -= charge;
    supplied_ += charge;
    return rest * mesh_.lapse.front() * weight * p.gamma();
}

double Tube::inject(double s, double weight, Momentum electron, Momentum positron) {
    Particle const minus{s, electron, weight, Sign::electron};
    Particle const plus{s, positron, weight, Sign::positron};
    validate(minus);
    validate(plus);
    particles_.insert(particles_.end(), {minus, plus});
    return rest * lapse(s) * weight * (electron.gamma() + positron.gamma());
}

double Tube::cool(std::size_t index, double loss) {
    auto &particle = particles_.at(index);
    auto &p = particle.p;
    double const u2 = p.parallel * p.parallel + p.perpendicular * p.perpendicular;
    double const kinetic = u2 / (1 + p.gamma());
    if (!(loss >= 0 && loss <= kinetic)) {
        throw std::invalid_argument("Radiative recoil exceeds available kinetic energy");
    }
    if (loss > 0) {
        double const after = kinetic - loss;
        double const scale = std::sqrt(after * (2 + after) / u2);
        p.parallel *= scale;
        p.perpendicular *= scale;
    }
    return rest * lapse(particle.s) * particle.weight * loss;
}

std::vector<double> Tube::nodalCharge() const {
    std::vector<double> result(mesh_.lapse.size());
    depositNodes(result);
    return result;
}

void Tube::depositNodes(std::span<double> result) const {
    for (auto const &particle : particles_) {
        auto const i = link(particle.s);
        double const charge = q(particle.sign) * particle.weight;
        double const right = charge * ((particle.s - i * mesh_.ds) / mesh_.ds);
        result[i] += charge - right;
        result[i + 1] += right;
    }
}

Flow Tube::inventory() const {
    Flow result;
    for (auto const &particle : particles_) {
        count(result, particle, lapse(particle.s));
    }
    return result;
}

double Tube::electric(std::size_t face) const {
    return fourPi * flux_.at(face) / mesh_.area[std::clamp(face, std::size_t{1}, mesh_.area.size()) - 1];
}

double Tube::voltage() const {
    double sum = 0;
    for (std::size_t i = 0; i < mid_.size(); ++i) {
        sum += .5 * (mesh_.lapse[i] + mesh_.lapse[i + 1]) * electric(i + 1);
    }
    return sum * mesh_.ds;
}

double Tube::fieldEnergy() const {
    double sum = 0;
    for (std::size_t i = 0; i < mid_.size(); ++i) {
        sum += .25 * (mesh_.lapse[i] + mesh_.lapse[i + 1]) * electric(i + 1) * flux_[i + 1];
    }
    return sum * mesh_.ds;
}

// Push through a piecewise constant redshifted field. Split at momentum
// reversals as well as nodes so that even a brief excursion out is absorbed.
// Each monotone piece obeys rest * delta(alpha gamma) = q * mid * delta(s).
template <bool deposit>
int Tube::move(Particle &particle, double dt) {
    auto &[s, p, weight, sign] = particle;
    double &u = p.parallel;
    double const transverse2 = 1 + p.perpendicular * p.perpendicular;
    double const ds = mesh_.ds;
    auto const &alpha = mesh_.lapse;
    double const force = q(sign) * c / rest;
    auto i = link(s);
    double gamma = std::sqrt(transverse2 + u * u);
    for (int pieces = 0; dt > 0; ++pieces) {
        if (pieces == 64) {
            throw std::runtime_error("Unresolved trapping near a gap node, reduce dt");
        }
        if (u == 0 && s == (i + 1) * ds && i + 1 < mid_.size()) {
            ++i;
        }
        if (s == i * ds && i) {
            if (u == 0) {
                // At a potential minimum the particle can remain at rest.
                double const left = force * mid_[i - 1] - c * gamma * (alpha[i] - alpha[i - 1]) / ds;
                double const right = force * mid_[i] - c * gamma * (alpha[i + 1] - alpha[i]) / ds;
                if ((left >= 0 && right <= 0) || left + right == 0) {
                    return 0;
                }
                if (left + right < 0) {
                    --i;
                }
            } else if (u < 0) {
                --i;
            }
        }
        double const grad = (alpha[i + 1] - alpha[i]) / ds;
        double const a0 = alpha[i] + grad * (s - i * ds);
        double const f = force * mid_[i];
        double const gravity = c * grad;
        // Solve u1 + k gamma1 = b with |k| < 1/2, then use the
        // discrete derivative of gamma for the coordinate displacement.
        double const k = .5 * gravity * dt;
        double const b = u + f * dt - k * gamma;
        double const den = 1 - k * k;
        double next = grad == 0 ? b : (b - k * std::sqrt(b * b + den * transverse2)) / den;
        double duration = dt;
        if ((u > 0 && next < 0) || (u < 0 && next > 0)) {
            duration = -u / (f - .5 * gravity * (gamma + std::sqrt(transverse2)));
            next = 0;
        }
        double gamma1 = std::sqrt(transverse2 + next * next);
        double const speed = c * (u + next) / (gamma + gamma1);
        double const distance = duration * speed * a0 / (1 - .5 * duration * speed * grad);
        bool const forward = speed > 0;
        std::size_t const node = i + forward;
        double const edge = node * ds;
        if (s == edge && speed != 0) {
            // A cooled particle at the stellar surface can return immediately.
            if (node == 0 || node == mid_.size()) {
                return forward ? 1 : -1;
            }
            i = node;
            continue;
        }
        double end = s + distance;
        bool const hit = forward ? distance >= edge - s : speed < 0 && distance <= edge - s;
        if (!hit && end == edge && speed != 0) {
            end = std::nextafter(edge, s);
        }
        if (hit) {
            // Recover momentum from work up to the node, avoiding gamma^2-1
            // cancellation near a turn. Use only the time to first contact.
            end = edge;
            double const dg = (f / c - grad * gamma) * (edge - s) / alpha[node];
            gamma1 = gamma + dg;
            next = std::copysign(std::sqrt(std::max(0., u * u + dg * (2 * gamma + dg))), speed);
            duration = 2 * (edge - s) * (gamma + gamma1) / (c * (a0 + alpha[node]) * (u + next));
        }
        assert(duration > 0 && std::isfinite(duration) && std::isfinite(next));
        if constexpr (deposit) {
            charge_[i + 1] += q(sign) * weight * ((end - s) / ds);
        }
        u = next;
        gamma = gamma1;
        s = end;
        dt -= duration;
        if (hit) {
            if (!node || node == mid_.size()) {
                return forward ? 1 : -1;
            }
            i = node;
        }
    }
    return 0;
}

Exchange Tube::advance(double dt, double current) {
    if (!positive(dt) || dt > maxStep_ || !std::isfinite(current)) {
        throw std::invalid_argument("Invalid gap current or step beyond one light crossing");
    }
    double const driven = current * dt;
    auto const coefficient = [&](std::size_t i) {
        return .5 * fourPi * (mesh_.lapse[i] + mesh_.lapse[i + 1]) / mesh_.area[i];
    };
    for (std::size_t i = 0; i < mid_.size(); ++i) {
        mid_[i] = coefficient(i) * (flux_[i + 1] + .5 * driven);
    }

    // Iterate only the link fields. Replay the converged trajectories for
    // in-place compaction, avoiding a second particle array and rollback.
    for (int iteration = 0;; ++iteration) {
        if (iteration == 48) {
            throw std::runtime_error("Gap midpoint did not converge, reduce dt");
        }
        std::fill(charge_.begin(), charge_.end(), 0.);
        for (auto particle : particles_) {
            int const exit = move<true>(particle, dt);
            if (exit) {
                charge_[exit < 0 ? 0 : charge_.size() - 1] += exit * q(particle.sign) * particle.weight;
            }
        }
        bool converged = true;
        for (std::size_t i = 0; i < mid_.size(); ++i) {
            double const scale = coefficient(i);
            double const old = flux_[i + 1];
            double const through = charge_[i + 1];
            double const field = scale * (old + .5 * (driven - through));
            double const norm = std::abs(old) + std::abs(driven) + std::abs(through);
            if (!(std::abs(field - mid_[i]) <= tolerance * scale * norm)) {
                mid_[i] = field;
                converged = false;
            }
        }
        if (converged) {
            break;
        }
    }

    Exchange result;
    std::size_t kept = 0;
    for (auto particle : particles_) {
        int const exit = move<false>(particle, dt);
        if (!exit) {
            particles_[kept++] = particle;
        } else if (exit < 0) {
            count(result.returned, particle, mesh_.lapse.front());
        } else {
            count(result.escaped, particle, mesh_.lapse.back());
        }
    }
    particles_.resize(kept);
    flux_.front() += driven - charge_.front();
    flux_.back() += driven - charge_.back();
    charge_.front() += supplied_;    // Supply already updated the surface flux.
    supplied_ = 0;
    for (std::size_t i = 0; i < mid_.size(); ++i) {
        double const through = charge_[i + 1];
        double &flux = flux_[i + 1];
        double const change = driven - through;
        double const drop = mesh_.ds * coefficient(i) * (flux + .5 * change);
        result.driver += driven * drop;
        result.work += through * drop;
        flux += change;
    }
    return result;
}

// Higuera & Cary (2017), Eqs. (14)-(20). Prescribed local fields only.
void Orbit::advance(Sign sign, Vector const &electric, Vector const &magnetic, double dt) {
    if (!positive(dt) || (sign != Sign::electron && sign != Sign::positron)) {
        throw std::invalid_argument("Invalid orbit step or charge");
    }
    double const half = .5 * dt * q(sign) * c / rest;
    Vector beta, minus;
    for (int d = 0; d < 3; ++d) {
        if (!std::isfinite(electric[d]) || !std::isfinite(magnetic[d]) ||
            !std::isfinite(momentum[d]) || !std::isfinite(position[d])) {
            throw std::invalid_argument("Nonfinite local orbit input");
        }
        beta[d] = half * magnetic[d];
        minus[d] = momentum[d] + half * electric[d];
    }
    double const b2 = dot(beta, beta);
    double const along = dot(minus, beta);
    double const a = 1 + dot(minus, minus) - b2;
    double const r = b2 + along * along;
    double const root = std::sqrt(a * a + 4 * r);
    double const g2 = a >= 0 ? .5 * (a + root) : 2 * r / (root - a);
    double const g = std::sqrt(g2);
    auto const turn = cross(minus, beta);
    for (int d = 0; d < 3; ++d) {
        double const mean = (g2 * minus[d] + g * turn[d] + along * beta[d]) / (g2 + b2);
        momentum[d] = 2 * mean - momentum[d];
        position[d] += c * dt * mean / g;
    }
}

}    // namespace radiation::gap
