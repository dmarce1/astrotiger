#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <random>
#include <stdexcept>
#include <utility>

#include "coherent_radio_detail.hpp"

namespace radiation::radio {
namespace detail {

    void validate(Case const &p) {
        if (p.resolution < 8 || p.resolution > 64 || p.resolution % 4 || p.subcycles < 2 ||
            p.subcycles > 8 || p.sampling < 1 || p.sampling > 32 || p.width < 2 || p.width > 8 ||
            p.width % 2 || p.padding < 0 || p.padding > 8 || !(p.layer >= 0 && p.layer <= 16) ||
            p.front < Front::ordered || p.front > Front::empty) {
            throw std::invalid_argument("Unsupported radio patch or resolution");
        }
    }

}    // namespace detail

namespace {
    using namespace detail;
    constexpr double pi = std::numbers::pi;

    double square(double x) {
        return x * x;
    }

    // Initially electrostatic. A fixed charge deficit holds the gap, with no
    // imposed current. Both the live 1D code and this patch start from the same E.
    double initialField(int j, int r) {
        return j >= 0 && j < r ? .5 * square(std::sin(pi * (j + .5) / r)) : 0;
    }

    struct Marker {
        double z, u;    // position in cell units, half-step longitudinal p/(m c)
    };

    struct Column {
        int start;
        std::vector<Marker> gap, layer;
    };

    void seedPairs(std::vector<Marker> &pairs, int offset, int r, int count, std::mt19937 *noise) {
        pairs.reserve(2 * r * count);
        for (int k = 0; k < r * count; ++k) {
            double const shift = noise ? ((*noise)() + .5) * 0x1p-32 : .5;
            double const z = offset + (k + shift) / count;
            pairs.push_back({z, 0});
            pairs.push_back({z, 0});
        }
    }

    std::vector<Column> prepare(Case const &p, int origin) {
        int const r = p.resolution, nx = r * p.width;
        std::vector<Column> columns(nx);
        std::mt19937 random(p.seed);
        for (int i = 0; i < nx; ++i) {
            auto &line = columns[i];
            double delay = p.front == Front::ordered || p.front == Front::scrambled ?
                .25 + .20 * std::cos(pi * i / r) :
                .25;
            if (p.front == Front::localized && std::abs(i - nx / 2) < r) {
                delay += .10 * (1 + std::cos(pi * (i - nx / 2) / r));
            }
            line.start = static_cast<int>(std::round(delay * r * p.subcycles));
            if (p.front != Front::empty) {
                seedPairs(
                    line.gap, origin, r, p.sampling, p.front == Front::noise ? &random : nullptr);
            }
            if (p.layer > 0) {
                seedPairs(line.layer, origin + 2 * r, r, p.sampling, nullptr);
            }
        }
        // Preserve the entire empirical delay distribution in the scrambled run.
        if (p.front == Front::scrambled) {
            for (int i = nx - 1; i > 0; --i) {
                int const other = static_cast<int>((std::uint64_t(random()) * (i + 1)) >> 32);
                std::swap(columns[i].start, columns[other].start);
            }
        }
        return columns;
    }

    // Charge is quadratic on the nodes. Its derivative is a difference of
    // linear hats on links. Integrate each hat exactly along the marker drift.
    void deposit(double *current, int j, double a, double b, double charge) {
        double const flux = charge * (b - a);
        double const right = .5 * (a + b) * flux;
        current[j] += flux - right;
        current[j + 1] += right;
    }

    double gather(double const *ez, double z) {
        int const j = static_cast<int>(z - .5);
        return ez[j] + (z - .5 - j) * (ez[j + 1] - ez[j]);
    }

    void drift(std::vector<Marker> &pairs, double weight, double const *ez, double *current,
        double kick, double courant, int origin, int r) {
        double sign = -1;
        for (auto &[z, u] : pairs) {
            u += sign * kick * gather(ez, z);
            double const next = z + courant * u / std::sqrt(1 + u * u);
            // Stop before any particle stencil reaches a vacuum probe or wraps.
            if (!(next > origin - 5 * r && next < origin + 4 * r - 2)) {
                throw std::runtime_error("Radio particle left the kinetic region");
            }
            int const j = static_cast<int>(z - .5);
            double const a = z - .5 - j, b = next - .5 - j;
            double const density = sign * weight / r;
            if (b < 0) {
                deposit(current, j, a, 0, density);
                deposit(current, j - 1, 1, b + 1, density);
            } else if (b > 1) {
                deposit(current, j, a, 1, density);
                deposit(current, j + 1, 0, b - 1, density);
            } else {
                deposit(current, j, a, b, density);
            }
            z = next;
            sign = -sign;
        }
    }

    void inventory(std::vector<Marker> const &pairs, double weight, double const *ez, double *rho,
        double dt, Result &result) {
        double sign = -1;
        result.restAdded += weight * pairs.size();
        for (auto const &[z, u] : pairs) {
            int const j = static_cast<int>(z + .5);
            double const d = z - j;
            rho[j - 1] += .5 * sign * weight * square(.5 - d);
            rho[j] += sign * weight * (.75 - square(d));
            rho[j + 1] += .5 * sign * weight * square(.5 + d);
            double const u2 = square(u + .5 * dt * sign * gather(ez, z));
            result.kinetic += weight * u2 / (std::sqrt(1 + u2) + 1);
            sign = -sign;
        }
    }

    // x-major Yee lattice. Ex(i+1/2,j), Ez(i,j+1/2), By(i+1/2,j+1/2).
    struct Patch {
        int const r, nx, nz, origin;
        double const courant, dt;
        std::vector<double> ex, ez, by, scratch;
        std::vector<Column> columns;
        double const gapWeight, layerWeight;

        explicit Patch(Case const &p)
          : r(p.resolution)
          , nx(r * p.width)
          , nz((20 + 2 * p.padding) * r)
          , origin((6 + p.padding) * r)
          , courant(1. / p.subcycles)
          , dt(courant / r)
          , ex(nx * nz)
          , ez(nx * nz)
          , by(nx * nz)
          , scratch(nz)
          , columns(prepare(p, origin))
          , gapWeight(.5 * square(frequency) / p.sampling)
          , layerWeight(.5 * square(p.layer) / p.sampling) {
            for (int i = 0; i < nx; ++i) {
                for (int j = 0; j < r; ++j) {
                    ez[i * nz + origin + j] = initialField(j, r);
                }
            }
        }

        int right(int i) const {
            return i + 1 == nx ? 0 : (i + 1) * nz;
        }

        int left(int i) const {
            return (i ? i - 1 : nx - 1) * nz;
        }

        double rotation(int i, int j) const {
            int const base = i * nz;
            return courant *
                (ez[right(i) + j] - ez[base + j] -
                    (ex[base + (j + 1 == nz ? 0 : j + 1)] - ex[base + j]));
        }

        void faraday() {
            for (int i = 0; i < nx; ++i) {
                for (int j = 0; j < nz; ++j) {
                    by[i * nz + j] += rotation(i, j);
                }
            }
        }

        void ampere(int step) {
            for (int i = 0; i < nx; ++i) {
                auto &line = columns[i];
                int const base = i * nz, previous = left(i);
                std::fill(scratch.begin(), scratch.end(), 0.);
                if (step >= line.start) {
                    drift(line.gap, gapWeight, ez.data() + base, scratch.data(),
                        step == line.start ? .5 * dt : dt, courant, origin, r);
                }
                drift(line.layer, layerWeight, ez.data() + base, scratch.data(),
                    step ? dt : .5 * dt, courant, origin, r);
                for (int j = 0; j < nz; ++j) {
                    int const k = base + j;
                    ex[k] -= courant * (by[k] - by[base + (j ? j - 1 : nz - 1)]);
                    ez[k] += courant * (by[k] - by[previous + j]) - scratch[j];
                }
            }
        }

        // Recenter B in time and space. Keep just the causal analysis window
        // per plane, delayed by its light travel time, plus full signed fluence.
        void sample(Plane &plane, int heightIndex, int step, int rate) const {
            int const t = step - (heightIndex - 1) * rate;
            int const j = origin + heightIndex * r;
            for (int i = 0; i < nx; ++i) {
                int const k = i * nz + j;
                double const b =
                    .5 * (by[k] + by[k - 1]) - .25 * (rotation(i, j) + rotation(i, j - 1));
                plane.flux += ex[k] * b;
                if (t >= 0 && t < window * rate) {
                    plane.ex[t * nx + i] = ex[k];
                    plane.by[t * nx + i] = b;
                }
            }
        }

        void finish(Result &out) {
            double const area = 1. / (r * r);
            for (int i = 0; i < nx; ++i) {
                int const base = i * nz;
                std::fill(scratch.begin(), scratch.end(), 0.);
                inventory(columns[i].gap, gapWeight, ez.data() + base, scratch.data(), dt, out);
                inventory(columns[i].layer, layerWeight, ez.data() + base, scratch.data(), dt, out);
                for (int j = 0; j < nz; ++j) {
                    int const k = base + j;
                    double const charge = scratch[j];
                    out.netCharge += charge;
                    double const div =
                        ex[k] - ex[left(i) + j] + ez[k] - ez[base + (j ? j - 1 : nz - 1)];
                    double const fixed =
                        initialField(j - origin, r) - initialField(j - origin - 1, r);
                    out.gauss = std::max(out.gauss, std::abs(r * (div - fixed) - charge));
                    out.longitudinal += square(ez[k]);
                    out.transverse += square(ex[k]);
                    out.fields += square(by[k] + .5 * rotation(i, j));
                    assert(std::isfinite(div) && std::isfinite(out.fields));
                }
            }
            out.netCharge *= area;
            out.restAdded *= area;
            out.kinetic *= area;
            out.longitudinal *= .5 * area;
            out.transverse *= .5 * area;
            out.fields = .5 * area * out.fields + out.longitudinal + out.transverse;
        }
    };

}    // namespace

Result run(Case const &p) {
    validate(p);
    Patch patch(p);
    Result out{};
    int const rate = p.resolution * p.subcycles;
    int const samples = window * rate * patch.nx;
    Plane near(samples), far(samples);
    for (int j = 0; j < patch.r; ++j) {
        out.initial += .5 * square(patch.ez[patch.origin + j]) * p.width / patch.r;
    }
    out.voltage.reserve(duration * rate);
    for (int n = 0; n < duration * rate; ++n) {
        double v = 0;
        for (int i = 0; i < patch.nx; ++i) {
            for (int j = 0; j < patch.r; ++j) {
                v += patch.ez[i * patch.nz + patch.origin + j];
            }
        }
        out.voltage.push_back(v / (patch.r * patch.nx));
        patch.faraday();
        patch.sample(near, 4, n, rate);
        patch.sample(far, 5, n, rate);
        patch.ampere(n);
    }
    patch.finish(out);
    out.nearFlux = near.flux * patch.dt / patch.r;
    out.farFlux = far.flux * patch.dt / patch.r;
    analyze(p, near, far, out);
    return out;
}

namespace {
    // A failed Tube::advance leaves injection and the pre-step state intact.
    // Bisect just that interval. Never replay a successful half step.
    void advanceReference(gap::Tube &tube, double dt, int r, Reference &out, int depth) {
        gap::Exchange exchange;
        try {
            exchange = tube.advance(dt, 0);
        } catch (std::runtime_error const &) {
            if (depth == 12) {
                throw;
            }
            ++out.bisections;
            advanceReference(tube, .5 * dt, r, out, depth + 1);
            advanceReference(tube, .5 * dt, r, out, depth + 1);
            return;
        }
        if (exchange.returned.energy || exchange.escaped.energy) {
            throw std::runtime_error("Reference gap ceased to be closed");
        }
        for (double charge : tube.transported().subspan(1 + r, r)) {
            out.transportedDrop += charge;
        }
    }
}    // namespace

Reference tubeReference(Case const &p) {
    validate(p);
    int const r = p.resolution;
    double const ds = height / r, area = ds * height;
    auto mesh = gap::Geometry::uniform(3 * r, ds, area, 0);
    for (int j = 0; j <= r; ++j) {
        mesh.corotation[j + r] =
            (initialField(j - 1, r) - initialField(j, r)) * field / (4 * pi * ds);
    }
    gap::Tube tube(std::move(mesh), 0);
    double const density = .5 * square(frequency) * square(field) / (4 * pi * gap::rest);
    for (int j = 0; j < p.sampling * r; ++j) {
        tube.inject(
            height + (j + .5) * ds / p.sampling, density * area * ds / p.sampling, {0}, {0});
    }
    Reference history;
    int const rate = r * p.subcycles;
    for (int n = 0; n <= rate; ++n) {
        double v = 0;
        for (int j = 0; j < r; ++j) {
            v += tube.electric(1 + r + j);
        }
        history.voltage.push_back(v / (r * field));
        if (n < rate) {
            advanceReference(tube, height / (gap::c * rate), r, history, 0);
        }
    }
    history.transportedDrop *= 4 * pi / (area * field * r);
    return history;
}

}    // namespace radiation::radio
