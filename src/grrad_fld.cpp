#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

#include "grrad_fld.hpp"

namespace grrad {
namespace {

// For the normal observer and a static metric, Y = alpha^4 J is spatially
// constant in Tolman equilibrium. Evolve the Killing density M Y, where
// M = sqrt(gamma)/alpha^3. The face coefficient multiplying grad Y is
// sqrt(gamma) gamma^ii lambda / (alpha^2 kappa) in direction i.
struct Static {
    double lapse, mass;
    Vec inverse;

    explicit Static(fo_ccz4::State const &g) {
        Frame const f(g);
        if (f.adm.shift != Vec{} || f.adm.extrinsic != fo_ccz4::AdmData::Symmetric{} ||
            f.adm.dShift != Mat{}) {
            throw std::invalid_argument("Implicit GR diffusion requires a static, zero-shift metric");
        }
        for (int i = 0; i < 3; ++i) {
            if (f.metric[i][(i + 1) % 3] != 0) {
                throw std::invalid_argument("Implicit GR diffusion requires orthogonal coordinates");
            }
            inverse[i] = f.inverse[i][i];
        }
        lapse = f.adm.lapse;
        mass = f.volume / (lapse * lapse * lapse);
    }
};

double fourth(double a) {
    double const b = a * a;
    return b * b;
}

struct Edge {
    std::size_t stride, cells;
    double spacing;

    std::size_t plus(std::size_t i) const {
        return i / stride % cells + 1 < cells ? i + stride : i - (cells - 1) * stride;
    }
    std::size_t minus(std::size_t i) const {
        return i / stride % cells ? i - stride : i + (cells - 1) * stride;
    }
};

// Levermore-Pomraning limiter. Evaluate from the ratio's reciprocal
// when the upwind optical depth vanishes relative to the gradient scale.
double lambda(double value, double gradient) {
    if (gradient <= value) {
        double const r = value == 0 ? 0 : gradient / value;
        return (2 + r) / (6 + r * (3 + r));
    }
    double const r = value / gradient;
    return r * (1 + 2 * r) / (1 + r * (3 + 6 * r));
}

} // namespace

int implicitDiffusion(Shape shape, Vec const &dx, double dt,
    std::span<fo_ccz4::State const> geometry, std::span<Material const> matter,
    std::span<double> energy, bool limited, double tolerance) {
    std::size_t count = 1;
    std::array<Edge, 3> edge{};
    for (int d = 0; d < 3; ++d) {
        if (shape[d] == 0 || energy.size() / count < shape[d] ||
            (shape[d] > 1 && !(dx[d] > 0 && std::isfinite(dx[d])))) {
            throw std::invalid_argument("Invalid implicit diffusion mesh");
        }
        edge[d] = {count, shape[d], dx[d]};
        count *= shape[d];
    }
    if (count != energy.size() || (geometry.size() != 1 && geometry.size() != count) ||
        (matter.size() != 1 && matter.size() != count) ||
        !(dt >= 0 && std::isfinite(dt) && tolerance > 0 && tolerance < 1)) {
        throw std::invalid_argument("Invalid implicit diffusion data");
    }
    std::vector<Static> data;
    data.reserve(geometry.size());
    for (auto const &g : geometry) {
        data.emplace_back(g);
    }
    for (auto const &m : matter) {
        m.validate();
        if (m.velocity != Vec{} || m.absorption + m.scattering == 0) {
            throw std::domain_error("Implicit diffusion needs stationary matter and positive opacity");
        }
    }
    auto const geom = [&](std::size_t i) -> Static const & { return data[data.size() == 1 ? 0 : i]; };
    auto const mat = [&](std::size_t i) -> Material const & { return matter[matter.size() == 1 ? 0 : i]; };
    std::vector<double> x(count), mass(count), r(count), p(count), ap(count), diag(count);
    std::array<std::vector<double>, 3> conductance;
    double scale = 0;
    for (std::size_t i = 0; i < count; ++i) {
        if (!(energy[i] >= 0 && std::isfinite(energy[i]))) {
            throw std::domain_error("Invalid diffusion energy");
        }
        auto const &g = geom(i);
        auto const &m = mat(i);
        double const source = dt * g.lapse * m.absorption;
        double const lapse4 = fourth(g.lapse);
        x[i] = lapse4 * energy[i];
        diag[i] = mass[i] = g.mass * (1 + source);
        r[i] = g.mass * source * (lapse4 * m.equilibrium - x[i]);
        scale = std::max(scale, std::abs(mass[i] * x[i] + r[i]));
    }
    for (int d = 0; d < 3; ++d) {
        if (shape[d] < 2) {
            continue;
        }
        auto &c = conductance[d];
        c.resize(count);
        for (std::size_t i = 0; i < count; ++i) {
            auto const j = edge[d].plus(i);
            auto const &a = geom(i), &b = geom(j);
            double const kappa = 0.5 * ((mat(i).absorption + mat(i).scattering)
                + (mat(j).absorption + mat(j).scattering));
            double limiter = 1. / 3;
            if (limited) {
                double gradient2 = 0;
                for (int l = 0; l < 3; ++l) {
                    if (shape[l] == 1) {
                        continue;
                    }
                    auto const &e = edge[l];
                    double const diff = l == d ? x[j] - x[i] :
                        0.25 * ((x[e.plus(i)] - x[e.minus(i)]) + (x[e.plus(j)] - x[e.minus(j)]));
                    double const grad = diff / e.spacing;
                    gradient2 += 0.5 * (a.inverse[l] + b.inverse[l]) * grad * grad;
                }
                limiter = lambda(0.5 * kappa * (x[i] + x[j]), std::sqrt(gradient2));
            }
            c[i] = 0.5 * (a.mass * a.lapse * a.inverse[d] + b.mass * b.lapse * b.inverse[d])
                * dt * limiter / (kappa * dx[d] * dx[d]);
            diag[i] += c[i];
            diag[j] += c[i];
            double const diff = c[i] * (x[j] - x[i]);
            r[i] += diff;
            r[j] -= diff;
        }
    }

    // Matrix-free diagonally preconditioned CG. Apply the face operator
    // as equal and opposite contributions to avoid cancellation for flat Y.
    auto const residual = [&] {
        double magnitude = 0;
        for (double value : r) {
            if (!std::isfinite(value)) {
                throw std::overflow_error("Nonfinite diffusion residual");
            }
            magnitude = std::max(magnitude, std::abs(value));
        }
        return magnitude;
    };
    int iteration = 0;
    double previous = 0;
    while (residual() > tolerance * scale) {
        if (iteration >= 10000) {
            throw std::runtime_error("GR diffusion failed to converge");
        }
        double rz = 0;
        for (std::size_t i = 0; i < count; ++i) {
            ap[i] = r[i] / diag[i];
            rz += r[i] * ap[i];
        }
        double const beta = iteration ? rz / previous : 0;
        for (std::size_t i = 0; i < count; ++i) {
            p[i] = std::fma(beta, p[i], ap[i]);
            ap[i] = mass[i] * p[i];
        }
        for (int d = 0; d < 3; ++d) {
            auto const &c = conductance[d];
            for (std::size_t i = 0; i < c.size(); ++i) {
                auto const j = edge[d].plus(i);
                double const diff = c[i] * (p[i] - p[j]);
                ap[i] += diff;
                ap[j] -= diff;
            }
        }
        double const pap = std::inner_product(p.begin(), p.end(), ap.begin(), 0.);
        if (!(pap > 0 && std::isfinite(pap))) {
            throw std::runtime_error("Invalid GR diffusion operator");
        }
        double const alpha = rz / pap;
        for (std::size_t i = 0; i < count; ++i) {
            x[i] = std::fma(alpha, p[i], x[i]);
            r[i] -= alpha * ap[i];
        }
        previous = rz;
        ++iteration;
    }
    if (iteration == 0) {
        return 0;
    }
    for (std::size_t i = 0; i < count; ++i) {
        x[i] /= fourth(geom(i).lapse);
        if (!(x[i] >= 0 && std::isfinite(x[i]))) {
            throw std::domain_error("Unphysical implicit GR diffusion solution");
        }
    }
    std::ranges::copy(x, energy.begin());
    return iteration;
}

} // namespace grrad
