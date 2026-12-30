#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

#include "grrad_cg.hpp"
#include "grrad_parallel.hpp"
#include "grrad_validated.hpp"

namespace grrad {
namespace {

using detail::DiffusionGrid;
using detail::Row;

struct Point {
    double y, kappa, weight, inverse[3];
};

double fourth(double x) {
    double const square = x * x;
    return square * square;
}

double limiter(double value, double gradient) {
    if (gradient <= value) {
        double const r = value == 0 ? 0 : gradient / value;
        return (2 + r) / (6 + r * (3 + r));
    }
    double const r = value / gradient;
    return r * (1 + 2 * r) / (1 + r * (3 + 6 * r));
}

// Ghost planes are compact in y and z. A normal difference crosses
// one face, a transverse gradient may lie entirely in the received trace.
std::size_t neighbor(DiffusionGrid const &g, std::size_t i, int d, bool plus) {
    if (i < g.count) return g.adjacent(i, d, plus);
    auto const s = g.step[d] / g.n[0], n = g.n[d], j = (i - g.count) / s % n;
    if (plus) return j + 1 < n ? i + s : i - (n - 1) * s;
    return j ? i - s : i + (n - 1) * s;
}

double conductance(DiffusionGrid const &g, Shape const &global, Vec const &dx, double dt,
    std::span<Point const> data, std::size_t i, std::size_t j, int d, bool limited, bool line) {
    auto const &a = data[i], &b = data[j];
    if (line) {
        double const r = 3 * a.kappa / (a.weight * a.inverse[0]) +
                         3 * b.kappa / (b.weight * b.inverse[0]);
        return (2 * dt / (dx[0] * dx[0])) / r;
    }
    double const k = 0.5 * (a.kappa + b.kappa);
    double lambda = 1. / 3;
    if (limited) {
        double norm = 0;
        for (int l = 0; l < 3; ++l) {
            if (global[l] < 2) continue;
            auto const diff = [&](std::size_t q) {
                return data[neighbor(g, q, l, true)].y - data[neighbor(g, q, l, false)].y;
            };
            double const gradient = (l == d ? b.y - a.y : 0.25 * (diff(i) + diff(j))) / dx[l];
            norm += 0.5 * (a.inverse[l] + b.inverse[l]) * gradient * gradient;
        }
        lambda = limiter(0.5 * k * (a.y + b.y), std::sqrt(norm));
    }
    return 0.5 * (a.weight * a.inverse[d] + b.weight * b.inverse[d]) *
        dt * lambda / (k * dx[d] * dx[d]);
}

} // namespace

int Parallel::implicitDiffusion(Vec const &dx, double dt,
    std::span<fo_ccz4::State const> geometry, std::span<Material const> matter,
    std::span<double> energy, bool limited, double tolerance, bool closedX) const {
    DiffusionGrid const grid{{local[0], local[1], local[2]}, {1, local[0], local[0] * local[1]},
        count, ranks > 1};
    std::size_t const plane = count / local[0], ghosts = grid.split ? 2 * plane : 0;
    std::vector<Row> rows(count);
    std::vector<double> x(count), r(count);
    auto const geometryAt = [&](std::size_t i) -> fo_ccz4::State const & {
        return geometry[geometry.size() == 1 ? 0 : i];
    };
    Vote initial{};
    {
        std::vector<Point> data(count + ghosts);
        checked([&] {
            if (energy.size() != count || (geometry.size() != 1 && geometry.size() != count) ||
                (matter.size() != 1 && matter.size() != count) ||
                !(dt >= 0 && std::isfinite(dt) && tolerance > 0 && tolerance < 1) ||
                (closedX && (limited || global[1] != 1 || global[2] != 1))) {
                throw std::invalid_argument("Invalid parallel GR diffusion input");
            }
            for (int d = 0; d < 3; ++d) {
                if (global[d] > 1 && !(dx[d] > 0 && std::isfinite(dx[d]))) {
                    throw std::invalid_argument("Invalid GR diffusion spacing");
                }
            }
            detail::forEachFrame(count, geometry, [&](std::size_t i, Frame const &f) {
                auto const &m = matter[matter.size() == 1 ? 0 : i];
                m.validate();
                if (!(energy[i] >= 0 && std::isfinite(energy[i])) || m.velocity != Vec{} ||
                    !(m.absorption + m.scattering > 0) || f.adm.shift != Vec{} ||
                    f.adm.extrinsic != fo_ccz4::AdmData::Symmetric{} || f.adm.dShift != Mat{}) {
                    throw std::domain_error("Expected static GR diffusion data");
                }
                double const a = f.adm.lapse, mass = f.volume / (a * a * a);
                double const source = dt * a * m.absorption, a4 = fourth(a);
                x[i] = a4 * energy[i];
                auto &point = data[i];
                point.y = x[i];
                point.kappa = m.absorption + m.scattering;
                point.weight = mass * a;
                for (int d = 0; d < 3; ++d) {
                    if (!closedX && f.metric[d][(d + 1) % 3] != 0) {
                        throw std::invalid_argument("Expected orthogonal GR diffusion coordinates");
                    }
                    point.inverse[d] = f.inverse[d][d];
                }
                rows[i].diagonal = rows[i].mass = mass * (1 + source);
                r[i] = mass * source * (a4 * m.equilibrium - x[i]);
                initial[1] = std::max(initial[1], std::abs(rows[i].mass * x[i] + r[i]));
            });
        }, initial);
        if (grid.split) {
            std::vector<double> traces(6 * ghosts);
            for (std::size_t t = 0; t < ghosts; ++t) {
                auto const &a = data[t % plane * local[0] + (t / plane) * (local[0] - 1)];
                auto *p = traces.data() + 6 * t;
                p[0] = a.y;
                p[1] = a.kappa;
                p[2] = a.weight;
                std::copy_n(a.inverse, 3, p + 3);
            }
            traces = faces(std::move(traces));
            for (std::size_t t = 0; t < ghosts; ++t) {
                auto const *p = traces.data() + 6 * t;
                data[count + t] = {p[0], p[1], p[2], {p[3], p[4], p[5]}};
            }
        }
        for (std::size_t i = 0; i < count; ++i) {
            for (int d = 0; d < 3; ++d) {
                if (global[d] == 1) continue;
                for (int side = 0; side < 2; ++side) {
                    if (closedX && first + i == (side ? global[0] - 1 : 0)) continue;
                    auto const j = grid.adjacent(i, d, side);
                    // Compact ghost indices follow the local rows. A smaller
                    // index always denotes an assembled row, including periodic wraps.
                    double const c = j < i ? rows[j].c[2 * d + (1 - side)] :
                        conductance(grid, global, dx, dt, data,
                        side ? i : j, side ? j : i, d, limited, closedX);
                    rows[i].c[2 * d + side] = c;
                    rows[i].diagonal += c;
                    r[i] += c * (data[j].y - x[i]);
                }
            }
        }
    }

    std::vector<double> p, ap, traces(ghosts);
#ifdef GRRAD_CUDA
    std::unique_ptr<detail::DeviceCG> gpu;
    double correction = 0;
#endif
    checked([&] {
#ifdef GRRAD_CUDA
        if (device()) {
            gpu = std::make_unique<detail::DeviceCG>(grid, rows.data(), x.data(), r.data());
            std::vector<Row>().swap(rows);
            std::vector<double>().swap(r);
            return;
        }
#endif
        p.resize(count + ghosts);
        ap.resize(count);
    });
    int iterations = 0;
    double previous = 0;
    for (;;) {
        Vote v{};
        v[1] = initial[1];
        auto const sums = checked([&] {
#ifdef GRRAD_CUDA
            if (gpu) {
                // The next norm reads the corrected residual. One vote covers both kernels.
                if (iterations) gpu->update(correction);
                auto const norm = gpu->norm();
                v[0] = norm.residual;
                v[4] = norm.product;
                return;
            }
#endif
            for (std::size_t i = 0; i < count; ++i) {
                if (!std::isfinite(r[i])) throw std::overflow_error("Nonfinite GR diffusion residual");
                v[0] = std::max(v[0], std::abs(r[i]));
                ap[i] = r[i] / rows[i].diagonal;
                v[4] += r[i] * ap[i];
            }
        }, v);
        if (!std::isfinite(sums[0]) || !std::isfinite(sums[1])) {
            throw std::overflow_error("Invalid GR diffusion norm");
        }
        if (sums[0] <= tolerance * sums[1]) break;
        if (iterations >= 10000 || !(sums[4] > 0 && std::isfinite(sums[4]))) {
            throw std::runtime_error("Parallel GR diffusion failed to converge");
        }
        double const beta = iterations ? sums[4] / previous : 0;
        previous = sums[4];
#ifdef GRRAD_CUDA
        std::exception_ptr searchFailure;
        if (gpu) {
            // A failing site must still exchange its fixed-size trace. Discard
            // that iteration everywhere via the existing matrix-product vote.
            try {
                gpu->search(beta, traces.data());
            } catch (...) {
                searchFailure = std::current_exception();
            }
        } else
#endif
        {
            for (std::size_t i = 0; i < count; ++i) p[i] = std::fma(beta, p[i], ap[i]);
            for (std::size_t t = 0; t < ghosts; ++t) {
                traces[t] = p[t % plane * local[0] + (t / plane) * (local[0] - 1)];
            }
        }
        if (grid.split) traces = faces(std::move(traces));
        Vote product{};
        double const pap = checked([&] {
#ifdef GRRAD_CUDA
            if (gpu) {
                if (searchFailure) std::rethrow_exception(searchFailure);
                product[4] = gpu->apply(traces.data());
                return;
            }
#endif
            std::copy(traces.begin(), traces.end(), p.begin() + count);
            for (std::size_t i = 0; i < count; ++i) {
                ap[i] = rows[i].apply(grid, i, p.data());
                product[4] += p[i] * ap[i];
            }
        }, product)[4];
        if (!(pap > 0 && std::isfinite(pap))) throw std::runtime_error("Invalid GR diffusion matrix");
        double const alpha = previous / pap;
#ifdef GRRAD_CUDA
        if (gpu) {
            correction = alpha;
        } else
#endif
        {
            for (std::size_t i = 0; i < count; ++i) {
                x[i] = std::fma(alpha, p[i], x[i]);
                r[i] -= alpha * ap[i];
            }
        }
        ++iterations;
    }
    if (iterations) {
        checked([&] {
#ifdef GRRAD_CUDA
            if (gpu) gpu->finish(x.data());
#endif
            auto const fourthLapse = [&](std::size_t i) {
                return fourth(std::exp(geometryAt(i)[fo_ccz4::logAlpha]));
            };
            bool const shared = geometry.size() == 1;
            double const sharedA4 = shared ? fourthLapse(0) : 0;
            for (std::size_t i = 0; i < count; ++i) {
                x[i] /= shared ? sharedA4 : fourthLapse(i);
                if (!(x[i] >= 0 && std::isfinite(x[i]))) throw std::domain_error("Invalid diffusion result");
            }
        });
        std::copy(x.begin(), x.end(), energy.begin());
    }
    return iterations;
}

} // namespace grrad
