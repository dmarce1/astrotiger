// Private two-owner manufactured Poisson test. All inter-owner data goes
// through the existing HPX patch collectives.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "interface.hpp"

namespace composite {
struct Exact {
    double phi, source, dx;
};

// Source is -Laplacian(phi). For the isolated test 4*pi*G=1, density
// (1-r^2/R^2)^2 inside R and zero outside. Analytic vacuum continuation.
Exact sample(bool periodic, double x, double y, double z) {
    if (periodic) {
        double const k = 2 * std::numbers::pi, phase = k * (x + 2 * y + z) + .37;
        double const phi = std::sin(phase);
        return {phi, 6 * k * k * phi, k * std::cos(phase)};
    }
    x -= .58;
    y -= .49;
    z -= .46;
    constexpr double radius = .33;
    double const q = (x * x + y * y + z * z) / (radius * radius);
    if (q < 1)
        return {-radius * radius * ((1 - q) / 6 + q * q * (.1 - q / 42)),
            -(1 - q) * (1 - q), x * (1. / 3 - .4 * q + q * q / 7)};
    double const inv = 1 / std::sqrt(q);
    return {-radius * radius * (8. / 105) * inv, 0, x * (8. / 105) * inv / q};
}

// Four-node Gauss integration in each nondegenerate dimension. For faces
// don't integrate over the normal coordinate.
Exact average(Slab const &m, int i, int j, int k, bool face = false) {
    constexpr double node[]{-.4305681557970263, -.16999052179242813,
        .16999052179242813, .4305681557970263};
    constexpr double w[]{.17392742256872693, .32607257743127307,
        .32607257743127307, .17392742256872693};
    Exact sum{};
    for (int a = 0; a < (face ? 1 : 4); ++a)
        for (int b = 0; b < 4; ++b)
            for (int c = 0; c < 4; ++c) {
                auto const v = sample(m.periodic,
                    .5 * m.owner + m.h * (face ? i : i + .5 + node[a]),
                    m.h * (j + .5 + node[b]), m.h * (k + .5 + node[c]));
                double const weight = (face ? 1. : w[a]) * w[b] * w[c];
                sum.phi += weight * v.phi;
                sum.source += weight * v.source;
                sum.dx += weight * v.dx;
            }
    return sum;
}

void fill(Slab const &m, Field &rhs, Field &ref) {
    for (int i = 0, p = 0; i < m.nx; ++i)
        for (int j = 0; j < m.n; ++j)
            for (int k = 0; k < m.n; ++k, ++p) {
                auto const v = average(m, i, j, k);
                ref[p] = v.phi;
                rhs[p] = v.source;
                if (m.periodic)
                    continue;
                auto const add = [&](int a, int b, int c) {
                    rhs[p] += m.n * m.n * average(m, a, b, c).phi;
                };
                if (!i && !m.owner)
                    add(-1, j, k);
                if (i + 1 == m.nx && m.owner)
                    add(m.nx, j, k);
                if (!j)
                    add(i, -1, k);
                if (j + 1 == m.n)
                    add(i, m.n, k);
                if (!k)
                    add(i, j, -1);
                if (k + 1 == m.n)
                    add(i, j, m.n);
            }
    m.removeMean(rhs);
    m.removeMean(ref);
}

void includeMagnitude(double &peak, double value) {
    peak = std::isfinite(value) ? std::max(peak, std::abs(value)) :
                                  std::numeric_limits<double>::infinity();
}

struct Error {
    double mismatch, face, local;
};

// Compare signed normal fluxes face by face, not just their domain sum.
// Use the same right half-box for force RMS on uniform and refined meshes.
Error forces(Slab const &m, Field const &x) {
    auto const other = m.halo(x);
    Field flux(m.payload());
    double face = 0, local = 0;
    int const r = m.n / m.base;
    for (int side = 0; side < m.sides(); ++side)
        for (int j = 0; j < m.n; ++j)
            for (int k = 0; k < m.n; ++k) {
                double const f = m.n * m.interface(x, other, side, j, k);
                flux[(side * m.base + j / r) * m.base + k / r] += f / (r * r);
                if (m.owner) {
                    double const derivative = average(m, side ? m.nx : 0, j, k, true).dx;
                    double const e = f - (side ? derivative : -derivative);
                    face += e * e;
                }
            }
    auto const reverse = m.traffic.swap(flux);
    double mismatch = 0;
    for (int j = 0; j < m.payload(); ++j)
        includeMagnitude(mismatch, flux[j] + reverse[j]);
    if (m.owner) {
        for (int i = 0, p = 0; i < m.nx; ++i)
            for (int j = 0; j < m.n; ++j)
                for (int k = 0; k < m.n; ++k, ++p) {
                    double const left = i ? x[p - m.plane] - x[p] : m.interface(x, other, 0, j, k);
                    double const right = i + 1 < m.nx ? x[p + m.plane] - x[p] :
                        m.periodic ? m.interface(x, other, 1, j, k) :
                                     average(m, m.nx, j, k).phi - x[p];
                    double const gx = .5 * m.n * (left - right);
                    double const e = gx + average(m, i, j, k).dx;
                    local += e * e;
                }
    }
    auto const sums = m.traffic.sum({face, local});
    int const width = m.base * m.ratio;
    double const area = double(width) * width;
    return {mismatch, std::sqrt(sums[0] / (m.sides() * area)),
        std::sqrt(2 * sums[1] / (area * width))};
}

struct Measurement {
    double phi;
    Error error;
};

Measurement trial(int base, Reconstruction mode, bool periodic, bool fourthYZ = false) {
    Traffic messages;
    Slab const m(base, mode, periodic, messages, fourthYZ);
    Field rhs(m.size), reference(m.size), x(m.size);
    fill(m, rhs, reference);
    Error const exact = forces(m, reference);
    messages = {};
    int const iterations = solve(m, rhs, x);
    m.removeMean(x);
    Traffic const solver = messages;
    // Two halo exchanges per iteration, plus batched inner products.
    // The final two-scalar product is skipped if s already meets tolerance.
    std::size_t const fixed = 1 + periodic;
    std::size_t const packets = fixed + 5 * iterations;
    std::size_t const doubles = fixed + (2 * m.payload() + 6) * iterations;
    if (!((solver.packets == packets && solver.doubles == doubles) ||
            (solver.packets == packets - 1 && solver.doubles == doubles - 2)))
        throw std::runtime_error("Unexpected solver traffic");
    Field residual(m.size);
    m.apply(x, residual);
    for (int i = 0; i < m.size; ++i) {
        residual[i] -= rhs[i];
        reference[i] -= x[i];
    }
    auto const stats = messages.sum({m.dot(residual, residual), m.dot(rhs, rhs),
        m.dot(reference, reference)});
    double const relative = std::sqrt(stats[0] / stats[1]);
    double const phi = std::sqrt(stats[2]);
    Error const error = forces(m, x);
    double const mismatch = std::max(exact.mismatch, error.mismatch);
    if (!m.owner) {
        std::printf("%s,%d,%d,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%zu,%zu\n",
            periodic ? "periodic" : "isolated", base, m.ratio, int(mode), fourthYZ ? 4 : 2,
            iterations, relative,
            phi, error.face, error.local, exact.face, mismatch,
            2 * sizeof(double) * solver.doubles, 2 * solver.packets);
        std::fflush(stdout);
    }
    if (!(relative < 2.e-10 && phi > 0 && error.face > 0 && error.local > 0 &&
            std::isfinite(phi) && std::isfinite(error.face) && std::isfinite(error.local) &&
            std::isfinite(exact.face) && mismatch < 1.e-12))
        throw std::runtime_error("Residual, finite error or flux check failed");
    return {phi, error};
}

// Reproduce cell-average moments, including isolated boundary tangents.
// At x=1/2 test both signs and every subface, independently of the solve.
double moment(int degree, double center, double h) {
    switch (degree) {
    case 0: return 1;
    case 1: return center;
    case 2: return center * center + h * h / 12;
    default: return center * (center * center + h * h / 4);
    }
}

int moments(Reconstruction mode) {
    Traffic messages;
    Slab const m(8, mode, false, messages);
    Field u(m.size);
    double worst = 0;
    int const normal = mode == Reconstruction::cubic ? 3 : 2;
    int const tangent = mode == Reconstruction::quadratic ? 2 : 3;
    for (int a = 0; a <= normal; ++a)
        for (int b = 0; b <= tangent; ++b)
            for (int c = 0; c <= tangent; ++c) {
                double const derivative = a ? a * std::pow(.5, a - 1) : 0;
                auto const yz = [&](int j, int k) {
                    return moment(b, (j + .5) * m.h, m.h) * moment(c, (k + .5) * m.h, m.h);
                };
                for (int i = 0, p = 0; i < m.nx; ++i) {
                    double const x = moment(a, m.owner * .5 + (i + .5) * m.h, m.h);
                    for (int j = 0; j < m.n; ++j)
                        for (int k = 0; k < m.n; ++k)
                            u[p++] = x * yz(j, k);
                }
                auto const other = m.halo(u);
                for (int j = 0; j < m.n; ++j)
                    for (int k = 0; k < m.n; ++k) {
                        double const exact = (m.owner ? -1 : 1) * derivative * yz(j, k);
                        double const value = m.n * m.interface(u, other, 0, j, k);
                        includeMagnitude(worst, value - exact);
                    }
            }
    auto const both = d::maximum({worst, 0., 0., 0.});
    if (!m.owner)
        std::fprintf(stderr, "moments mode=%d cases=%d max=%.4g\n", int(mode),
            (normal + 1) * (tangent + 1) * (tangent + 1), both[0]);
    return both[0] <= 5.e-14 ? 0 : 1;
}

int verify() {
    if (d::sites() != 2)
        return 1;
    if (!d::rank())
        std::puts("boundary,base,ratio,mode,yz_order,iterations,residual,phi_rms,interface_gx_rms,"
                  "right_gx_rms,exact_interface_gx_rms,normal_mismatch,solve_bytes,solve_packets");
    int failed = moments(Reconstruction::quadratic);
    failed += moments(Reconstruction::tangential);
    failed += moments(Reconstruction::cubic);
    for (bool periodic : {true, false}) {
        Measurement previous{};
        for (int base : {8, 16, 32}) {
            auto const uniform = trial(base, Reconstruction::uniform, periodic);
            trial(base, Reconstruction::quadratic, periodic);
            trial(base, Reconstruction::tangential, periodic);
            auto composite = trial(base, Reconstruction::cubic, periodic);
            if (periodic) {
                auto const high = trial(base, Reconstruction::uniform, true, true);
                composite = trial(base, Reconstruction::cubic, true, true);
                if (base == 32 && !(composite.error.local < high.error.local))
                    ++failed;
            }
            if (base == 32) {
                // Screen for refinement-local improvement and convergence,
                // not a guarantee of asymptotic order on other layouts.
                if (!(composite.error.local < uniform.error.local &&
                        composite.phi * 2 < previous.phi &&
                        composite.error.face * 2 < previous.error.face &&
                        composite.error.local * 2 < previous.error.local))
                    ++failed;
            }
            previous = composite;
        }
    }
    return failed;
}
}    // namespace composite

HPX_PLAIN_ACTION(composite::verify, checkComposite);

int hpx_main(int, char **) {
    int status = 0;
    if (hpx::get_initial_num_localities() != 2) {
        std::fprintf(stderr, "Expected two HPX localities\n");
        status = 2;
    } else {
        std::vector<hpx::future<int>> checks;
        for (auto const &id : hpx::find_all_localities())
            checks.push_back(hpx::async<checkComposite>(id));
        for (auto &check : checks) {
            try {
                status |= check.get();
            } catch (std::exception const &e) {
                std::fprintf(stderr, "%s\n", e.what());
                status = 1;
            }
        }
    }
    hpx::finalize();
    return status;
}

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    return hpx::init(argc, argv, params);
}
