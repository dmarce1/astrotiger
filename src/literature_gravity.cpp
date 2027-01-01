// Static isolated-field comparisons. All spatial coordinates are centered.
#include <array>
#include <bit>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#ifdef OCTOII_DISTRIBUTED_GRAVITY
#include "amr_static_gravity.hpp"
#endif
#include "amr_static_sources.hpp"
#include "gravity.hpp"
#include "literature_gravity.hpp"
#include "options.hpp"
#include "problems.hpp"

namespace problems {
void runSelfGravity(Run const& run);

namespace {
    using namespace self_gravity;

    struct Error {
        // Potential scales as length squared. Its square can fall outside
        // the range of double even when both fields are well resolved.
        long double ep = 0, np = 0, eg = 0, ng = 0;

        void add(Field const& value, Field const& exact) {
            auto const square = [](long double x) { return x * x; };
            ep += square(value.phi - exact.phi);
            np += square(exact.phi);
            for (int i = 0; i < 3; ++i) {
                eg += square(value.g[i] - exact.g[i]);
                ng += square(exact.g[i]);
            }
        }
        void print(char const* region) const {
            if (np == 0)
                return;
            double const phi = std::sqrt(ep / np), g = std::sqrt(eg / ng);
#ifndef NDEBUG
            if (!std::isfinite(phi + g))
                throw std::runtime_error("Invalid isolated gravity solution");
#endif
            std::printf(" %sphi_relative_l2=%.9g %sg_relative_l2=%.9g", region, phi, region, g);
        }
    };

    struct Experiment {
        Run const& run;
        Mesh3 mesh;
        gravity::Solver solver;

        // Compare at the actual cell centers, even along the axis cuts.
        void compare(std::string_view suffix, auto const& reference, auto const& inspect) {
            auto const result = solver.solve(solver.scalarSource());
            std::ofstream csv;
            if (run.output) {
                csv.exceptions(std::ios::badbit | std::ios::failbit);
                csv.open(std::string(run.name) + std::string(suffix) + ".csv");
                csv << "x,y,z,rho,phi,gx,gy,gz,phi_exact,gx_exact,gy_exact,gz_exact\n"
                    << std::setprecision(17);
            }
            Error all;
            mesh.each([&](std::size_t p, int i, int j, int k) {
                Vec const x = mesh.point(i, j, k);
                Field const value{solver.potential(i, j, k), solver.acceleration(i, j, k)};
                Field const ref = reference(x);
                all.add(value, ref);
                double const rho = inspect(p, x, value, ref);
                if (run.output) {
                    csv << x[0] << ',' << x[1] << ',' << x[2] << ',' << rho;
                    for (auto const& v : {value, ref})
                        csv << ',' << v.phi << ',' << v.g[0] << ',' << v.g[1] << ',' << v.g[2];
                    csv << '\n';
                }
            });
            if (run.output)
                csv.close();
            std::printf("case=%s", (std::string(run.name) + std::string(suffix)).c_str());
            if (getOptions().gravity.solver != gravity::Method::multigrid)
                std::printf(" solver=%s", gravity::methodName(getOptions().gravity.solver));
            else
                std::printf(" cycles=%d residual=%.9g outside_expansion=%d", result.final.cycles,
                    result.final.relativeResidual, result.outsideExpansion);
            all.print("");
        }

        void binary(std::string_view suffix) {
            double const length = mesh.h * mesh.n, r = length / 8, dv = mesh.h * mesh.h * mesh.h;
            static_gravity::LiteratureSource const source(std::string(run.name) + std::string(suffix), length);
            bool const single = source.single();
            Vec const &axis = source.axis();
            std::vector<std::array<double, 2>> density(mesh.size());
            std::array<double, 2> sum{};
            mesh.each([&](std::size_t p, int i, int j, int k) {
                density[p] = source.density(mesh.point(i, j, k), mesh.h);
                for (int s = 0; s < 2; ++s)
                    sum[s] += dv * density[p][s];
            });
            if (!(sum[0] > 0) || (!single && !(sum[1] > 0)))
                throw std::invalid_argument("Unresolved binary component");
            auto rho = solver.scalarSource();
            for (std::size_t p = 0; p < density.size(); ++p) {
                density[p][0] *= 2 / sum[0];
                density[p][1] *= single ? 0 : 1 / sum[1];
                rho[p] = density[p][0] + density[p][1];
            }
            auto const exact = [&](Vec const& x) { return source.exact(x); };
            std::array<Vec, 2> force{};
            Vec torque{};
            compare(suffix, exact, [&](std::size_t p, Vec const& x, Field const& u, Field const&) {
                double const total = density[p][0] + density[p][1];
                for (int d = 0; d < 3; ++d) {
                    for (int s = 0; s < 2; ++s)
                        force[s][d] += dv * density[p][s] * u.g[d];
                    int const b = (d + 1) % 3, c = (d + 2) % 3;
                    torque[d] += dv * total * (x[b] * u.g[c] - x[c] * u.g[b]);
                }
                return total;
            });
            double const expected = 2 / (9 * r * r);
            Vec sumForce{};
            for (int d = 0; d < 3; ++d) {
                sumForce[d] = force[0][d] + force[1][d];
                if (!single) {
                    force[0][d] += expected * axis[d];
                    force[1][d] -= expected * axis[d];
                }
            }
            if (!single)
                std::printf(
                    " force_exact=%.9g force1_relative_error=%.9g force2_relative_error=%.9g",
                    expected, std::sqrt(norm2(force[0])) / expected,
                    std::sqrt(norm2(force[1])) / expected);
            std::printf(" net_force=%.9g net_torque=%.9g\n", std::sqrt(norm2(sumForce)),
                std::sqrt(norm2(torque)));
        }

        void ferrersProfile() {
            static_gravity::LiteratureSource const source("maclaurin_spheroid_smooth", mesh.h * mesh.n);
            auto rho = solver.scalarSource();
            mesh.each([&](std::size_t p, int i, int j, int k) {
                rho[p] = source.density(mesh.point(i, j, k), mesh.h)[0];
            });
            compare("_smooth", [&](Vec const &x) { return source.exact(x); },
                [&](std::size_t, Vec const &x, Field const &, Field const &) {
                    return run.output ? source.density(x, mesh.h)[0] : 0.;
                });
            std::puts("");
        }

        void maclaurin() {
            double const a = 0.375 * mesh.h * mesh.n, c = a * std::sqrt(1 - 0.9 * 0.9);
            auto rho = solver.scalarSource();
            mesh.each([&](std::size_t p, int i, int j, int k) {
                rho[p] = fraction(mesh.point(i, j, k), mesh.h, a, c);
            });
            Error interior, exterior, surface, polar, equatorial;
            compare(
                "", [&](Vec const& x) { return spheroid(x, a, c); },
                [&](std::size_t, Vec const& x, Field const& u, Field const& exact) {
                    double const f = fraction(x, mesh.h, a, c);
                    (f == 0 ? exterior : (f == 1 ? interior : surface)).add(u, exact);
                    if (std::abs(x[1]) < mesh.h) {
                        if (std::abs(x[0]) < mesh.h)
                            polar.add(u, exact);
                        if (std::abs(x[2]) < mesh.h)
                            equatorial.add(u, exact);
                    }
                    return f;
                });
            interior.print("interior_");
            surface.print("surface_");
            exterior.print("exterior_");
            polar.print("polar_");
            equatorial.print("equatorial_");
            std::puts("");
        }

        void block(std::string_view suffix, Vec const& half, double offset) {
            auto const relative = [&](Vec x) {
                x[0] -= offset;
                return x;
            };
            auto const inside = [&](Vec const& x) {
                return std::abs(x[0] - offset) < half[0] && std::abs(x[1]) < half[1] &&
                    std::abs(x[2]) < half[2];
            };
            auto rho = solver.scalarSource();
            mesh.each(
                [&](std::size_t p, int i, int j, int k) { rho[p] = inside(mesh.point(i, j, k)); });
            compare(
                suffix, [&](Vec const& x) { return prism(relative(x), half); },
                [&](std::size_t, Vec const& x, Field const&, Field const&) { return inside(x); });
            std::puts("");
        }
    };
}    // namespace

void runLiteratureGravity(Run const& run) {
    if (run.width < 8 || !std::has_single_bit(unsigned(run.width))) {
        throw std::invalid_argument("Gravity requires a power-of-two width of at least 8");
    }
    if (run.name != "binary_potential" && run.name != "maclaurin_spheroid" &&
        run.name != "gravity_prism") {
        runSelfGravity(run);
        return;
    }
    auto const& opts = getOptions();
    if (opts.run.finalTime != 0 || (run.order != 2 && run.order != 4))
        throw std::invalid_argument("Static gravity requires order 2 or 4 and no final time");
    auto const& mode = opts.run.mode;
    bool const smooth = mode == "smooth" &&
        (run.name == "binary_potential" || run.name == "maclaurin_spheroid");
    if (!mode.empty() && !smooth && mode != "multipole" && mode != "james" &&
        !(mode == "composite" && opts.amr.levels > 0))
        throw std::invalid_argument("Static gravity mode must be james or multipole");
    if (opts.amr.levels > 0) {
#ifdef OCTOII_DISTRIBUTED_GRAVITY
        // Keep native case order and G = 1. Each comparison is an
        // independent isolated solve with its own physical source.
        auto const solve = [&](std::string const &label) {
            static_gravity::runAdaptive(opts, smooth ? label + "_smooth" : label, run.width, 1.);
        };
        if (run.name == "binary_potential") {
            solve("binary_potential_single");
            solve("binary_potential_oblique");
        } else if (run.name == "gravity_prism") {
            solve("gravity_prism_cube");
            solve("gravity_prism_translated");
        }
        solve(std::string(run.name));
        return;
#else
        throw std::invalid_argument("Adaptive static gravity requires OCTOII_DISTRIBUTED_GRAVITY=ON");
#endif
    }
    double const length = opts.grid.boxLength;
    gravity::Options config;
    config.method = opts.gravity.solver;
    if (mode == "james")
        config.boundary = gravity::Boundary::james;
#ifdef OCTOII_JAMES
    if (mode.empty())
        config.boundary = gravity::Boundary::james;
#endif
    config.degree = opts.gravity.multipoleDegree;
    config.order = run.order;
    Experiment test{run, {run.width, length / run.width}, {run.width, length, config}};
    if (run.name == "binary_potential") {
        test.binary(smooth ? "_single_smooth" : "_single");
        test.binary(smooth ? "_oblique_smooth" : "_oblique");
        test.binary(smooth ? "_smooth" : "");
    } else if (run.name == "maclaurin_spheroid") {
        if (smooth)
            test.ferrersProfile();
        else
            test.maclaurin();
    } else {
        double const a = length / 8;
        test.block("_cube", {a, a, a}, 0);
        test.block("_translated", {a, 2 * a, a}, 2 * a);
        test.block("", {a, 2 * a, a}, 0);
    }
}

}    // namespace problems
