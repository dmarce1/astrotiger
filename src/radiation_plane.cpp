#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

#include "amr_plane_run.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "radiation_plane.hpp"

namespace problems {
namespace {
    using namespace plane;

    template <class State>
    void evolvePlane(Run const& run) {
        if (getOptions().amr.levels > 0) {
            plane::adaptive::run<State>(run);
            return;
        }
        bool const line = run.name.starts_with("line_source");
        bool const crossing = run.name.starts_with("crossing_beams");
        bool const single = run.name.starts_with("single_shadow");
        bool const shadow = !line && !crossing;
        auto const& mode = getOptions().run.mode;
        if (!mode.empty() && !(crossing && mode == "one_beam")) {
            throw std::invalid_argument("Unknown planar radiation mode");
        }
        int const nx = run.width;
        if (nx > 16384) {
            throw std::invalid_argument("Planar grid exceeds the cell index range");
        }
        int const ny = line ? nx : crossing ? 4 * nx : (3 * nx + 2) / 5;
        double const dx = (line ? 4. : 1.) / nx;
        double const dy = (line ? 4. : crossing ? 4. : .6) / ny;
        auto const x = [=](int i) { return (i + .5 - (crossing ? 0. : .5 * nx)) * dx; };
        auto const y = [=](int j) { return (j + .5 - (crossing ? 0. : .5 * ny)) * dy; };
        double const ratio = getOptions().radiation.clightRsla;
        double const angle = (crossing ? 45. : single ? 0. : 14.) * std::numbers::pi / 180;
        double const c = std::cos(angle), s = std::sin(angle);
        State const up = beam<State>(c, s);
        State const down = beam<State>(crossing ? -c : c, crossing ? s : -s);
        // Pure absorption, fixed cold screen. Normalize each incident beam
        // to unit energy since the solution is homogeneous in its brightness.
        std::vector<State> u(nx * ny), next(nx * ny);
        std::vector<double> chi(shadow ? nx * ny : 0);
        if (shadow) {
            for (int j = 0; j < ny; ++j) {
                for (int i = 0; i < nx; ++i) {
                    chi[i + nx * j] = cloud(x(i), y(j));
                }
            }
        } else if (line) {
            // A unit isotropic impulse shared equally by cells touching (0,0).
            int const lo = (nx - 1) / 2, hi = nx / 2;
            for (int j = lo; j <= hi; ++j) {
                for (int i = lo; i <= hi; ++i) {
                    auto& a = u[i + nx * j];
                    a[0] = (lo == hi ? 1 : .25) / (dx * dy);
                    if constexpr (std::tuple_size_v<State> > 4) {
                        a[4] = a[7] = a[0] / 3;
                        if constexpr (std::tuple_size_v<State> == 25)
                            radiation::setIsotropicFourth(a);
                    }
                }
            }
        }

        double const end = run.finalTime / ratio;
        double time = 0;
        long long steps = 0;
        long double incoming = 0, outgoing = 0, absorbed = 0, underflow = 0;
        while (time < end) {
            double const dt = std::min(end - time, .85 / (1 / dx + 1 / dy));
            if (!(time + dt > time)) {
                throw std::runtime_error("Planar radiation timestep stalled");
            }
            double const lx = dt / dx, ly = dt / dy;
            for (int n = 0; n < nx * ny; ++n) {
                for (std::size_t k = 0; k < u[n].size(); ++k) {
                    next[n][k] = (1 - lx - ly) * u[n][k];
                }
            }
            // Scatter both halves of each local Lax-Friedrichs flux. At an
            // exterior face replace the missing neighbor's incoming half.
            for (int j = 0; j < ny; ++j) {
                for (int i = 0; i < nx; ++i) {
                    int const n = i + nx * j;
                    auto const& a = u[n];
                    auto const flux = fluxes(a);
                    auto const side = [&](int d, int sign, int neighbor, bool outside) {
                        double const lambda = d ? ly : lx;
                        auto const& f = flux[d];
                        if (!outside || (!d && crossing)) {
                            int const m = outside ? neighbor - sign * nx : neighbor;
                            add(next[m], .5 * lambda, a);
                            add(next[m], .5 * sign * lambda, f);
                            return;
                        }
                        double const loss = .5 * lambda * (a[0] + sign * f[0]);
                        if (line) {
                            outgoing += loss;    // vacuum ghost state
                            return;
                        }
                        // The imposed flux replaces the outward numerical
                        // flux. Start with a closed boundary and add its net.
                        add(next[n], .5 * lambda, a);
                        add(next[n], .5 * sign * lambda, f);
                        if ((crossing && sign < 0) || (shadow && !d && sign < 0)) {
                            // The aperture prescribes incoming radiation only.
                            // M1 can also send light back across the inlet. M2
                            // through M4 retain two strictly upward directions.
                            if constexpr (std::tuple_size_v<State> == 4) {
                                if (crossing) {
                                    auto const escape = outgoingY(a, -1);
                                    add(next[n], -lambda, escape);
                                    outgoing += lambda * escape[0];
                                }
                            }
                            double const first = crossing ? s * aperture(x(i), dx, .25) : c;
                            double const second = crossing ?
                                (mode.empty() ? s * aperture(x(i), dx, .75) : 0.) :
                                (single ? 0. : c);
                            add(next[n], lambda * first, up);
                            add(next[n], lambda * second, down);
                            incoming += lambda * (first + second);
                        } else if (shadow && d) {
                            if (!single) {
                                // One direction enters at each transverse
                                // edge. Extrapolate the escaping population.
                                double const escape =
                                    std::clamp(.5 * (s * a[0] + sign * a[2]), 0., s * a[0]);
                                add(next[n], lambda * s, sign > 0 ? down : up);
                                if constexpr (std::tuple_size_v<State> > 4) {
                                    add(next[n], -lambda * escape, sign > 0 ? up : down);
                                } else if (a[0] > 0) {
                                    // M1 has only a single local angular state.
                                    add(next[n], -lambda * escape / a[0], a);
                                }
                                incoming += lambda * s;
                                outgoing += lambda * escape;
                            }
                        } else {
                            // Transmissive downstream boundary.
                            add(next[n], -sign * lambda, f);
                            outgoing += sign * lambda * f[0];
                        }
                    };
                    side(0, -1, n - 1, i == 0);
                    side(0, 1, n + 1, i + 1 == nx);
                    side(1, -1, n - nx, j == 0);
                    side(1, 1, n + nx, j + 1 == ny);
                }
            }
            u.swap(next);
            for (int n = 0; n < nx * ny; ++n) {
                auto& a = u[n];
                if (line) {
                    scatter(a, dt);
                } else {
                    if (shadow) {
                        double const depth = dt * chi[n];
                        for (double& moment : a) {
                            moment /= 1 + depth;
                        }
                        absorbed += depth * a[0];
                    }
                    if (!(a[0] >= 0)) {
                        throw std::runtime_error("Negative beam energy");
                    }
                    if (crossing) {
                        underflow += clearUnderflow(a);
                    }
                    if (!single) {
                        align(a, up, down, crossing ? 0 : 1);
                    }
                }
#ifndef NDEBUG
                if (!(std::isfinite(a[0]) && std::hypot(a[1], a[2]) <= (1 + 1e-11) * a[0])) {
                    throw std::runtime_error("Invalid planar radiation state");
                }
#endif
            }
            time += dt;
            ++steps;
        }

        std::ofstream csv;
        if (run.output) {
            csv.exceptions(std::ios::badbit | std::ios::failbit);
            csv.open(std::string(run.name) + ".csv");
            csv << "x,y,E,Fx,Fy,Pxx,Pxy,Pyy";
            if constexpr (std::tuple_size_v<State> >= 16) {
                csv << ",Qxxx,Qxxy,Qxyy,Qyyy";
            }
            if constexpr (std::tuple_size_v<State> == 25) {
                csv << ",Rxxxx,Rxxxy,Rxxyy,Rxyyy,Ryyyy";
            }
            csv << (crossing ? ",E_rays" : shadow ? ",chi" : ",r") << '\n' << std::setprecision(17);
        }
        long double energy = 0;
        double error = 0, diagnostic = 0;
        int count = 0;
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                int const n = i + nx * j;
                auto const& a = u[n];
                energy += a[0];
                double reference = std::hypot(x(i), y(j));
                if (crossing) {
                    reference = y(j) > s * end ? 0. :
                                                 aperture(x(i) - y(j), dx, .25) +
                            (mode.empty() ? aperture(x(i) + y(j), dx, .75) : 0.);
                    error += std::abs(a[0] - reference);
                    if (j + 1 == ny) {
                        diagnostic += a[2] * dx;
                    }
                } else if (shadow) {
                    reference = chi[n];
                    if (i == nx - 1 && std::abs(y(j)) <= std::max(.03, dy / 2)) {
                        diagnostic += a[0];
                        ++count;
                    }
                } else if (reference > end) {
                    diagnostic += a[0] * dx * dy;
                }
                if (run.output) {
                    csv << x(i) << ',' << y(j) << ',' << a[0] << ',' << a[1] << ',' << a[2];
                    if constexpr (std::tuple_size_v<State> == 4) {
                        auto const p = fluxes(a);
                        csv << ',' << p[0][1] << ',' << p[0][2] << ',' << p[1][2];
                    } else {
                        csv << ',' << a[4] << ',' << a[5] << ',' << a[7];
                    }
                    if constexpr (std::tuple_size_v<State> >= 16) {
                        csv << ',' << a[9] << ',' << a[10] << ',' << a[12] << ',' << a[14];
                    }
                    if constexpr (std::tuple_size_v<State> == 25) {
                        csv << ',' << a[16] << ',' << a[17] << ',' << a[19] << ',' << a[21] << ',' << a[23];
                    }
                    csv << ',' << reference << '\n';
                }
            }
        }
        if (run.output) {
            csv.close();
        }
        double const budget = (line ? 1. : 0.) + incoming * dx * dy;
        double const residual =
            std::abs((energy + outgoing + absorbed + underflow) * dx * dy - budget) / budget;
        if (!(residual < 1e-9)) {
            throw std::runtime_error("Planar radiation energy budget failed");
        }
        std::printf("steps=%lld energy_residual=%.9g energy=%.10g ", steps, residual,
            double(energy * dx * dy));
        if (crossing) {
            std::printf("underflow_energy=%.9Lg ", underflow * dx * dy);
            std::printf("outgoing_flux=%.9g ray_L1=%.9g\n", diagnostic, error / (nx * ny));
        } else if (shadow) {
            std::printf("downstream_center_E=%.9g absorbed=%.9g\n", diagnostic / std::max(1, count),
                double(absorbed * dx * dy));
        } else {
            std::printf("outside_front=%.9g\n", diagnostic);
        }
    }
}    // namespace

void runRadiationPlane(Run const& run) {
    if (run.name.ends_with("_m4")) {
        evolvePlane<radiation::M4>(run);
    } else if (run.name.ends_with("_m3")) {
        evolvePlane<radiation::M3>(run);
    } else if (run.name.ends_with("_m2")) {
        evolvePlane<radiation::M2>(run);
    } else {
        evolvePlane<plane::M1>(run);
    }
}
}    // namespace problems
