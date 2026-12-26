#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "literature_hydro_fv.hpp"
#include "problems.hpp"

namespace problems {
namespace {

    using namespace literature_hydro;

    struct Totals {
        double mass = 0, energy = 0, angular = 0;
    };

    template <class State>
    Totals totals(Domain const& d, std::vector<State> const& cells) {
        long double mass = 0, energy = 0, angular = 0;
        for (int j = 0; j < d.ny; ++j) {
            for (int i = 0; i < d.nx; ++i) {
                auto const& s = cells[d.index(i, j)];
                mass += s.getDensity();
                energy += s.getEnergy();
                angular += d.x(i) * s[1] - d.y(j) * s[0];
            }
        }
        return {double(mass * d.volume()), double(energy * d.volume()), double(angular * d.volume())};
    }

    // Locations from finite differences are estimates at cell faces. Keep
    // the underlying solution in the CSV for comparisons on nested grids.
    template <class State>
    void shockDiagnostics(Domain const& d, std::vector<State> const& cells,
        std::optional<Tube<State>> const& tube, double time) {
        auto const strongest = [&](int j, double lo, double hi, auto const& jump) {
            double value = 0;
            std::optional<double> location;
            for (int i = 1; i < d.nx; ++i) {
                double const x = d.x0 + i * d.dx;
                if (x < lo || x > hi) {
                    continue;
                }
                auto const& l = cells[d.index(i - 1, j)];
                auto const& r = cells[d.index(i, j)];
                double const score = jump(l, r);
                if (score > value) {
                    value = score;
                    location = x;
                }
            }
            return location;
        };
        auto const pressureDrop = [](auto const& l, auto const& r) {
            return l.getPressure() - r.getPressure();
        };
        if (d.name == "leblanc") {
            double const contact = tube->x0 + time * tube->uStar;
            double const shock = tube->x0 + time * tube->shock;
            double const mid = 0.5 * (contact + shock);
            auto const x = strongest(0, tube->x0, mid, [](auto const& l, auto const& r) {
                return std::abs(l.getDensity() - r.getDensity());
            });
            double peak = 0;
            for (int i = 0; i < d.nx; ++i) {
                auto const& u = cells[i];
                if (d.x(i) > tube->x0) {
                    peak = std::max(peak, u.getPressure() / (State::kGammaMinusOne * u.getDensity()));
                }
            }
            if (auto const front = strongest(0, mid, 9, pressureDrop))
                std::printf(" shock_x=%.9g", *front);
            std::printf(" shock_exact=%.9g", shock);
            if (x)
                std::printf(" contact_x=%.9g", *x);
            std::printf(" contact_exact=%.9g e_overshoot=%.9g", contact,
                peak - tube->pStar / (State::kGammaMinusOne * tube->rhoShock));
        } else if (d.name == "double_rarefaction") {
            auto const& center = cells[d.nx / 2];
            std::printf(" p_center=%.9g p_star=%.9g e_center=%.9g head_left=%.9g tail_left=%.9g",
                center.getPressure(), tube->pStar,
                center.getPressure() / (center.getDensity() * State::kGammaMinusOne),
                tube->x0 + (tube->u0 - tube->a0) * time, tube->x0 - tube->aStar * time);
        } else if (d.name == "shu_osher") {
            auto const shock = strongest(0, -5, 5, pressureDrop);
            if (!shock)
                return;
            std::printf(" shock_x=%.9g", *shock);
            double low = std::numeric_limits<double>::max(), high = 0, xPeak = 0;
            for (int i = 0; i < d.nx; ++i) {
                if (d.x(i) > *shock - 2 && d.x(i) < *shock - 0.2) {
                    double const rho = cells[i].getDensity();
                    low = std::min(low, rho);
                    if (rho > high) {
                        high = rho;
                        xPeak = d.x(i);
                    }
                }
            }
            if (high > 0) {
                std::printf(" wave_range=%.9g wave_peak_x=%.9g", high - low, xPeak);
            }
        } else if (d.name == "implosion") {
            // Outward momentum of the original low-density triangle. Small
            // off-axis perturbations need not preserve the diagonal jet.
            double px = 0, py = 0;
            for (int j = 0; j < d.ny; ++j) {
                for (int i = 0; d.x(i) + d.y(j) < 0.15; ++i) {
                    auto const& s = cells[d.index(i, j)];
                    if (s[0] > 0 && s[1] > 0) {
                        px += s[0];
                        py += s[1];
                    }
                }
            }
            if (px + py > 0) {
                std::printf(" core_outflow_angle_deg=%.9g", 180 / pi * std::atan2(py, px));
            }
        } else if (d.name == "double_mach") {
            // Estimate the triple point from the wall stem and the incoming
            // front. These are geometric proxies, especially on coarse grids.
            auto const stem = strongest(0, 1.0 / 6, 4, pressureDrop);
            double jet = 0, longest = 0;
            for (int i = 0; i < d.nx; ++i) {
                jet = cells[i].getDensity() > 12 ? jet + d.dx : 0;
                longest = std::max(jet, longest);
            }
            if (stem)
                std::printf(" wall_shock_x=%.9g", *stem);
            std::printf(" dense_wall_length=%.9g", longest);
            if (!stem)
                return;
            double const height = sqrt3 * (*stem - machFront(0, time));
            if (height > 3 * d.dx && height < 1) {
                std::printf(" triple_y_estimate=%.9g", height);
                int const j = int(0.5 * height / d.dx);
                auto const compression = [](auto const& l, auto const& r) {
                    return r.getPressure() - l.getPressure();
                };
                auto const foot = strongest(0, 1.0 / 6, *stem - d.dx, compression);
                auto const x = strongest(j, 1.0 / 6, *stem - d.dx, compression);
                if (foot && x)
                    std::printf(" reflected_angle_estimate_deg=%.9g",
                        180 / pi * std::atan2(j * d.dx, std::abs(*x - *foot)));
            }
        }
    }

    template <class State>
    void report(Run const& run, Domain const& d, Grid<State> const& grid,
        Totals initial, size_t step, double time) {
        auto const& cells = grid.cells;
        auto const final = totals(d, cells);
        auto const& b = grid.balance;
        double const dm = final.mass - initial.mass - b.mass;
        double const de = final.energy - initial.energy - b.energy - b.work;
        if (!(std::abs(dm) <= 1e-9 * std::max(initial.mass, final.mass) &&
            std::abs(de) <= 1e-9 * std::max(initial.energy, final.energy))) {
            throw std::runtime_error("Hydro test failed its mass or energy budget");
        }
        bool const exact = d.periodic() || d.riemann() || d.name == "keplerian_disk";
        std::optional<Tube<State>> tube;
        if (d.riemann()) {
            tube.emplace(d.name == "double_rarefaction");
        }
        std::ofstream csv;
        if (run.output) {
            csv.exceptions(std::ios::badbit | std::ios::failbit);
            std::string const suffix = time < run.finalTime ? "." + std::to_string(step) : "";
            csv.open(std::string(d.name) + suffix + ".csv");
            csv << "time,x,y,rho,vx,vy,p,energy,tau,specific_internal_energy,using_tau";
            if (exact) {
                csv << ",rho_reference,vx_reference,vy_reference,p_reference";
            }
            if (d.name == "keplerian_disk") {
                csv << ",r,specific_angular_momentum,circular_velocity";
            }
            csv << '\n' << std::setprecision(17);
        }
        double minP = std::numeric_limits<double>::max(), minRho = minP, peak = 0, peakX = 0;
        double rhoL1 = 0, vL1 = 0, maxPressureError = 0, entropyError = 0, symmetry = 0;
        double sinMode = 0, cosMode = 0, circularError = 0, annulus = 0;
        for (int j = 0; j < d.ny; ++j) {
            for (int i = 0; i < d.nx; ++i) {
                auto const& s = cells[d.index(i, j)];
                double const x = d.x(i), y = d.y(j), p = s.getPressure(), rho = s.getDensity();
                double const u = s[0] / rho, v = s[1] / rho;
                if (!(rho > 0 && p > 0 && std::isfinite(rho + u + v + p))) {
                    throw std::runtime_error("Nonphysical hydro test solution");
                }
                minP = std::min(minP, p);
                minRho = std::min(minRho, rho);
                if (rho > peak) {
                    peak = rho;
                    peakX = x;
                }
                if (run.output) {
                    csv << time << ',' << x << ',' << y << ',' << rho << ',' << u << ',' << v
                        << ',' << p << ',' << s.getEnergy() << ',' << s.getTau() << ','
                        << p / (State::kGammaMinusOne * rho) << ','
                        << s.useTau(s.energyResidual(1 / rho));
                }
                if (exact) {
                    State const ref = tube ? tube->cell(d, i, time) : profile<State>(d, i, j, time);
                    double const r = ref.getDensity(), ur = ref[0] / r, vr = ref[1] / r;
                    rhoL1 += std::abs(rho - r);
                    vL1 += std::hypot(u - ur, v - vr);
                    maxPressureError = std::max(maxPressureError, std::abs(p - ref.getPressure()));
                    if (run.output) {
                        csv << ',' << r << ',' << ur << ',' << vr << ',' << ref.getPressure();
                    }
                    if (d.acoustic()) {
                        double const phase = 2 * pi * x;
                        sinMode += (rho - 1) * std::sin(phase);
                        cosMode += (rho - 1) * std::cos(phase);
                    } else if (d.name == "isentropic_vortex") {
                        entropyError += std::abs(p / std::pow(rho, State::kGamma) -
                            ref.getPressure() / std::pow(r, State::kGamma));
                    } else if (d.name == "keplerian_disk") {
                        double const radius = std::hypot(x, y), l = x * v - y * u;
                        double const vc = radius * omega(x, y);
                        if (std::abs(radius - 1) <= std::max(0.1, 0.5 * d.dx) && radius > 0) {
                            circularError += std::abs(l / radius - vc);
                            ++annulus;
                        }
                        if (run.output) {
                            csv << ',' << radius << ',' << l << ',' << vc;
                        }
                    }
                }
                if (d.name == "implosion" || d.name == "double_rarefaction") {
                    size_t const mirror = d.ny == 1 ? size_t(d.nx - 1 - i) : d.index(j, i);
                    symmetry += std::abs(rho - cells[mirror].getDensity());
                }
                if (run.output) {
                    csv << '\n';
                }
            }
        }
        if (run.output) {
            csv.close();
        }
        double const n = double(cells.size());
        std::printf("case=%s steps=%zu t=%.15g nx=%d ny=%d order=%d gamma=%.12g mass=%.15g"
                    " energy=%.15g boundary_mass=%.12g boundary_energy=%.12g work=%.12g"
                    " mass_error=%.6g energy_error=%.6g rho_min=%.9g p_min=%.9g rho_max=%.9g"
                    " rho_peak_x=%.9g tau_uses=%zu samples=%zu retries=%zu",
            std::string(d.name).c_str(), step, time, d.nx, d.ny, run.order, State::kGamma, final.mass,
            final.energy, b.mass, b.energy, b.work, dm, de, minRho, minP, peak, peakX,
            b.tauUses, b.samples, grid.retries);
        if (exact) {
            std::printf(" rho_l1=%.9g velocity_l1=%.9g pressure_linf=%.9g", rhoL1 / n, vL1 / n,
                maxPressureError);
        }
        if (d.acoustic()) {
            double const speed = d.name == "acoustic_standing" ? 0 : (d.name == "acoustic_left" ? -1 : 1);
            double const expected = 1e-6 * std::sin(pi * d.dx) / (pi * d.dx);
            std::printf(" phase_error=%.9g amplitude_loss=%.9g",
                std::remainder(std::atan2(cosMode, sinMode) + 2 * pi * speed * time, 2 * pi),
                1 - 2 * std::hypot(sinMode, cosMode) / (n * expected));
        } else if (d.name == "isentropic_vortex") {
            std::printf(" entropy_l1=%.9g", entropyError / n);
        } else if (d.name == "keplerian_disk") {
            std::printf(" angular_momentum=%.12g angular_change=%.9g circular_speed_l1=%.9g",
                final.angular, final.angular - initial.angular, circularError / std::max(1., annulus));
        }
        if (d.name == "implosion" || d.name == "double_rarefaction") {
            std::printf(" symmetry_l1=%.9g", symmetry / n);
        }
        shockDiagnostics(d, cells, tube, time);
        std::putchar('\n');
    }

    template <class State>
    void evolve(Run const& run, Domain const& d) {
        Grid<State> grid(d);
        auto const initial = totals(d, grid.cells);
        double t = 0;
        size_t step = 0;
        do {
            double const dt = grid.advance(t, run.finalTime - t, run.order);
            t = dt >= run.finalTime - t ? run.finalTime : t + dt;
            ++step;
            if (t >= run.finalTime || (run.output && run.outputEvery > 0 && step % run.outputEvery == 0)) {
                report(run, d, grid, initial, step, t);
            }
        } while (t < run.finalTime);
    }
}    // namespace

void runLiteratureHydro(Run const& run) {
    literature_hydro::Domain const d(run.name, run.width);
    if (d.monatomic()) {
        evolve<literature_hydro::Monatomic>(run, d);
    } else {
        evolve<literature_hydro::Air>(run, d);
    }
}

}    // namespace problems
