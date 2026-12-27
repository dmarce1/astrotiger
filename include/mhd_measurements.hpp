// Benchmark-specific diagnostics for the periodic MHD patch solver.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <functional>
#include <iomanip>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "amr_mhd.hpp"
#include "mhd_literature.hpp"

namespace mhd::literature {

inline void reportTube(auto const& cells, int n, double time, std::string const& file) {
    auto const states = plateaus();
    std::ofstream csv;
    if (!file.empty()) {
        csv.exceptions(std::ios::failbit | std::ios::badbit);
        csv.open(file);
        csv << std::setprecision(17)
            << "x,rho,vx,vy,vz,p,Bx,By,Bz,rho_ref,vx_ref,vy_ref,vz_ref,p_ref,Bx_ref,By_ref,Bz_"
               "ref\n";
    }
    double const h = 1.0 / n;
    double bxError = 0;
    Tube error{};
    for (int i = 0; i < n; ++i) {
        Tube u;
        for (int f = 0; f < Tube::fieldCount(); ++f)
            u[f] = cells[f][0][i];
        auto const mean = tubeMean(states, i * h, (i + 1) * h, time);
        for (int f = 0; f < Tube::kPsi; ++f)
            error[f] += h * std::abs(u[f] - mean[f]);
        bxError = std::max(bxError, std::abs(u[5] - states[0][5]));
        if (csv.is_open()) {
            csv << (i + 0.5) * h;
            for (auto const& gas : {u.primitive(), mean.primitive()}) {
                csv << ',' << gas.rho;
                for (double v : gas.velocity)
                    csv << ',' << v;
                csv << ',' << gas.pressure;
                for (double b : gas.magnetic)
                    csv << ',' << b;
            }
            csv << '\n';
        }
    }
    if (csv.is_open())
        csv.close();
    std::printf("rho_l1=%.10g energy_l1=%.10g momentum_l1=%.10g Bx_error_max=%.10g "
                "By_l1=%.10g Bz_l1=%.10g\n",
        error[3], error[4], error[0] + error[1] + error[2], bxError, error[6], error[7]);
}

inline State reference(Case problem, Point const& x, double h, double time) {
    if (wave(problem))
        return waveMean(problem, x, time, h);
    // Project the translated vortex or passive loop onto each actual leaf.
    // The quadrature is independent of the order used for initialization.
    using Q = dg_detail::QuadratureMatrices<1, 8, Quadrature::gaussLegendre>;
    State mean{};
    for (int i = 0; i < 8; ++i) {
        for (int j = 0; j < 8; ++j) {
            Point const y{x[0] + 0.5 * h * double(Q::Points::nodes[i]),
                x[1] + 0.5 * h * double(Q::Points::nodes[j])};
            double const w = double(Q::analysis[0][i] * Q::analysis[0][j]);
            if (problem == Case::loop) {
                auto const b = loopField(y, time);
                mean[5] += w * b[0];
                mean[6] += w * b[1];
            } else {
                auto const exact = vortex(y, time);
                for (int f = 0; f < State::kPsi; ++f)
                    mean[f] += w * exact[f];
            }
        }
    }
    return mean;
}

// Project onto the eigenvector of the linearized system at rho=c_sound=1.
// In (delta p, delta v, delta B) the linear wave operator is symmetric.
// The propagating eigenvectors in Appendix A have squared norm two.
// The independent entropy perturbation is delta rho - delta p.
struct Harmonic {
    double cc = 0, ss = 0, cs = 0, mc = 0, ms = 0;
    double leakage = 0, error = 0, nonlinear = 0;
    void add(Case problem, State const& u, Point const& x, double h, double time) {
        auto const base = waveBase();
        auto const mode = eigenvector(problem);
        double dp = u[4] - base[4];
        for (int d = 5; d < 8; ++d)
            dp -= base[d] * (u[d] - base[d]);
        dp *= State::adiabaticIndex() - 1;
        auto residual = u;
        for (int f = 0; f < State::kPsi; ++f)
            residual[f] -= base[f];
        residual[3] -= dp;
        residual[4] = dp;
        double coefficient = mode[3] * dp;
        for (int d = 0; d < 3; ++d)
            coefficient += mode[d] * residual[d] + mode[5 + d] * residual[5 + d];
        coefficient *= 0.5;
        // The residual includes entropy and any spurious normal-field mode.
        for (int f = 0; f < State::kPsi; ++f) {
            if (f != 3)
                residual[f] -= coefficient * (f == 4 ? mode[3] : mode[f]);
            leakage += h * h * residual[f] * residual[f];
        }
        nonlinear += h * h * std::abs(u.getPressure() - base.getPressure() - dp);
        double const phi = phase(problem, x, time);
        double const a = h * attenuation(h);
        double const c = a * std::cos(phi), s = a * std::sin(phi);
        cc += c * c;
        ss += s * s;
        cs += c * s;
        mc += h * coefficient * c;
        ms += h * coefficient * s;
        error += h * std::abs(h * coefficient / amplitude - c);
    }
    // A nonuniform leaf mesh does not have orthogonal sampled sine and cosine.
    Point fit() const {
        double const det = (cc * ss - cs * cs) * amplitude;
        double const c = (ss * mc - cs * ms) / det;
        double const s = (cc * ms - cs * mc) / det;
        return {std::hypot(c, s), std::atan2(-s, c)};
    }
};

// Restrict the symmetry comparison to the common base partition. This avoids
// sampling different physical volumes on a nonsymmetric adaptive layout.
struct Diagnostics {
    double energy = 0, magnetic = 0, kinetic = 0, angular = 0, ambient = 0;
    double densityError = 0, velocityError = 0, pressureError = 0, fieldError = 0;
    double symmetry = 0, parallel = 0, perpendicular = 0, transverse = 0;
    double minPressure = std::numeric_limits<double>::max();
    Harmonic harmonic;
};

template <int N>
double magneticEnergy(amr::MHD<2, N> const& grid, std::size_t p, int cell, double h) {
    // Integrate |B|^2 by Legendre orthogonality, including the higher CT modes.
    double result = 0;
    if (grid.useCT()) {
        auto const b =
            amr::PotentialBasis<2, N>::curl(grid.potential(p)[cell], grid.background(), h);
        for (auto const& row : b)
            for (int i = 0; i <= N; ++i)
                for (int j = 0; j <= N; ++j) {
                    double const v = row[(N + 1) * i + j];
                    result += v * v / ((2 * i + 1) * (2 * j + 1));
                }
    }
    for (int f = grid.useCT() ? 7 : 5; f < 8; ++f) {
        auto const& modes = grid.state(p)[f];
        for (std::size_t m = 0; m < modes.size(); ++m) {
            auto const [i, j] = dg_detail::gradedPowers<2, N>[m];
            double const v = modes[m][cell];
            result += v * v / ((2 * i + 1) * (2 * j + 1));
        }
    }
    return 0.5 * result;
}

template <int N>
Diagnostics measure(
    amr::MHD<2, N> const& grid, Case problem, double time, std::string const& file = {}) {
    Diagnostics result{};
    std::ofstream csv;
    if (!file.empty()) {
        csv.exceptions(std::ios::badbit | std::ios::failbit);
        csv.open(file);
        csv << std::setprecision(17)
            << "time,x,y,h,rho,vx,vy,vz,p,Bx,By,Bz,E,magnetic_pressure,mach";
        if (smooth(problem))
            csv << ",rho_ref,vx_ref,vy_ref,vz_ref,p_ref";
        if (smooth(problem) || problem == Case::loop)
            csv << ",Bx_ref,By_ref,Bz_ref";
        csv << '\n';
    }
    bool const blast = problem == Case::blast || problem == Case::alignedBlast;
    int const n = grid.baseWidth();
    std::vector<double> density;
    if (problem == Case::rotor || blast || problem == Case::sheet)
        density.resize(n * n);
    for (std::size_t p = 0; p < grid.size(); ++p) {
        auto const& [level, box] = grid.region(p);
        auto const& fields = grid.state(p);
        int const scale = amr::refinementPower(level);
        double const h = 1.0 / (n * scale), volume = h * h;
        forEach(box, [&](auto const& point) {
            int const i = box.flatten(point);
            Point const x{h * (point[0] + 0.5), h * (point[1] + 0.5)};
            State u;
            for (int f = 0; f < State::fieldCount(); ++f)
                u[f] = fields[f][0][i];
            auto const gas = u.primitive();
            result.minPressure = std::min(result.minPressure, gas.pressure);
            result.energy += volume * u.getEnergy();
            result.magnetic += volume * magneticEnergy(grid, p, i, h);
            result.kinetic += volume * 0.5 * u.momentumSquared() / gas.rho;
            if (!density.empty()) {
                int const index = (point[0] / scale) * n + (point[1] / scale);
                density[index] += gas.rho / (scale * scale);
            }
            if (csv.is_open()) {
                double const size = length(problem);
                double const shift = size == 1 ? 0. : 0.5;
                csv << time << ',' << size * (x[0] - shift) << ',' << size * (x[1] - shift) << ','
                    << size * h << ',' << gas.rho;
                for (double v : gas.velocity)
                    csv << ',' << v;
                csv << ',' << gas.pressure;
                for (double b : gas.magnetic)
                    csv << ',' << b;
                csv << ',' << u.getEnergy() << ',' << 0.5 * u.magneticSquared() << ','
                    << std::sqrt(u.momentumSquared() /
                           (gas.rho * State::adiabaticIndex() * gas.pressure));
            }
            if (smooth(problem) || problem == Case::loop) {
                auto const ref = reference(problem, x, h, time);
                if (smooth(problem)) {
                    auto const ideal = ref.primitive();
                    result.densityError += volume * std::abs(gas.rho - ideal.rho);
                    result.pressureError += volume * std::abs(gas.pressure - ideal.pressure);
                    for (int d = 0; d < 3; ++d)
                        result.velocityError +=
                            volume * std::abs(gas.velocity[d] - ideal.velocity[d]);
                    if (wave(problem))
                        result.harmonic.add(problem, u, x, h, time);
                    if (csv.is_open()) {
                        csv << ',' << ideal.rho;
                        for (double v : ideal.velocity)
                            csv << ',' << v;
                        csv << ',' << ideal.pressure;
                    }
                }
                for (int d = 0; d < 3; ++d) {
                    result.fieldError += volume * std::abs(u[5 + d] - ref[5 + d]);
                    if (csv.is_open())
                        csv << ',' << ref[5 + d];
                }
            } else if (problem == Case::rotor) {
                double const a = x[0] - 0.5, b = x[1] - 0.5;
                double const l = volume * (a * u[1] - b * u[0]);
                if (std::hypot(a, b) < 0.115)
                    result.angular += l;
                else
                    result.ambient += l;
            } else if (blast) {
                // Last 5% compression along the field and the perpendicular.
                double const a = std::abs(x[0] - 0.5), b = std::abs(x[1] - 0.5);
                if (gas.rho > 1.05) {
                    bool const diagonal = problem == Case::blast;
                    double const along = diagonal ? std::abs(x[0] + x[1] - 1) / root2 : a;
                    double const across = diagonal ? std::abs(x[0] - x[1]) / root2 : b;
                    if (across <= 0.51 * h)
                        result.parallel = std::max(result.parallel, along);
                    if (along <= 0.51 * h)
                        result.perpendicular = std::max(result.perpendicular, across);
                }
            } else {
                result.transverse += volume * std::abs(u[5]);
            }
            if (csv.is_open())
                csv << '\n';
        });
    }
    if (csv.is_open())
        csv.close();
    for (std::size_t i = 0; i < density.size(); ++i) {
        result.symmetry += std::abs(density[i] - density[density.size() - 1 - i]) / (n * n);
    }
    return result;
}

inline void report(Case problem, double time, Diagnostics const& d, double startMagnetic) {
    std::printf("time=%.12g magnetic_energy=%.12g kinetic_energy=%.12g thermal_energy=%.12g "
                "sample_min_p=%.10g ",
        time, d.magnetic, d.kinetic, d.energy - d.kinetic - d.magnetic, d.minPressure);
    if (smooth(problem)) {
        std::printf("rho_l1=%.10g velocity_l1=%.10g pressure_l1=%.10g B_l1=%.10g ", d.densityError,
            d.velocityError, d.pressureError, d.fieldError);
        if (wave(problem)) {
            auto const& w = d.harmonic;
            auto const [ratio, phaseError] = w.fit();
            std::printf("mode_l1_scaled=%.10g amplitude_ratio=%.10g phase_error_rad=%.10g "
                        "leakage_rms_scaled=%.10g pressure_nonlinear_l1=%.10g ",
                w.error, ratio, phaseError, std::sqrt(w.leakage) / amplitude, w.nonlinear);
        }
    } else if (problem == Case::loop) {
        std::printf("passive_B_l1=%.10g magnetic_energy_ratio=%.10g ", d.fieldError,
            d.magnetic / startMagnetic);
    } else {
        std::printf("rho_symmetry_l1=%.10g ", d.symmetry);
        if (problem == Case::rotor)
            std::printf("core_Lz=%.10g ambient_Lz=%.10g ", d.angular, d.ambient);
        else if (problem == Case::sheet)
            std::printf("mean_abs_Bx=%.10g ", d.transverse);
        else
            std::printf(
                "shock_parallel=%.10g shock_perpendicular=%.10g ", d.parallel, d.perpendicular);
    }
    std::printf("\n");
}

// Track the support of the translated data, even for a magnetically weak loop.
// The patch builder adds the same periodic guard tiles as for a fluid tag.
inline bool refine(auto& grid, Case problem, double time, double threshold,
    std::function<void()> const& beforeChange = {}) {
    if (!grid.maxLevel())
        return false;
    if (problem == Case::blast || problem == Case::alignedBlast || problem == Case::rotor)
        return grid.adapt(threshold, beforeChange);
    double const crest = wave(problem) ? std::fmod(root2 * speed(problem) * time, 1.) : 0.;
    std::vector<std::vector<amr::Point>> tags(grid.maxLevel());
    for (int level = 0; level < grid.maxLevel(); ++level) {
        int const n = grid.baseWidth() * amr::refinementPower(level);
        auto& cells = tags[level];
        if (wave(problem)) {
            // Follow one intersection of the wave crest with the x axis.
            cells.push_back({int(crest * n), 0});
        } else if (problem == Case::sheet) {
            for (int x : {n / 4, 3 * n / 4})
                for (int j = 0; j < n; j += grid.blockSize())
                    cells.push_back({x, j});
        } else {
            double const elapsed = time / length(problem);
            double const cx = std::fmod(0.5 + (problem == Case::loop ? 2 : 1) * elapsed, 1.);
            double const cy = std::fmod(0.5 + elapsed, 1.);
            double const r = 0.15 * n;
            // One tag per tile intersecting the disk of radius three vortex
            // scale lengths or one loop radius. Wrap the centers periodically.
            int const block = grid.blockSize();
            for (int i = 0; i < n; i += block) {
                double const dx = std::abs(std::remainder(i + 0.5 * block - cx * n, n));
                if (dx > r + 0.5 * block)
                    continue;
                for (int j = 0; j < n; j += block) {
                    double const dy = std::abs(std::remainder(j + 0.5 * block - cy * n, n));
                    if (std::hypot(
                            std::max(0., dx - 0.5 * block), std::max(0., dy - 0.5 * block)) <= r)
                        cells.push_back({i, j});
                }
            }
        }
    }
    return grid.regrid(
        amr::makeLayout<2>(grid.baseWidth(), std::move(tags), grid.layoutMode(), grid.blockSize()),
        beforeChange);
}

struct RegridState {
    double divergence = 0, normal = 0, energy = 0;
    double minPressure = std::numeric_limits<double>::max();

    static RegridState sample(auto const& grid) {
        RegridState r;
        r.divergence = grid.maxMagneticDivergence();
        r.normal = grid.maxNormalJump();
        for (std::size_t p = 0; p < grid.size(); ++p) {
            auto const& u = grid.state(p);
            double const h = 1.0 / (grid.baseWidth() * amr::refinementPower(grid.region(p).level));
            for (int c = 0; c < grid.region(p).box.volume(); ++c) {
                State mean;
                for (int f = 0; f < State::fieldCount(); ++f)
                    mean[f] = u[f][0][c];
                r.minPressure = std::min(r.minPressure, mean.getPressure());
                r.energy += h * h * mean.getEnergy();
            }
        }
        return r;
    }

    void record(RegridState const& r) {
        divergence = std::max(divergence, r.divergence);
        normal = std::max(normal, r.normal);
        minPressure = std::min(minPressure, r.minPressure);
    }
};

}    // namespace mhd::literature
