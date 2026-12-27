// Measurements and moving refinement regions for the 3D MHD examples.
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
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "amr_mhd.hpp"
#include "mhd_volume_ct.hpp"

namespace mhd::volume {

inline bool refine(amr::MHD<3, 3>& grid, Case kind, double time,
    std::function<void()> const& beforeChange = {}) {
    double const crest = grid.maxLevel() && literature::wave(kind) ?
        std::fmod(sqrt3 * literature::speed(kind) * time, 1.) : 0.;
    std::vector<std::vector<amr::PointD<3>>> tags(grid.maxLevel());
    for (int level = 0; level < grid.maxLevel(); ++level) {
        int const n = grid.baseWidth() * amr::refinementPower(level);
        if (literature::wave(kind)) {
            tags[level].push_back({int(crest * n), 0, 0});
        } else {
            int const block = grid.blockSize();
            double const h = 1. / n, l = literature::length(kind);
            double const limit = (kind == Case::loop ? .3 : 3.) + .5 * sqrt3 * block * h * l;
            for (int i = 0; i < n; i += block)
                for (int j = 0; j < n; j += block)
                    for (int k = 0; k < n; k += block) {
                        Point const x{(i + .5 * block) * h, (j + .5 * block) * h, (k + .5 * block) * h};
                        auto const r = offset(kind, x, time);
                        if (std::hypot(r[0], r[1]) <= limit)
                            tags[level].push_back({i, j, k});
                    }
        }
    }
    return grid.regrid(
        amr::makeLayout<3>(grid.baseWidth(), std::move(tags), grid.layoutMode(), grid.blockSize()),
        beforeChange);
}

inline State reference(Case kind, Point const& x, double h, double time) {
    if (literature::wave(kind))
        return waveMean(kind, x, time, h);
    using Q = dg_detail::QuadratureMatrices<1, 4, Quadrature::gaussLegendre>;
    State mean{};
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            for (int k = 0; k < 4; ++k) {
                Point const y{x[0] + .5 * h * double(Q::Points::nodes[i]),
                    x[1] + .5 * h * double(Q::Points::nodes[j]),
                    x[2] + .5 * h * double(Q::Points::nodes[k])};
                double const weight = double(Q::analysis[0][i] * Q::analysis[0][j] * Q::analysis[0][k]);
                auto const exact = smoothState(kind, y, time);
                for (int f = 0; f < State::kPsi; ++f)
                    mean[f] += weight * exact[f];
            }
    return mean;
}

// Retain the higher tensor-product curl modes when measuring magnetic
// dissipation. Cell means alone would miss the initially unresolved field.
inline double magneticEnergy(amr::MHD<3, 3> const& grid, std::size_t patch, int i, double h) {
    double square = 0;
    if (grid.useCT()) {
        auto const b = amr::PotentialBasis<3, 3>::curl(grid.potential(patch)[i], grid.background(), h);
        for (auto const& component : b)
            for (int m = 0; m < 64; ++m) {
                int const a = m / 16, b = m / 4 % 4, c = m % 4;
                square += component[m] * component[m] / ((2*a+1) * (2*b+1) * (2*c+1));
            }
    } else {
        for (int d = 0; d < 3; ++d) {
            auto const& modes = grid.state(patch)[5 + d];
            for (std::size_t m = 0; m < modes.size(); ++m) {
                auto const [a, b, c] = dg_detail::gradedPowers<3, 3>[m];
                square += modes[m][i] * modes[m][i] / ((2*a+1) * (2*b+1) * (2*c+1));
            }
        }
    }
    return .5 * square;
}

class Profile {
    std::ofstream csv_;

    void writeGas(auto const& gas) {
        csv_ << ',' << gas.rho;
        for (double v : gas.velocity)
            csv_ << ',' << v;
        csv_ << ',' << gas.pressure;
        for (double b : gas.magnetic)
            csv_ << ',' << b;
    }

public:
    Profile(std::string const& file, bool reference) {
        if (!file.empty()) {
            csv_.exceptions(std::ios::badbit | std::ios::failbit);
            csv_.open(file);
            csv_ << std::setprecision(17) << "time,x,y,z,h,rho,vx,vy,vz,p,Bx,By,Bz,E";
            if (reference)
                csv_ << ",rho_ref,vx_ref,vy_ref,vz_ref,p_ref,Bx_ref,By_ref,Bz_ref";
            csv_ << '\n';
        }
    }
    void row(double time, Point const& x, double h, State const& u, State const* exact = nullptr) {
        if (csv_.is_open()) {
            csv_ << time << ',' << x[0] << ',' << x[1] << ',' << x[2] << ',' << h;
            writeGas(u.primitive());
            csv_ << ',' << u[4];
            if (exact)
                writeGas(exact->primitive());
            csv_ << '\n';
        }
    }
    void close() {
        if (csv_.is_open())
            csv_.close();
    }
};

inline void reportPatch(amr::MHD<3, 3> const& grid, Case kind, double time, double& magneticStart,
    std::string const& file) {
    Profile csv(file, true);
    double magnetic = 0, density = 0, velocity = 0, pressure = 0, field = 0;
    double cc = 0, ss = 0, cs = 0, mc = 0, ms = 0;
    double const l = literature::length(kind);
    for (std::size_t p = 0; p < grid.size(); ++p) {
        auto const& region = grid.region(p);
        double const h = 1. / (grid.baseWidth() * amr::refinementPower(region.level));
        double const dv = h * h * h;
        std::optional<WaveProfile> wave;
        if (literature::wave(kind))
            wave.emplace(kind, h);
        forEach(region.box, [&](auto const& point) {
            int const i = region.box.flatten(point);
            State u;
            for (int f = 0; f < State::fieldCount(); ++f)
                u[f] = grid.state(p)[f][0][i];
            Point x;
            for (int d = 0; d < 3; ++d)
                x[d] = (point[d] + .5) * h;
            double const phi = wave ? phase(kind, x, time) : 0.;
            double const cosine = wave ? std::cos(phi) : 0.;
            auto const ref = wave ? wave->mean(cosine) : reference(kind, x, h, time);
            magnetic += dv * magneticEnergy(grid, p, i, h);
            density += dv * std::abs(u[3] - ref[3]);
            pressure += dv * std::abs(u.getPressure() - ref.getPressure());
            for (int d = 0; d < 3; ++d) {
                velocity += dv * std::abs(u[d] / u[3] - ref[d] / ref[3]);
                field += dv * std::abs(u[5 + d] - ref[5 + d]);
            }
            if (wave) {
                // Sine and cosine need not be orthogonal on an AMR layout.
                double const c = wave->attenuation * cosine;
                double const s = wave->attenuation * std::sin(phi);
                double const signal = (u[3] - 1) / (literature::amplitude * wave->mode[3]);
                cc += dv * c * c;
                ss += dv * s * s;
                cs += dv * c * s;
                mc += dv * signal * c;
                ms += dv * signal * s;
            }
            for (double& value : x)
                value = l * (value - (l == 1 ? 0. : .5));
            csv.row(time, x, l * h, u, &ref);
        });
    }
    csv.close();
    if (!magneticStart)
        magneticStart = magnetic;
    if (!(magneticStart > 0))
        throw std::runtime_error("Unresolved magnetic field on 3D MHD mesh");
    std::printf("time=%.12g magnetic_energy=%.12g magnetic_energy_ratio=%.10g "
                "rho_l1=%.10g velocity_l1=%.10g pressure_l1=%.10g B_l1=%.10g",
        time, magnetic, magnetic / magneticStart, density, velocity, pressure, field);
    if (literature::wave(kind)) {
        double const det = cc * ss - cs * cs;
        double const c = (ss * mc - cs * ms) / det, s = (cc * ms - cs * mc) / det;
        std::printf(" amplitude_ratio=%.10g phase_error_rad=%.10g", std::hypot(c, s), std::atan2(-s, c));
    }
    std::puts("");
}

inline void reportFV(ConstrainedGrid const& grid, Shock kind, double time, std::string const& file) {
    Profile csv(file, kind == Shock::ryu);
    double const h = grid.width(), volume = h * h * h;
    double minRho = std::numeric_limits<double>::max(), minP = minRho;
    double magnetic = 0, kinetic = 0, angular = 0, transverse = 0;
    double error = 0, bxError = 0;
    auto const states = kind == Shock::ryu ? literature::plateaus() : std::array<literature::Tube, 8>{};
    double const bx = kind == Shock::brio ? .75 : states.front()[5];
    auto const total = grid.totals();
    for (int i = 0; i < grid.size(); ++i) {
        auto const& u = grid.state(i);
        auto const x = grid.center(i);
        minRho = std::min(minRho, u[3]);
        minP = std::min(minP, u.getPressure());
        magnetic += volume * .5 * u.magneticSquared();
        kinetic += volume * .5 * u.momentumSquared() / u[3];
        transverse += volume * std::abs(u[5]);
        angular += volume * ((x[0] - .5) * u[1] - (x[1] - .5) * u[0]);
        if (tube(kind))
            bxError = std::max(bxError, std::abs(u[5] - bx));
        if (kind == Shock::ryu) {
            auto const mean = literature::tubeMean(states, x[0] - h / 2, x[0] + h / 2, time);
            error += volume * std::abs(u[3] - mean[3]);
            State exact;
            std::copy(mean.begin(), mean.end(), exact.begin());
            csv.row(time, x, h, u, &exact);
        } else {
            csv.row(time, x, h, u);
        }
    }
    csv.close();
    double const div = grid.maxDivergence();
    std::printf("time=%.12g mass=%.15g energy=%.15g min_rho=%.10g min_p=%.10g "
                "divB_face_max=%.10g magnetic_energy=%.10g kinetic_energy=%.10g thermal_energy=%.10g",
        time, total[3], total[4], minRho, minP, div, magnetic, kinetic, total[4] - magnetic - kinetic);
    if (tube(kind))
        std::printf(" Bx_error_max=%.10g", bxError);
    if (kind == Shock::ryu)
        std::printf(" rho_l1=%.10g", error);
    if (kind == Shock::sheet)
        std::printf(" mean_abs_Bx=%.10g", transverse);
    if (kind == Shock::rotor)
        std::printf(" Lz=%.10g", angular);
    std::puts("");
    if (!(minRho > 0 && minP > 0 && div * h < 1.e-9))
        throw std::runtime_error("3D MHD positivity or face-divergence check failed");
}

}    // namespace mhd::volume
