#include <algorithm>
#include <charconv>
#include <cmath>
#include <exception>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string_view>

#include "ffe_gr.hpp"
#include "rotating_star.hpp"

namespace {

template <class T>
T parse(std::string_view text) {
    T value;
    auto const last = text.data() + text.size();
    auto const result = std::from_chars(text.data(), last, value);
    if (result.ec != std::errc{} || result.ptr != last || !std::isfinite(value)) {
        throw std::invalid_argument("Expected a finite numeric argument");
    }
    return value;
}

ffe::gr::Mesh background(ffe::gr::Grid grid, bool gr, double omega) {
    if (!gr) {
        return ffe::gr::flatMesh(grid, 1);
    }
    tov::RotatingStar const star(omega);
    auto const &s = star.equilibrium();
    std::cerr << std::setprecision(16) << "RotatingStar M=" << s.mass << " J=" << s.angularMomentum
              << " equator=" << s.equator << " pole=" << s.pole
              << " circumferential_radius=" << s.circumferentialRadius << " residual=" << s.residual
              << '\n';
    return ffe::gr::rotatingMesh(grid, star);
}

void writeFields(ffe::gr::Magnetosphere const &shell) {
    auto const &mesh = shell.mesh();
    auto const grid = mesh.grid();
    std::cout << "time,r,theta,phi,lapse,beta_phi_contravariant,Er,Etheta,Ephi,Br,Btheta,Bphi\n";
    for (int i = 0; i < grid.radial; ++i) {
        for (int j = 0; j < grid.polar; ++j) {
            auto const &g = mesh.point(i, j);
            for (int k = 0; k < grid.azimuth; ++k) {
                auto const &f = shell.fields(i, j, k);
                std::cout << shell.time() << ',' << g.r << ',' << mesh.theta(j) << ','
                          << mesh.phi(k) << ',' << g.alpha << ',' << g.beta / g.c << ',' << f.e.x
                          << ',' << f.e.y << ',' << f.e.z << ',' << f.b.x << ',' << f.b.y << ','
                          << f.b.z << '\n';
            }
        }
    }
}

void run(int argc, char **argv) {
    bool const dump = argc > 1 && std::string_view(argv[argc - 1]) == "--fields";
    argc -= dump;
    std::string_view const model = argc > 1 ? argv[1] : "gr";
    if ((model != "gr" && model != "flat") || (argc > 3 && argc != 10)) {
        throw std::invalid_argument("Usage: ffe_oblique [gr|flat [tilt_degrees [Nr Ntheta Nphi "
                                    "Rout end_time Omega mu]]] [--fields]");
    }
    bool const gr = model == "gr";
    double const tilt = argc >= 3 ? parse<double>(argv[2]) : 45;
    ffe::gr::Grid grid{33, 12, 16, gr ? 80. : 8.};
    double end = gr ? 30. : 3., omega = gr ? 0.01509 : 0.15, moment = 1;
    if (argc == 10) {
        grid = {
            parse<int>(argv[3]), parse<int>(argv[4]), parse<int>(argv[5]), parse<double>(argv[6])};
        end = parse<double>(argv[7]);
        omega = parse<double>(argv[8]);
        moment = parse<double>(argv[9]);
    }
    if (end <= 0 || tilt < 0 || tilt > 180 || moment == 0) {
        throw std::invalid_argument("Need positive duration, tilt in [0,180] and nonzero moment");
    }
    ffe::gr::Dipole const dipole{moment, tilt * (std::numbers::pi / 180)};
    ffe::gr::Magnetosphere shell(background(grid, gr, omega), omega, dipole);
    std::cout << std::setprecision(16);
    if (!dump) {
        std::cout
            << "time,phase,energy,power_star,torque_star,power_outer,torque_outer,injected,"
               "escaped,parallel_local,dominance_local,null_local,killing_loss,residual,caps,"
               "null_stages,max_divB,max_abs_EB_over_B2,min_B2_minus_E2,max_drift2,null_nodes\n";
    }
    ffe::gr::Budget total;
    double initial = 0;
    for (int sample = 0; sample <= 20; ++sample) {
        double const time = end * (sample / 20.);
        while (shell.time() < time) {
            double const dt = std::min(time - shell.time(), shell.mesh().maxStep());
            if (dump) {
                shell.step(dt);
                continue;
            }
            auto const b = shell.step<true>(dt);
            total.injected += b.injected;
            total.escaped += b.escaped;
            total.killingLoss += b.killingLoss;
            total.local.parallel += b.local.parallel;
            total.local.dominance += b.local.dominance;
            total.local.nullField += b.local.nullField;
            total.local.caps += b.local.caps;
            total.local.nulls += b.local.nulls;
        }
        if (dump) {
            continue;
        }
        auto const inside = shell.flux(0), outside = shell.flux(grid.radial - 1);
        auto const d = shell.diagnostics();
        if (sample == 0) {
            initial = d.killingEnergy;
        }
        double const residual =
            d.killingEnergy - initial - total.injected + total.escaped + total.killingLoss;
        auto const &local = total.local;
        std::cout << shell.time() << ',' << omega * shell.time() << ',' << d.killingEnergy << ','
                  << inside.power << ',' << inside.torque << ',' << outside.power << ','
                  << outside.torque << ',' << total.injected << ',' << total.escaped << ','
                  << local.parallel << ',' << local.dominance << ',' << local.nullField << ','
                  << total.killingLoss << ',' << residual << ',' << local.caps << ',' << local.nulls
                  << ',' << d.maxDivB << ',' << d.maxEB << ',' << d.minInvariant << ','
                  << d.maxDrift2 << ',' << d.nulls << '\n';
    }
    if (dump) {
        writeFields(shell);
    }
}

}    // namespace

int main(int argc, char **argv) {
    try {
        run(argc, argv);
    } catch (std::exception const &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
