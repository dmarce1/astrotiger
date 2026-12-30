#include <algorithm>
#include <charconv>
#include <cmath>
#include <exception>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string_view>

#include "ffe_magnetosphere.hpp"

namespace {

template <class T>
T number(std::string_view value) {
    T result;
    auto const end = value.data() + value.size();
    auto const parsed = std::from_chars(value.data(), end, result);
    if (parsed.ec != std::errc{} || parsed.ptr != end || !std::isfinite(result)) {
        throw std::invalid_argument("Expected a finite numeric argument");
    }
    return result;
}

void run(int argc, char **argv) {
    bool const dump = argc > 1 && std::string_view(argv[argc - 1]) == "--fields";
    argc -= dump;
    std::string_view const model = argc > 1 ? argv[1] : "monopole";
    if ((model != "monopole" && model != "dipole") || (argc > 2 && argc != 10)) {
        throw std::invalid_argument("Usage: ffe_pulsar [monopole|dipole [Nr Ntheta Rout end_time "
                                    "Omega ramp_time Rstar Bpole]] [--fields]");
    }
    int const nr = argc == 10 ? number<int>(argv[2]) : 129;
    int const nt = argc == 10 ? number<int>(argv[3]) : 32;
    double const outer = argc == 10 ? number<double>(argv[4]) : 5;
    double const end = argc == 10 ? number<double>(argv[5]) : 6;
    ffe::Star star;
    star.topology = model == "dipole" ? ffe::Topology::dipole : ffe::Topology::monopole;
    if (argc == 10) {
        star.omega = number<double>(argv[6]);
        star.rampTime = number<double>(argv[7]);
        star.radius = number<double>(argv[8]);
        star.polarField = number<double>(argv[9]);
    }
    if (!(end > 0)) {
        throw std::invalid_argument("End time must be positive");
    }
    ffe::Magnetosphere grid(star, outer, nr, nt);
    double injected = 0, escaped = 0, parallel = 0, dominance = 0, nullField = 0;
    std::size_t caps = 0, nulls = 0;
    std::cout << std::setprecision(16);
    if (dump) {
        for (int sample = 1; sample <= 20; ++sample) {
            double const t = end * (sample / 20.);
            while (grid.time() < t) {
                grid.step(std::min(t - grid.time(), grid.maxStep()));
            }
        }
        std::cout << "time,r,theta,Er,Etheta,Ephi,Br,Btheta,Bphi\n";
        for (int i = 0; i < nr; ++i) {
            for (int j = 0; j < nt; ++j) {
                auto const f = grid.fields(i, j);
                std::cout << grid.time() << ',' << grid.radius(i) << ',' << grid.theta(j) << ','
                          << f.e.x << ',' << f.e.y << ',' << f.e.z << ',' << f.b.x << ',' << f.b.y
                          << ',' << f.b.z << '\n';
            }
        }
        return;
    }
    auto const initial = grid.diagnostics();
    std::cout << "time,energy,power_star,torque_star,power_outer,torque_outer";
    if (model == "monopole") {
        std::cout << ",michel_outer";
    }
    std::cout << ",injected,escaped,parallel_loss,dominance_loss,null_loss,caps,null_stages,"
                 "residual,max_divB,max_abs_EB_over_B2,min_B2_minus_E2,max_drift2,null_nodes\n";
    for (int sample = 0; sample <= 20; ++sample) {
        double const t = end * (sample / 20.);
        while (grid.time() < t) {
            auto const step = grid.step<true>(std::min(t - grid.time(), grid.maxStep()));
            injected += step.injected;
            escaped += step.escaped;
            parallel += step.losses.parallel;
            dominance += step.losses.dominance;
            nullField += step.losses.nullField;
            caps += step.losses.caps;
            nulls += step.losses.nulls;
        }
        auto const surface = grid.flux(0), out = grid.flux(nr - 1);
        auto const d = grid.diagnostics();
        double const residual =
            d.energy - initial.energy - injected + escaped + parallel + dominance + nullField;
        std::cout << grid.time() << ',' << d.energy << ',' << surface.power << ',' << surface.torque
                  << ',' << out.power << ',' << out.torque;
        if (model == "monopole") {
            double const a = star.rotation(t - (outer - star.radius)) * star.polarField *
                star.radius * star.radius;
            std::cout << ',' << 8 * std::numbers::pi / 3 * a * a;
        }
        std::cout << ',' << injected << ',' << escaped << ',' << parallel << ',' << dominance << ','
                  << nullField << ',' << caps << ',' << nulls << ',' << residual << ',' << d.maxDivB
                  << ',' << d.maxEB << ',' << d.minInvariant << ',' << d.maxDrift2 << ',' << d.nulls
                  << '\n';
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
