// Independent shock-tube construction for the benchmark's carbon EOS.
// See Chen et al. (2019), section 2. Integrate in density on the left,
// then enforce the shock energy jump at the matching velocity and pressure.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string_view>
#include <stdexcept>

#include "helmholtz_state.hpp"

namespace {

constexpr double rhoR = 0.125, pR = 0.1;
struct Fan {
    double rho, e, u;
    auto gas() const {
        auto const q = stellar_eos::fromEnergy(rho, e);
        if (!(q.sound > 0 && q.pressure > 0)) {
            throw std::runtime_error("Unphysical rarefaction");
        }
        return q;
    }
    Fan operator+(Fan const& b) const {
        return {rho + b.rho, e + b.e, u + b.u};
    }
    Fan operator*(double b) const {
        return {b * rho, b * e, b * u};
    }
    Fan derivative() const {
        auto const q = gas();
        return {1, q.pressure / (rho * rho), -q.sound / rho};
    }
    Fan rk(double h) const {
        auto const k1 = derivative();
        auto const k2 = (*this + k1 * (h / 2)).derivative();
        auto const k3 = (*this + k2 * (h / 2)).derivative();
        auto const k4 = (*this + k3 * h).derivative();
        return *this + (k1 + (k2 + k3) * 2 + k4) * (h / 6);
    }
    void row(double xi) const {
        auto const q = gas();
        std::printf("%.17g,%.17g,%.17g,%.17g,%.17g\n",
            xi, rho, rho * u, rho * (e + 0.5 * u * u), q.pressure);
    }
    void fanRow() const {
        row(u - gas().sound);
    }
    double shockDensity() const {
        return 1.0 / (1.0 / rhoR - u * u / (gas().pressure - pR));
    }
    double residual(double eR) const {
        auto const p = gas().pressure, r = shockDensity();
        auto const q = stellar_eos::fromPressure(r, p);
        if (!(r >= rhoR && q.pressure > 0)) {
            throw std::runtime_error("No post-shock state");
        }
        return q.energy - eR - 0.5 * (p + pR) * (1.0 / rhoR - 1.0 / r);
    }
};

}    // namespace

int main(int argc, char** argv) {
    if (argc == 2 && std::string_view(argv[1]) == "pressure") {
        double rho, momentum, energy;
        while (std::scanf("%lf%lf%lf", &rho, &momentum, &energy) == 3) {
            auto const q = stellar_eos::fromEnergy(
                rho, (energy - 0.5 * momentum * momentum / rho) / rho);
            if (!(q.pressure > 0)) {
                return 1;
            }
            std::printf("%.17g\n", q.pressure);
        }
        return 0;
    }
    int const resolution = argc == 2 ? std::atoi(argv[1]) : 4096;
    if (resolution < 16) {
        return 1;
    }
    double const h = -1.0 / resolution;
    Fan const right{rhoR, stellar_eos::fromPressure(rhoR, pR).energy, 0};
    Fan x{1, stellar_eos::fromPressure(1, 1).energy, 0};
    std::puts("xi,rho,mx,energy,pressure");
    x.row(-2);
    x.fanRow();
    for (;;) {
        auto const next = x.rk(h);
        if (next.residual(right.e) <= 0) {
            break;
        }
        x = next;
        x.fanRow();
    }
    double a = h, b = 0;
    for (int i = 0; i < 50; ++i) {
        double const mid = (a + b) * 0.5;
        (x.rk(mid).residual(right.e) > 0 ? b : a) = mid;
    }
    x = x.rk((a + b) * 0.5);
    x.fanRow();
    x.row(x.u);
    double const p = x.gas().pressure, r = x.shockDensity();
    Fan const post{r, stellar_eos::fromPressure(r, p).energy, x.u};
    double const s = (p - pR) / (rhoR * x.u);
    if (!(s < 2 && s > x.u && x.u > 0 && std::abs(x.residual(right.e)) < 1.e-10)) {
        throw std::runtime_error("Could not match non-interacting shock and rarefaction");
    }
    post.row(x.u);
    post.row(s);
    right.row(s);
    right.row(2);
    std::fprintf(stderr, "p=%.15g u=%.15g left=%.15g right=%.15g shock=%.15g residual=%.5g\n",
        p, x.u, x.rho, r, s, x.residual(right.e));
}
