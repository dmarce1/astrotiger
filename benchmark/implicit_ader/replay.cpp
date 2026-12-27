// Reproduce the growing P4, second-order mode found by the spectral scan.
// One cell with periodic neighbors is precisely theta=0. Use opposite signs
// at the two Gauss points so there is no constant background energy.
#include <array>
#include <cmath>
#include <cstdio>
#include <stdexcept>

#include "implicit_ader.hpp"
#include "pn.hpp"
#include "pn_dg.hpp"

namespace {

using Step = implicit_ader::Step<2, experiment::Moments<4>>;
using Cell = Step::Cell;

double norm(Cell const& state) {
    double sum = 0;
    for (int l = 0; l <= 4; ++l) {
        for (double x : state[l]) {
            sum += (2*l + 1)*x*x;
        }
    }
    return std::sqrt(.5*sum);
}

void check(double z, double scale) {
    double const dt = .2*scale;
    Step const step(dt, z*scale);
    radiation::PnDG<2> rk(4, 1, 1.);
    std::array<Cell, 1> u{};
    Cell v{};
    for (int q = 0; q < 2; ++q) {
        u[0][1][q] = rk.point(0, q)[1] = q ? -1. : 1.;
    }
    double const start = norm(u[0]);
    double ader128 = 0, imex128 = 0, before = 0;
    for (int s = 1; s <= 512; ++s) {
        step.advance(u);
        rk.scatter(dt, z/.2);
        if (s == 128 || s >= 511) {
            for (int q = 0; q < 2; ++q) {
                for (int l = 0; l <= 4; ++l) {
                    v[l][q] = rk.point(0, q)[l];
                }
            }
            if (s == 128) {
                ader128 = norm(u[0])/start;
                imex128 = norm(v)/start;
            } else if (s == 511) {
                before = norm(v);
            }
        }
    }
    std::printf("%.7g,%.7g,%.12g,%.12g,%.12g,%.12g,%.12g\n", z, scale,
        ader128, imex128, norm(u[0])/start, norm(v)/start, norm(v)/before);
    if (scale == 1 && z == 1000 &&
        !(norm(v)/start > 100 && norm(u[0])/start <= 1)) {
        throw std::runtime_error("Observed mode did not reproduce");
    }
}

}    // namespace

int main() {
    std::puts("nominal_z,step_scale,ader128,imex128,ader512,imex512,imex_last_factor");
    for (double const z : {10., 30., 100., 120., 150., 180., 200., 250., 300., 500.,
             1000., 10000., 1.e6}) {
        check(z, 1.);
    }
    for (double const factor : {.5, .9, .95, .97, .98, .99}) {
        check(1000, factor);
    }
}
