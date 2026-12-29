#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

#include "binary_inspiral.hpp"

namespace {
using namespace fo_ccz4;
using namespace fo_ccz4::inspiral;

void check(bool result, char const* message) {
    if (!result)
        throw std::runtime_error(message);
}

void inspect(Frame const& f, void* context) {
    auto& count = *static_cast<int*>(context);
    ++count;
    auto const& d = f.diagnostics;
    check(f.fields.size() == std::size_t(2 * f.n * f.n * f.n), "quarter grid");
    check(d.minPhi > 0 && d.minLapse > 0 && std::isfinite(d.hamiltonian + d.momentum + d.reduction),
        "bad evolution");
    if (d.step != 0)
        return;
    check(d.sweeps > 0 && d.residual < 1e-8 && d.adm > 1. && d.adm < 1.04, "elliptic solve");
    check(d.x == 1.17 && d.y == 0 && d.turns == 0 && d.maxTheta == 0, "initial state");
    auto x = [&](int i) {
        return (i + .5) * f.h + (f.edge - f.n * f.h) * std::pow((i + .5) / f.n, 9);
    };
    auto field = [&](int i, int j, int k) -> State const& {
        return f.fields[(k * f.n + j) * (2 * f.n) + i + f.n];
    };
    // Check the tensor formula at both signs of x, independently of the
    // expanded six expressions in the elliptic solve. Check the nonlinear
    // finite-volume Hamiltonian equation with u recovered from W.
    auto correction = [&](int i, int j, int k) {
        double psi = std::exp(-.5 * field(i, j, k)[logPhi]);
        for (double s : {-1., 1.})
            psi -= .5 * .453 / std::hypot(x(i) - s * 1.17, x(j), x(k));
        return psi - 1;
    };
    for (int i : {-6, 5}) {
        int const j = 2, k = 3;
        auto const& u = field(i, j, k);
        check(u[logAlpha] == u[logPhi] && u[K] == 0 && u[beta + 1] == 0, "initial ADM fields");
        double const psi = std::exp(-.5 * u[logPhi]);
        double norm = 0;
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) {
                double value = 0;
                for (double s : {-1., 1.}) {
                    std::array<double, 3> normal{x(i) - s * 1.17, x(j), x(k)};
                    double const r = std::hypot(normal[0], normal[1], normal[2]);
                    for (auto& v : normal)
                        v /= r;
                    std::array<double, 3> const mom{0, s * .333, 0};
                    value += 1.5 / (r * r) *
                        (mom[a] * normal[b] + mom[b] * normal[a] -
                            ((a == b) - normal[a] * normal[b]) * mom[1] * normal[1]);
                }
                norm += value * value;
                check(
                    std::abs(value - std::pow(psi, 6) * u[at(a, b)]) < 1.e-12, "Bowen-York boost");
            }
        double const c = correction(i, j, k);
        check(c > 0, "missing puncture correction");
        double residual = norm / (8 * std::pow(psi, 7));
        for (int axis = 0; axis < 3; ++axis) {
            int const l = axis == 0 ? i : axis == 1 ? j : k;
            double const dl = x(l) - x(l - 1), dr = x(l + 1) - x(l);
            auto shift = [&](int q) {
                return correction(i + q * (axis == 0), j + q * (axis == 1), k + q * (axis == 2));
            };
            residual += 2 * ((shift(1) - c) / dr - (c - shift(-1)) / dl) / (dr + dl);
        }
        check(std::abs(residual) < 1.e-8, "Hamiltonian correction residual");
    }
    std::ostringstream out;
    writeSnapshot(out, f);
    auto const str = out.str();
    double meta[7];
    check(str.size() == sizeof meta + 15 * sizeof(float) * f.fields.size(), "snapshot extent");
    std::memcpy(meta, str.data(), sizeof meta);
    check(meta[0] == f.n && meta[1] == -f.n && meta[2] == f.h && meta[3] == f.edge &&
            meta[4] == 0 && meta[5] == 1.17 && meta[6] == 0,
        "snapshot geometry");
}
}    // namespace

int main() try {
    Run r;
    check(r.n == 64 && r.interval == 32 && r.endTime == 23.52, "default QC-0 run");
    r.n = 16;
    r.endTime = .245;
    r.interval = 1;
    std::ostringstream history, control;
    int count = 0;
    r.observe = inspect;
    r.context = &count;
    r.history = &history;
    auto const evolved = evolve(r);
    check(count == 5 && evolved.step == 4 && evolved.t == r.endTime, "SSPRK output cadence");
    check(evolved.y > 0 && evolved.turns > 0 && evolved.reduction > 0,
        "independent FO evolution and track");
    r.observe = nullptr;
    r.history = &control;
    evolve(r);
    check(control.str() == history.str(), "observer changed trajectory");
    r.history = nullptr;
    auto const quiet = evolve(r);
    check(quiet.t == evolved.t && quiet.turns == evolved.turns &&
            quiet.hamiltonian == evolved.hamiltonian && quiet.momentum == evolved.momentum &&
            quiet.reduction == evolved.reduction, "output-free orbital diagnostics");
    r.endTime = 0;
    r.n = 24;
    auto const medium = evolve(r);
    r.n = 32;
    auto const fine = evolve(r);
    check(fine.hamiltonian < medium.hamiltonian && fine.momentum < medium.momentum,
        "initial constraints");
    for (double p : {-1., 0., std::numeric_limits<double>::quiet_NaN()}) {
        r.momentum = p;
        try {
            evolve(r);
            throw std::runtime_error("invalid momentum accepted");
        } catch (std::invalid_argument const&) {
        }
    }
    std::cout << "Bowen-York initial data, orbital track, snapshots and refinement passed\n";
} catch (std::exception const& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
