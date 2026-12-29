#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <exception>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

#include "binary_puncture.hpp"
#include "binary_puncture_snapshot.hpp"

namespace {

using namespace fo_ccz4;
using namespace fo_ccz4::binary;

void require(bool ok, char const *what) {
    if (!ok)
        throw std::runtime_error(what);
}

template <typename Exception, typename F>
void rejects(F f) {
    try {
        f();
    } catch (Exception const &) {
        return;
    }
    throw std::runtime_error("Expected invalid binary input to fail");
}

void checkData() {
    std::array<double, 3> const x{.32, -.21, .17};
    // Compare every field against the general ADM converter. Compute the
    // two terms independently in the physical metric.
    double const left = std::hypot(x[0] + .5, x[1], x[2]);
    double const right = std::hypot(x[0] - .5, x[1], x[2]);
    double const psi = 1 + .25 / left + .25 / right;
    AdmData adm;
    adm.lapse = 1 / (psi * psi);
    for (int d = 0; d < 3; ++d) {
        double const delta = d ? 0 : .5;
        double const g =
            -.25 * ((x[d] + delta) / std::pow(left, 3) + (x[d] - delta) / std::pow(right, 3));
        adm.dLapse[d] = -2 * g / std::pow(psi, 3);
        for (int j = 0; j < 3; ++j) {
            adm.spatial[metric(j, j)] = std::pow(psi, 4);
            adm.dSpatial[d][metric(j, j)] = 4 * std::pow(psi, 3) * g;
        }
    }
    auto const ref = fromAdm(adm), actual = initial(x);
    for (std::size_t i = 0; i < ref.size(); ++i) {
        require(std::abs(ref[i] - actual[i]) < 2.e-14, "Brill-Lindquist ADM conversion");
    }
    auto const p = gauge();
    p.validate();
    require(!p.harmonic && !p.frozenShift && p.advectShift && p.f == .75 && p.eta == 1,
        "live puncture gauge");
    require(std::abs(std::exp(initial({0, 0, 0})[logPhi]) - .25) < 1.e-15, "midpoint");
    for (double a : {-.5, .5})
        rejects<std::domain_error>([&] { initial({a, 0, 0}); });
    rejects<std::invalid_argument>([] { evolve({.width = 1}); });
    rejects<std::invalid_argument>(
        [] { evolve({.endTime = std::numeric_limits<double>::infinity()}); });
    rejects<std::invalid_argument>([] { evolve({.cfl = 0}); });
}

void sample(Frame const &frame, void *ctx) {
    auto &calls = *static_cast<int *>(ctx);
    auto const &d = frame.diagnostics;
    require(frame.axis.size() == 24 && frame.values.size() == 24 * 24, "frame size");
    require(frame.axis.front() > 0 && frame.axis.back() < frame.edge, "staggered mesh");
    if (!calls) {
        require(
            d.time == 0 && d.separation == 1 && d.momentum == 0 && d.maxK == 0, "time symmetry");
        require(frame.values[25] == initial({frame.axis[1], frame.axis[1], 0}), "physical frame");
        std::ostringstream octant;
        writeOctant(octant, frame);
        auto const bytes = octant.str();
        double h[7]{};
        require(bytes.size() > sizeof h, "octant");
        std::memcpy(h, bytes.data(), sizeof h);
        require(h[0] < 24 && h[0] > 12 && h[1] == 0 && h[2] == 3. / 24 && h[3] < 16 && h[4] == 0 &&
                h[5] == .5 && h[6] == 0,
            "octant header");
        auto const size = std::size_t(h[0]);
        require(
            bytes.size() == sizeof h + size * size * size * 15 * sizeof(float), "octant length");
        float cell[15]{};
        std::memcpy(cell, bytes.data() + sizeof h, sizeof cell);
        require(cell[0] == cell[14] && cell[1] == 0 && cell[2] == 1 && cell[5] == 1 &&
                cell[7] == 1 && std::abs(cell[0] - .25) < .01,
            "physical Cartesian snapshot");
    }
    ++calls;
}

void checkEvolution() {
    int calls = 0;
    std::ostringstream history;
    Run run{24, .4, 16, .32, 5, &history, sample, &calls};
    auto const a = evolve(run);
    require(calls >= 3 && history.str().starts_with("step,t,separation,"), "output");
    run.observe = nullptr;
    run.history = nullptr;
    run.interval = 0;
    auto const b = evolve(run);
    require(a.hamiltonian == b.hamiltonian && a.momentum == b.momentum &&
            a.reduction == b.reduction && a.separation == b.separation,
        "observer changed solution");
    require(a.maxK > 0 && a.time == .4 && a.minLapse > 0 && a.minPhi > 0, "evolution");
    run.width = 48;
    auto const c = evolve(run);
    require(c.hamiltonian < a.hamiltonian && c.momentum < a.momentum && c.reduction < a.reduction,
        "short-time constraint refinement");
}

}    // namespace

int main() try {
    checkData();
    checkEvolution();
    std::puts("FO-CCZ4 head-on checks passed");
    return 0;
} catch (std::exception const &e) {
    std::fprintf(stderr, "%s\n", e.what());
    return 1;
}
