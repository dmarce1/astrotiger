// One serial evolution per process. Read the memory high-water marks before
// allocating anything for post-processing.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <numbers>
#include <stdexcept>
#include <string>
#include <string_view>

#include <sys/resource.h>

#include "hydro_problems.hpp"
#include "indicators.hpp"
#include "sod_shock_tube.hpp"

void startMeter();
std::ptrdiff_t peakBytes();

namespace study {

constexpr int width = 24;
constexpr int levels = 2;
constexpr int finest = width << levels;

double pulse(double x, double y, double t) {
    // Two periodic entropy peaks with different widths and amplitudes.
    auto const bump = [&](double a, double b, double k) {
        return std::exp(-k * (square(std::sin(std::numbers::pi * (x - t - a))) +
                              square(std::sin(std::numbers::pi * (y - .5 * t - b)))));
    };
    return 1 + .8 * bump(.37, .41, 14) + .2 * bump(.72, .67, 6);
}

double value(Modes const &u, double x, double y) {
    return u[0] + u[1] * y + u[2] * x + u[3] * (.5 * (3 * y * y - 1)) +
           u[4] * x * y + u[5] * (.5 * (3 * x * x - 1));
}

// Use common physical midpoint samples, including coarse cells, so all
// runs are scored on the same measure. The Sod contact and shock need
// especially fine sampling in the normal direction.
double error(Mesh const &mesh, bool sod, double time, int scale) {
    SodSolver const exact(1, 0, 1, .125, 0, .1, Mesh::State::kGamma);
    int const nx = scale * finest * (sod ? 64 : 4);
    int const ny = scale * finest * (sod ? 2 : 4);
    long double sum = 0;
    size_t count = 0;
    for (int p = 0; p < int(mesh.size()); ++p) {
        auto const &[level, box] = mesh.region(p);
        int const ax = nx / (width << level), ay = ny / (width << level);
        forEach(box, [&](Point z) {
            auto const u = read(mesh, {p, int(box.flatten(z))}, 2);
            count += ax * ay;
            double local = 0;
            for (int i = 0; i < ax; ++i) {
                double const x = (z[0] * ax + i + .5) / nx;
                double const rho = sod ? std::get<0>(exact(std::min(x, 1 - x) - .25, time)) : 0;
                double const xi = (2. * i + 1) / ax - 1;
                for (int j = 0; j < ay; ++j) {
                    double const y = (z[1] * ay + j + .5) / ny;
                    double const ref = sod ? rho : pulse(x, y, time);
                    local += std::abs(value(u, xi, (2. * j + 1) / ay - 1) - ref);
                }
            }
            sum += local;
        });
    }
    if (count != size_t(nx) * ny || !std::isfinite(sum))
        throw std::runtime_error("invalid comparison mesh or density");
    return double(sum / count);
}

void checks() {
    auto const close = [](double a, double b) {
        if (!(std::abs(a - b) < 1.e-12)) throw std::runtime_error("indicator control failed");
    };
    Modes const u{3., 1., 2., .5, .75, 1.25};
    double energy = 0, q = 0, sx = 0, sy = 0;
    constexpr double z = .774596669241483377;
    constexpr double abscissa[]{-z, 0, z}, weight[]{5./9, 8./9, 5./9};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            double const x = abscissa[i], y = abscissa[j], w = weight[i] * weight[j];
            auto const v = value(u, x, y);
            energy += w * square(v);
            q += w * square(v - 3 - y - 2*x);
            sx += w * (2 * square(2 + .75*y + 3.75*x) + 8 * square(3.75));
            sy += w * (2 * square(1 + .75*x + 1.5*y) + 8 * square(1.5));
        }
    }
    close(persson(u), std::sqrt(q / energy));
    close(guillet(u), std::max(sx, sy));
    for (int axis : {0, 1})
        for (int side : {-1, 1})
            for (int half : {0, 1}) {
                auto const t = amr::prolong<1, 3>(trace(u, axis, side), half);
                for (double s : abscissa) {
                    double const r = .5 * (s + 2 * half - 1);
                    close(t[0] + s * t[1] + t[2] * (1.5*s*s - .5),
                          axis ? value(u, r, side) : value(u, side, r));
                }
            }
    close(jumpSquared({1, 0, 0}, {3, 0, 0}), 1);
    for (auto name : {"jump", "guillet", "persson", "combined"}) {
        Mesh uniform(8, 1);
        uniform.initialize([](auto const &) { return problems::hydroState(1, .5, .25, 1); });
        if (adapt(uniform, name, .01)) throw std::runtime_error("constant field refined");
        Mesh discontinuity(16, 1);
        discontinuity.initialize(initSodShockTube<double, 2>);
        bool const first = adapt(discontinuity, name, .08);
        bool const expected = std::string_view(name) == "jump" || std::string_view(name) == "combined";
        if (first != expected) throw std::runtime_error("incorrect aligned jump decision");
    }
}

void run(char const *name, char const *method, char const *threshold, int scale) {
    bool const sod = std::string_view(name) == "sod";
    if (!sod && std::string_view(name) != "pulse") throw std::invalid_argument("unknown test");
    double const limit = std::stod(threshold);
    if (!(limit > 0 && std::isfinite(limit)) || scale < 1 || scale > 4)
        throw std::invalid_argument("invalid threshold or quadrature scale");
    double const end = sod ? .03 : .04;
    startMeter();
    Mesh mesh(width, levels, amr::LayoutMode::patch, 2);
    if (sod) mesh.initialize(initSodShockTube<double, 2>);
    else mesh.initialize([](auto const &x) { return problems::hydroState(pulse(x[0], x[1], 0), 1, .5, 1); });
    auto const initial = mesh.totals();
    size_t cells = mesh.cells();
    int changes = 0, steps = 0;
    auto const regrid = [&] {
        bool const changed = adapt(mesh, method, limit);
        changes += changed;
        cells = std::max(cells, mesh.cells());
        return changed;
    };
    for (int l = 0; l < levels && regrid(); ++l) {}
    size_t const startCells = mesh.cells();
    for (double time = 0; time < end;) {
        double const dt = mesh.advance(time, end);
        time = Mesh::Grid::stepEndTime(time, dt, end);
        if (!(dt > 0) || time > end || ++steps > 10000) throw std::runtime_error("bad timestep");
        if (steps % 4 == 0) regrid();
    }
    auto const peak = peakBytes();
    rusage usage{};
    if (getrusage(RUSAGE_SELF, &usage) || peak < std::ptrdiff_t(1200 * cells))
        throw std::runtime_error("invalid memory accounting");
    auto const final = mesh.totals();
    double drift = 0;
    for (int f = 0; f < 4; ++f) {
        if (!std::isfinite(final[f])) throw std::runtime_error("nonfinite total");
        drift = std::max(drift, std::abs(final[f] - initial[f]));
    }
    if (drift > 1.e-10) throw std::runtime_error("conservation check failed");
    std::printf("%s,%s,%s,%td,%ld,%.17g,%zu,%d,%zu,%zu,%d,%.10g,%.4g,%d\n",
        name, method, threshold, peak, usage.ru_maxrss, error(mesh, sod, end, scale),
        cells, steps, startCells, mesh.cells(), changes, drift, end, scale);
}
} // namespace study

int main(int argc, char **argv) try {
    globalOptions.amr.parallel = false;
    if (argc == 1) study::checks();
    else if (argc == 4 || argc == 5)
        study::run(argv[1], argv[2], argv[3], argc == 5 ? std::stoi(argv[4]) : 1);
    else throw std::invalid_argument("usage: amr_criteria [case method threshold [scale]]");
    return 0;
} catch (std::exception const &e) {
    std::fprintf(stderr, "%s\n", e.what());
    return 1;
}
