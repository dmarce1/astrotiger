#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <string_view>
#include <vector>

#include "nodal_reciprocal.hpp"

// Infinite uniform interior, unit gravity spacing and 4 pi G = 1.
// A Q3 element spans two gravity samples per axis. Fold both phases
// through the actual transpose deposit and value/slope return rows.
namespace {
using Line = DgNodal<double, 1, 4, Quadrature::gaussLobatto>;
using Transfer = nodal::detail::HermiteTransfer;
using Complex = std::complex<double>;
using Vector = std::array<double, 3>;
using Trace = std::array<Complex, 4>;
constexpr int base = 32;
constexpr int samples = 480;

struct Mode {
    double symbol;
    Trace value{}, slope{};
};

struct Axis {
    Trace density;
    std::array<Mode, 2> mode;

    Axis(std::vector<Transfer> const &rows, double k) {
        for (int q = 0; q < 4; ++q)
            density[q] = std::polar(1., k * (1 + Line::nodes[q]));
        for (int alias = 0; alias < 2; ++alias) {
            auto &m = mode[alias];
            double const w = k + alias * std::numbers::pi;
            double const s = std::sin(w / 2);
            m.symbol = 4 * s * s * (1 + s * s / 3);
            for (auto const &b : rows) {
                Trace value{}, slope{};
                for (int i = 0; i < b.count; ++i) {
                    auto const z = std::polar(1., w * (b.first + i - base + .5));
                    for (int q = 0; q < 4; ++q) {
                        value[q] += z * b.value[q][i];
                        slope[q] += z * b.slope[q][i];
                    }
                }
                Complex source{};
                for (int q = 0; q < 4; ++q)
                    source += .5 * Line::weights[q] * density[q] * std::conj(value[q]);
                for (int q = 0; q < 4; ++q) {
                    m.value[q] += source * value[q];
                    m.slope[q] += source * slope[q];
                }
            }
        }
    }
};

struct Error {
    double peak = 0, sum = 0;

    void measure(std::vector<Transfer> const &rows, Vector const &unit, double k) {
        Axis const x(rows, unit[0] * k), y(rows, unit[1] * k), z(rows, unit[2] * k);
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                for (int l = 0; l < 4; ++l) {
                    std::array<Complex, 3> g{};
                    for (auto const &a : x.mode)
                        for (auto const &b : y.mode)
                            for (auto const &c : z.mode) {
                                // The independent tensor channel sum factors per axis.
                                double const f = k / (a.symbol + b.symbol + c.symbol);
                                g[0] += f * a.slope[i] * b.value[j] * c.value[l];
                                g[1] += f * a.value[i] * b.slope[j] * c.value[l];
                                g[2] += f * a.value[i] * b.value[j] * c.slope[l];
                            }
                    auto const exact = Complex(0, 1) * x.density[i] * y.density[j] * z.density[l];
                    double e2 = 0;
                    for (int r = 0; r < 3; ++r)
                        e2 += std::norm(g[r] - unit[r] * exact);
                    peak = std::max(peak, std::sqrt(e2));
                    sum += e2;
                }
    }
};

void report(int degree, char const *direction, Vector unit, bool sweep) {
    std::vector<Transfer> rows;
    rows.reserve(degree + 1);
    for (int j = 0; j <= degree; ++j)
        rows.emplace_back(64, base, 1., degree, j);
    double const length = std::hypot(unit[0], unit[1], unit[2]);
    for (double &u : unit)
        u /= length;
    Error band;
    std::array<double, 3> peaks{};
    for (int n = 1; n <= samples; ++n) {
        Error e;
        e.measure(rows, unit, n * std::numbers::pi / (2 * samples));
        if (sweep) {
            std::cout << degree << ',' << direction << ',' << double(n) / samples << ',' << e.peak
                      << ',' << std::sqrt(e.sum / 64) << '\n';
            continue;
        }
        band.peak = std::max(band.peak, e.peak);
        band.sum += e.sum;
        for (int m = 3; m <= 5; ++m)
            if (m * n == 2 * samples)
                peaks[m - 3] = e.peak;
    }
    if (sweep)
        return;
    std::cout << degree << ',' << direction << ',' << samples << ',' << band.peak << ','
              << std::sqrt(band.sum / (64 * samples));
    for (double peak : peaks)
        std::cout << ',' << peak;
    std::cout << '\n';
}
}    // namespace

int main(int argc, char **argv) {
    bool const sweep = argc == 2 && std::string_view(argv[1]) == "--sweep";
    if (argc != 1 && !sweep) {
        std::cerr << "Usage: " << argv[0] << " [--sweep]\n";
        return 1;
    }
    std::cout << std::setprecision(15);
    if (sweep)
        std::cout << "degree,direction,nyquist_fraction,peak,rms\n";
    else
        std::cout << "degree,direction,samples,peak,rms,peak_3,peak_4,peak_5\n";
    for (int degree : {1, 2, 3}) {
        report(degree, "100", {1, 0, 0}, sweep);
        report(degree, "110", {1, 1, 0}, sweep);
        report(degree, "111", {1, 1, 1}, sweep);
        report(degree, "123", {1, 2, 3}, sweep);
    }
}
