#include <algorithm>
#include <cmath>
#include <complex>
#include <iostream>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <string>

#include "coherent_radio.hpp"
#include "coherent_radio_detail.hpp"

namespace {
using namespace radiation::radio;

void check(bool good, char const *what) {
    if (!good) {
        throw std::runtime_error(what);
    }
}

// A finite taper spreads a perfectly monochromatic carrier into sidebands.
// Each sideband retains the carrier phase shift, not its own kz(l)-omega(l).
// Evaluate the expected aggregate residual by direct quadrature for both
// terms of the cosine, independently of FFTW.
double taperedError(int r, int rate, double carrier, double phase, double mu, double center) {
    double constexpr pi = std::numbers::pi;
    int const nt = detail::window * rate;
    double error = 0, power = 0;
    for (int l = 4; l <= 15; ++l) {
        double const omega = 2 * pi * l / detail::window;
        double const w = 2 * rate * std::sin(.5 * omega / rate);
        double const kx = 2 * r * std::sin(.5 * pi / r);
        double const z = std::sqrt(w * w - kx * kx);
        double const kz = 2 * r * std::asin(z / (2 * r));
        double const response = std::cos(.5 * omega / rate) * std::cos(.5 * kz / r);
        for (int s : {-1, 1}) {
            std::complex<double> amplitude{};
            for (int t = 0; t < nt; ++t) {
                double const edge = std::min(t + .5, nt - t - .5) / rate;
                double const taper = edge < 1 ? std::pow(std::sin(.5 * pi * edge), 2) : 1;
                amplitude += std::polar(taper, (omega - s * carrier) * t / rate);
            }
            double const weight =
                (z / w) * std::norm(amplitude) * std::pow(center / response + mu * w / z, 2);
            power += weight;
            error += weight * 4 * std::pow(std::sin(.5 * (s * phase - kz + omega)), 2);
        }
    }
    return std::sqrt(error / power);
}

void planeWaves() {
    using namespace detail;
    Case const p;
    int const nx = p.resolution * p.width;
    int const rate = p.resolution * p.subcycles;
    int const nt = window * rate;
    double const pi = std::numbers::pi;
    double const omega = 2 * pi * 9 / window;
    double const kx = 2 * pi * 2 / p.width;
    double const w = 2 * rate * std::sin(.5 * omega / rate);
    double const sx = 2 * p.resolution * std::sin(.5 * kx / p.resolution) / w;
    double const mu = std::sqrt(1 - sx * sx);
    double const kz = 2 * p.resolution * std::asin(.5 * mu * w / p.resolution);
    double const center = std::cos(.5 * omega / rate) * std::cos(.5 * kz / p.resolution);
    for (int order : {-2, 2}) {
        for (int direction : {-1, 1}) {
            Plane near(nx * nt), far(nx * nt);
            for (int t = 0; t < nt; ++t) {
                for (int i = 0; i < nx; ++i) {
                    double const phase = .5 * order * kx * i / p.resolution - omega * t / rate;
                    auto const k = t * nx + i;
                    near.ex[k] = direction * mu * std::cos(phase);
                    near.by[k] = center * std::cos(phase);
                    far.ex[k] = direction * mu * std::cos(phase + direction * kz - omega);
                    far.by[k] = center * std::cos(phase + direction * kz - omega);
                }
            }
            Result result{};
            analyze(p, near, far, result);
            auto const found = std::find_if(result.spectrum.begin(), result.spectrum.end(),
                [order](auto const &m) { return m.order == order && m.bin == 9; });
            check(found != result.spectrum.end(), "missing oblique wave");
            double const expected = .5 * mu * window * p.width * (25. / 36);
            check(
                std::abs(found->outward + found->inward - expected) < 1.e-11, "mode normalization");
            check((direction > 0 ? found->inward : found->outward) < 1.e-20, "wrong direction");
            check(
                std::abs(found->nx - .5 * order * sx) < 1.e-14 && std::abs(found->nz - mu) < 1.e-14,
                "direction");
            if (direction > 0) {
                double const predicted =
                    taperedError(p.resolution, rate, omega, kz - omega, mu, center);
                std::cout << "taper RMS " << result.phaseError << " predicted " << predicted
                          << std::endl;
                check(std::abs(result.phaseError - predicted) < 1.e-12, "phase advance with taper");
            }
        }
    }
    Plane near(nx * nt), far(nx * nt);
    for (int t = 0; t < nt; ++t) {
        for (int i = 0; i < nx; ++i) {
            far.ex[t * nx + i] = std::cos(2 * pi * (14. * i / nx - 3. * t / nt));
        }
    }
    Result filtered{};
    analyze(p, near, far, filtered);
    check(filtered.rejected > 1 && filtered.outward < 1.e-20, "evanescent filtering");
}

void gap() {
    for (int r : {8, 16, 32}) {
        Case const p{.front = Front::uniform, .resolution = r, .width = 2, .layer = 0};
        auto const uniform = run(p);
        auto const line = tubeReference(p);
        auto const &reference = line.voltage;
        std::cout << "tube splits " << line.bisections << " transported drop "
                  << line.transportedDrop << std::endl;
        check(std::abs(reference.front() - reference.back() - line.transportedDrop) < 1.e-12,
            "signed transport inconsistent with voltage");
        double error = 0;
        for (std::size_t n = 0; n < reference.size(); ++n) {
            error =
                std::max(error, std::abs(reference[n] - uniform.voltage[n + r * p.subcycles / 4]));
        }
        std::cout << "uniform " << r << " tube voltage Linf " << error << " gauss " << uniform.gauss
                  << " energy " << (uniform.fields + uniform.kinetic) / uniform.initial - 1
                  << std::endl;
        check(uniform.farFlux == 0 && uniform.outward == 0 && uniform.transverse == 0,
            "uniform screening produced radiation");
        check(*std::min_element(reference.begin(), reference.end()) < -.1, "no field reversal");
        if (r == 32) {
            check(error < .025, "gap voltage disagrees");
        }
    }
}

void patch() {
    Case const p;
    auto const r = run(p);
    auto const wider = run({.padding = 4});
    auto const vacuum = run({.layer = 0});
    auto const empty = run({.front = Front::empty});
    auto const noise = run({.front = Front::noise});
    auto const scrambled = run({.front = Front::scrambled});
    for (auto const *result : {&r, &wider, &vacuum, &empty, &noise, &scrambled}) {
        check(result->gauss < 1.e-9 && std::abs(result->netCharge) < 1.e-10, "charge");
        check(std::abs(result->kinetic + result->fields - result->initial) < .03 * result->initial,
            "energy");
    }
    check(empty.outward == 0 && empty.kinetic == 0, "static field radiated");
    check(std::abs(wider.outward - r.outward) < 1.e-9 * r.initial, "periodic image");
    check(r.farFlux > 0 && r.nearFlux > 0 && r.outward > 10 * r.inward, "outgoing flux");
    check(std::abs(r.outward - vacuum.outward) > 1.e-7 * r.initial, "inactive layer");
    check(r.fundamental > noise.fundamental && r.fundamental > scrambled.fundamental,
        "no ordered excess in injected mode");
    std::ostringstream stream;
    writePackets(stream, p, r);
    std::string const csv = stream.str();
    check(csv.find("radio_v1,local_static,") != std::string::npos &&
            csv.find("patch_energy,control,local_patch_") != std::string::npos &&
            csv.find("verified") == std::string::npos,
        "incorrect escape label");
    double sum = 0;
    std::istringstream packets(csv);
    std::string line;
    std::getline(packets, line);
    while (std::getline(packets, line)) {
        std::istringstream fields(line);
        std::string item;
        double intensity = 0;
        for (int j = 0; j < 22; ++j) {
            check(bool(std::getline(fields, item, ',')), "missing field");
            if (j == 15) {
                intensity = std::stod(item);
                sum += intensity;
            }
            if (j == 16)
                check(std::stod(item) == intensity, "linear polarization");
            if (j == 17 || j == 18)
                check(std::stod(item) == 0, "spurious polarization");
        }
    }
    double const expected = r.outward * detail::field * detail::field *
        std::pow(detail::height, 3) / (4 * std::numbers::pi);
    check(std::abs(sum - expected) < 1.e-12 * expected, "packet normalization");
    bool caught = false;
    try {
        run({.subcycles = 1});
    } catch (std::invalid_argument const &) {
        caught = true;
    }
    check(caught, "accepted unstable CFL");
}
}    // namespace

int main() {
    planeWaves();
    gap();
    patch();
}
