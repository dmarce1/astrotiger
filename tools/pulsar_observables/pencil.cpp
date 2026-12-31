// Deterministic angular quadrature and optical-depth strata, not a source model.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <random>

#include "physical_constants.hpp"
#include "kinetic_magnetic_pairs.hpp"
#include "packets.hpp"

int main(int argc, char **argv) try {
    using namespace pulsar::observer;
    using namespace radiation::magnetic;
    require(argc == 4, "Usage: pencil obliquity_deg mu_samples azimuth_samples");
    double const alpha = number(argv[1]) * tau / 360;
    int const nmu = number<int>(argv[2]), nphi = number<int>(argv[3]);
    require(alpha >= 0 && alpha <= .5 * tau && nmu > 0 && nphi > 0, "Invalid source parameters");
    Vec const moment{std::sin(alpha), 0, std::cos(alpha)};
    constexpr double rest = PhysicalConstants::electronRestEnergy<double>(), h = PhysicalConstants::planck<double>();
    constexpr double period = .01, radius = 1.2e6;
    // Across the slab, keep B in the plane of n and the magnetic axis.
    Segment slab{1 / lightSpeed, .165 * criticalGauss, 0, .1, .1, 1};
    slab.seconds *= std::log(2.) / opticalDepth(21, Mode::parallel, slab);
    std::mt19937_64 rng(435);
    auto const uniform = [&] { return std::generate_canonical<double, 53>(rng); };
    std::cout << std::setprecision(17) << header << '\n';
    double injected = 0, daughters = 0, escaped = 0;
    for (int i = 0; i < nmu; ++i) {
        double const mu = (2. * i + 1) / nmu - 1;
        double const rho = std::sqrt(1 - mu * mu);
        for (int j = 0; j < nphi; ++j) {
            double const phi = tau * (j + .5) / nphi;
            Vec const n{rho * std::cos(phi), rho * std::sin(phi), mu};
            double const cosTheta = dot(moment, n);
            Vec const transverse = moment - n * cosTheta;
            double const norm = std::sqrt(dot(transverse, transverse));
            Vec const axis = norm > 1.e-10 ? transverse * (1 / norm) : Vec{std::sin(phi), -std::cos(phi), 0};
            double const weight = (.6 + 1.2 * cosTheta * cosTheta) / (2. * nmu * nphi);
            for (int epsilon : {10, 18, 21}) {
                auto const mode = epsilon == 18 ? Mode::perpendicular : Mode::parallel;
                for (double u : {.25, .75}) {
                    Ray ray(epsilon, mode, weight, -std::log(u));
                    injected += weight * epsilon * rest;
                    if (ray.advance(slab, uniform, [&](Pair const &pair) {
                            daughters += pair.weight * rest * (pair.electron.gamma() + pair.positron.gamma());
                        })) {
                        continue;
                    }
                    double const energy = ray.weight() * epsilon * rest;
                    escaped += energy;
                    Vec const r = n * (radius + ray.distanceCm());
                    double const t = ray.elapsedSeconds();
                    std::cout << "gamma_v1,local_static," << t << ',' << wrap(t / period) << ','
                              << r.x << ',' << r.y << ',' << r.z << ',' << n.x << ',' << n.y << ',' << n.z
                              << ',' << axis.x << ',' << axis.y << ',' << axis.z << ',' << epsilon * rest / h
                              << ",0," << energy << ',' << (epsilon == 18 ? -energy : energy)
                              << ",0,0,packet_energy,escaped,prescribed_slab_" << argv[1] << "deg\n";
                }
            }
        }
    }
    std::cout.flush();
    require(std::cout.good(), "Packet output failed");
    std::cerr << std::setprecision(17)
              << "injected_erg,daughters_erg,escaped_erg,residual_erg,slab_cm\n"
              << injected << ',' << daughters << ',' << escaped << ',' << injected - daughters - escaped
              << ',' << slab.seconds * lightSpeed << '\n';
    return 0;
} catch (std::exception const &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
