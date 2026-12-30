// One prepared conversion in a screened, static volume. This control
// deliberately stops tracing photons before the current generates E.
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <utility>
#include <vector>

#include "gap_feedback_volume.hpp"
#include "kinetic_magnetic_pairs.hpp"

namespace {

using namespace ffe;
using namespace ffe::gr;
using namespace ffe::gr::gap;
namespace magnetic = radiation::magnetic;

void require(bool ok, char const *what) {
    if (!ok) {
        throw std::runtime_error(what);
    }
}

double pulse(double strength, int polarity, unsigned substeps) {
    auto const m = Magnetosphere(Mesh({9, 12, 8, 12}, [](double) { return 4.; },
        [](double, double) { return Metric{}; }), 0, MichelWind{double(polarity)});
    auto const f = m.fields(1, 0, 0);
    auto const &g = m.mesh().point(1, 0);
    auto const units = Units{1., strength * magnetic::criticalGauss / std::abs(f.b.x)};
    Site const site(m, {1, 0, 0}, units, 0, 1.e7);
    auto const &d = site.initial;
    double const weight = 1.e10 * d.area * d.length;
    constexpr double epsilon = 2.05;
    magnetic::Ray ray(epsilon, magnetic::Mode::parallel, weight, 1.);
    std::vector<kinetic::Particle> daughters;
    // Exactly perpendicular incidence. The ray remains at mid-link.
    magnetic::Segment const path{.1 / kinetic::c, std::abs(d.magnetic),
        std::sqrt(dot(f.e, f.e)) * units.fieldGauss, 1, 1, 1};
    bool const converted = ray.advance(path, [] { return .125; }, [&](magnetic::Pair const &pair) {
        auto const add = [&](magnetic::Lepton const &l, kinetic::Sign sign) {
            daughters.push_back({.5 * d.length, {polarity * l.parallel, l.perpendicular},
                pair.weight, sign});
        };
        add(pair.electron, kinetic::Sign::electron);
        add(pair.positron, kinetic::Sign::positron);
    });
    require(converted == (strength > .1), "Magnetic conversion control");
    Patches<> patches(m);
    patches.add(site, Tube(site, 1, substeps, std::move(daughters)));
    double const energy = weight * epsilon * kinetic::rest;
    auto const &t = patches[0].backend.state();
    require(std::abs(t.inventory().energy + ray.weight() * epsilon * kinetic::rest - energy) <
            2.e-14 * energy, "Count incident photon once");
    auto const step = [&]<int Stage>(Fields u) {
        patches.beginStage(m);
        return patches.update<Stage, true>(g, f, u, {}, {}, 0, .05);
    };
    auto const a = step.template operator()<1>(f);
    auto const b = step.template operator()<2>(a);
    auto const end = step.template operator()<3>(b);
    auto const &r = patches[0].result;
    require(r.charge == 0 && (converted ? std::abs(r.current) > 0 : r.current == 0), "Pair current");
    require(std::abs(r.storage + r.fieldChange) < 1.e-12 * energy, "Particle-field closure");
    require(std::abs(end.e.x * units.fieldGauss * d.length - r.voltage) < 1.e-10,
        "Pair feedback to Maxwell");
    if (converted) {
        magnetic::Ray second(epsilon, magnetic::Mode::parallel, 1, 1.);
        auto mixed = path;
        mixed.electricStatvoltPerCm = std::abs(end.e.x) * units.fieldGauss;
        bool rejected = false;
        try {
            (void)second.advance(mixed, [] { return .125; }, [](magnetic::Pair const &) {});
        } catch (std::domain_error const &) {
            rejected = true;
        }
        require(rejected && second.weight() == 1, "Mixed field conversion must fail closed");
    }
    std::cout << "B/Bq=" << strength << " polarity=" << polarity << " substeps=" << substeps
              << " pairs=" << (converted ? weight : 0.) << " current=" << r.current
              << " voltage=" << r.voltage << '\n';
    return r.voltage;
}

}    // namespace

int main() {
    require(pulse(.02, 1, 4) == 0, "Weak pulse");
    for (unsigned n : {1, 2, 4, 8}) {
        double const north = pulse(.165, 1, n), south = pulse(.165, -1, n);
        require(north != 0 && std::abs(north + south) < 1.e-10, "Opposite polarities");
    }
}
