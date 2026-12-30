// Isolated CPU reference. The shock advances with DG. The separate
// homologous fixture prescribes cell means at known physical epochs.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <memory>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <helmholtz/eos.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_gravity.hpp"
#include "amr_io.hpp"
#include "detonation_amr.hpp"
#include "expanding_ejecta.hpp"
#include "helmholtz_state.hpp"
#include "nuclear_hydro.hpp"

namespace {

namespace fs = std::filesystem;
using namespace supernova;
using namespace supernova::ejecta;
using Mesh = amr::HydroImpl<amr::Hydro::RK, 3, HelmholtzState>;
using Field = amr::PeriodicGravity<Mesh>;
constexpr Units base{1.e6, 1.e8, 40.};

void require(bool ok, char const *what) {
    if (!ok) throw std::runtime_error(what);
}

void rejects(auto const &test) {
    try {
        test();
    } catch (std::exception const &) {
        return;
    }
    throw std::runtime_error("Invalid ejecta input accepted");
}

void configure(Domain domain) {
    globalOptions = {};
    auto &o = globalOptions;
    o.hydro.eos = "helmholtz";
    o.hydro.densityUnit = base.density;
    o.hydro.velocityUnit = base.velocity;
    o.gravity.isolated = o.gravity.selfGravity = o.burn.hydro = true;
    o.burn.timeUnit = domain.units().seconds;
    o.amr.levels = domain.growth;
    o.amr.subcycle = true;
    o.burn.fuel = "{{0.5,C-12},{0.5,O-16}}";
    nuclear::prepareHydro(o);
}

Atmosphere material(double rho, double t, bool exterior = false) {
    auto const &o = getOptions();
    Atmosphere result{rho, 0., {}};
    if (exterior) {
        auto const he = nuclear::fuel(chemistry::Composition::parse("He-4"));
        for (std::size_t i = 0; i < he.size(); ++i)
            result.partial[o.burn.slot[i]] = rho * he[i];
    } else {
        for (std::size_t i = 0; i < result.partial.size(); ++i)
            result.partial[i] = rho * o.burn.initial[i];
    }
    auto const mix = o.hydro.composition.plasma(result.partial, 0);
    auto const gas = helmholtz::Eos{}.evaluate({t, rho * base.density, mix.abar, mix.zbar});
    result.energyDensity = rho * gas.total.energy.value / (base.velocity * base.velocity);
    return result;
}

std::unique_ptr<Mesh> makeMesh(int levels, bool fixed = false) {
    auto mesh = std::make_unique<Mesh>(8, levels, amr::LayoutMode::octree, 2);
    mesh->enableDiode();
    mesh->enableDetonation();
    if (fixed) {
        // Construct the control directly on the larger box.
        std::vector<std::vector<amr::PointD<3>>> tags(1);
        forEach(amr::Region<3>(1, 3), [&](auto b) {
            for (int &i : b) i *= 2;
            tags.front().push_back(b);
        });
        mesh->reset(amr::makeLayout<3>(8, std::move(tags), amr::LayoutMode::octree, 2,
            mesh->spatialIndex().topology()));
    }
    return mesh;
}

std::unique_ptr<Field> solve(Mesh &mesh, Domain domain) {
    return std::make_unique<Field>(mesh, 1., domain.gravity(), std::span<dark_matter::Particle>{},
        gravity::Method::multigrid, true);
}

void fill(Mesh &mesh, Domain domain, Atmosphere const &outside, double age = 0.) {
    auto const core = material(age ? .64 : .02, age ? 5.e6 : 2.e7);
    auto const flow = age ? material(1.e-5 * std::pow(.75 / age, 3), 6.e6 / age) :
        material(.004, 1.e7);
    if (!mesh.speciesCount()) mesh.allocateSpecies(nuclear::count);
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        auto const &[level, box] = mesh.region(p);
        double const dx = domain.units().length() / (8 * amr::refinementPower(level));
        auto &u = mesh.state(p);
        auto &x = mesh.speciesField(p);
        for (auto &f : u)
            for (auto &mode : f)
                std::ranges::fill(mode, 0.);
        std::ranges::fill(x.higher, 0.);
        forEach(box, [&](auto const &j) {
            auto const i = box.flatten(j);
            Vector r;
            double radius = 0.;
            for (int d = 0; d < 3; ++d) {
                r[d] = (j[d] + .5) * dx - .5 * domain.units().length();
                radius = std::max(radius, std::abs(r[d]));
            }
            // Fill cells intersecting the prescribed front. Through .70 s
            // the outermost layer of the original box is still ambient.
            bool const moving = radius > 5.e8 &&
                (age ? radius - .5 * dx <= age * 2.e9 : radius < 1.5e9);
            auto const &gas = moving ? flow : radius <= 5.e8 ? core : outside;
            double const v = moving ? std::copysign(age ? 20. : 2., r[0]) : 0.;
            u[0][0][i] = v * gas.density;
            u[3][0][i] = gas.density;
            u[4][0][i] = gas.energyDensity + .5 * gas.density * v * v;
            for (std::size_t k = 0; k < gas.partial.size(); ++k)
                x.density[k * x.cells + i] = gas.partial[k];
        });
    }
}

auto inventory(Mesh const &mesh, Domain domain) {
    nuclear::Fractions sums{};
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        auto const &[level, box] = mesh.region(p);
        auto const cells = std::size_t(box.volume());
        auto const x = mesh.species(p);
        double const width = mesh.baseWidth() * amr::refinementPower(level);
        double const weight = domain.mass() / (width * width * width);
        for (std::size_t k = 0; k < sums.size(); ++k)
            for (std::size_t i = 0; i < cells; ++i)
                sums[k] += weight * x[k * cells + i];
    }
    return sums;
}

void samePatch(Mesh const &a, std::size_t p, Mesh const &b, std::size_t q) {
    for (int f = 0; f < 5; ++f)
        for (std::size_t m = 0; m < a.state(p)[f].size(); ++m)
            require(std::ranges::equal(a.state(p)[f][m], b.state(q)[f][m]), "Gas mode mismatch");
    require(std::ranges::equal(a.species(p), b.species(q)) &&
            std::ranges::equal(a.speciesModes(p), b.speciesModes(q)), "Species mode mismatch");
}

void sameInterior(Mesh const &compact, Mesh const &large) {
    for (std::size_t p = 0; p < compact.size(); ++p) {
        auto const &[level, box] = compact.region(p);
        amr::PointD<3> j;
        for (int d = 0; d < 3; ++d) j[d] = box.lowerBound(d) + (4 << level);
        auto const q = large.spatialIndex().locate(large.layout(), level + 1, j);
        samePatch(compact, p, large, q);
    }
}

// A refined corner forces the AMR builder to add exterior collar blocks.
// Test nonzero higher modes independently of the shock limiter.
void refinedCorner() {
    configure({base});
    auto compact = makeMesh(1);
    std::vector<std::vector<amr::PointD<3>>> tags(1);
    tags[0].push_back({0, 0, 0});
    compact->reset(amr::makeLayout<3>(8, std::move(tags), amr::LayoutMode::octree, 2,
        compact->spatialIndex().topology()));
    auto const outside = material(1.e-6, 1.e7, true);
    fill(*compact, {base}, outside);
    auto const p = compact->locateCell(1, {0, 0, 0}).patch;
    compact->state(p)[0][1][0] = 1.e-10;
    auto &mix = compact->speciesField(p);
    auto const plane = mix.higher.size() / nuclear::count;
    auto const he = std::ranges::max_element(outside.partial) - outside.partial.begin();
    mix.higher[he * plane] = 1.e-10;
    compact->state(p)[3][1][0] = 1.e-10;
    auto large = makeMesh(2);
    supernova::ejecta::detail::embed(*compact, *large, outside);
    sameInterior(*compact, *large);
    require(large->size() > compact->size() + 56, "Missing exterior collar");
    auto twice = makeMesh(3);
    supernova::ejecta::detail::embed(*large, *twice, outside);
    sameInterior(*large, *twice);
    std::cout << "corner blocks=" << compact->size() << "->" << large->size() << "->" << twice->size() << '\n';
}

void checkTransfer(Mesh const &compact, Mesh const &large, Domain domain, Addition const &added) {
    sameInterior(compact, large);
    auto const a = compact.totals(), b = large.totals();
    Domain const old{domain.initial, domain.growth - 1};
    for (int f = 0; f < 5; ++f) {
        double const extra = f == 3 ? added.massG / old.mass() : f == 4 ? added.gasErg / old.energy() : 0.;
        require(std::abs(8 * b[f] - a[f] - extra) <= 1.e-11 * (a[3] + std::abs(a[f])),
            "Nonconservative transferred field");
    }
    auto const x = inventory(compact, old), y = inventory(large, domain);
    for (std::size_t k = 0; k < x.size(); ++k)
        require(std::abs(y[k] - x[k] - added.isotopeG[k]) < 1.e-11 * old.mass() * a[3],
            "Isotope not conserved");
    require(added.poissonAfter == 2 * added.poissonBefore &&
            added.bindingBeforeErg < 0 && added.bindingAfterErg < 0, "Isolated solve missing");
    std::cout << "shell_g=" << added.massG << " shell_erg=" << added.gasErg
              << " old_W=" << added.bindingBeforeErg << " new_W=" << added.bindingAfterErg
              << " cells=" << compact.cells() << "->" << large.cells() << '\n';
}

void seed(Tracers &history, double x) {
    auto const co = nuclear::fuel(chemistry::Composition::parse("{{0.5,C-12},{0.5,O-16}}"));
    history.seed({x, 0., 0.}, 2.e30, co);
    history.seed({-x, 0., 0.}, 1.e30, co);
    history.seed({0., 0., 0.}, 1.e31, co);
}

void restart(fs::path const &path, std::unique_ptr<Mesh> &live, std::unique_ptr<Field> &gravity, Domain domain,
    double t, int cycle, std::unique_ptr<Tracers> &history, fs::path const &file) {
    auto const seconds = t * domain.units().seconds;
    amr::GravityCheckpoint const settings{.length = 1., .constant = domain.gravity(), .isolated = true};
    amr::writeCheckpoint(*live, path.string(), cycle, t, settings);
    auto restored = makeMesh(domain.growth);
    auto const when = amr::readCheckpoint(*restored, path.string(), t + .1, settings, int(nuclear::count));
    require(when.cycle == cycle && when.time == t && live->size() == restored->size(), "Restart metadata");
    for (std::size_t p = 0; p < live->size(); ++p)
        samePatch(*live, p, *restored, p);
    auto check = solve(*restored, domain);
    require(check->potentialEnergy() == gravity->potentialEnergy(), "Restart binding");
    gravity = std::move(check);
    live = std::move(restored);
    history.reset();
    rejects([&] { Tracers stale(file, base, 2 * seconds); });
    history = std::make_unique<Tracers>(file, base, seconds);
}

void freeExpansion(fs::path const &dir, bool fixed, bool resume) {
    Domain domain{base, fixed ? 1 : 0};
    configure(domain);
    auto mesh = makeMesh(domain.growth, fixed);
    auto const outside = material(1.e-6, 2.e6, true);
    auto const path = dir / (fixed ? "fixed.bin" : resume ? "resumed.bin" : "growing.bin");
    auto history = std::make_unique<Tracers>(path, base);
    seed(*history, 1.2e9);
    int cycle = 0;
    for (double age : {.60, .70, .90, 1.05, 1.25}) {
        double t = age / domain.units().seconds;
        fill(*mesh, domain, outside, age);
        auto gravity = solve(*mesh, domain);
        captureHydro(*history, *mesh, *gravity, t, domain.growth);
        require(std::abs(history->position(0)[0] - age * 2.e9) < 1.e-5, "Fastest tracer");
        if (age == .70 && !fixed) {
            // Include the outer face of every nonambient cell. The
            // prespecified front speed bounds both tracer stages.
            Extent envelope{1.5e9, 2.e9};
            envelope.includeHistory(*history);
            rejects([&] { retain(mesh, gravity, domain, t, envelope, 2., 1.e7, outside, .05, {}); });
            auto const addition = retain(mesh, gravity, domain, t, envelope, .20, 1.1e8, outside, .05, {});
            require(addition && addition->poissonAfter == 2 * addition->poissonBefore, "Missed crossing");
            require(!retain(mesh, gravity, domain, t, envelope, .20, 1.1e8, outside, .05, {}),
                "Unnecessary enlargement");
            auto fixedBox = makeMesh(1, true);
            fill(*fixedBox, domain, outside, age);
            require(mesh->size() == fixedBox->size(), "Free-expansion control layout");
            for (std::size_t p = 0; p < mesh->size(); ++p)
                samePatch(*mesh, p, *fixedBox, p);
            rejects([&] { captureHydro(*history, *mesh, *gravity, t); });
            if (resume)
                restart(dir / "free.h5", mesh, gravity, domain, t, cycle, history, path);
        }
        ++cycle;
    }
    require(history->position(0)[0] > .5 * base.length(), "No crossing");
}

void advance(Mesh &mesh, Field &field, Domain domain, double &t, Tracers &history) {
    auto const a = mesh.totals();
    auto const initial = inventory(mesh, domain);
    double const w = field.potentialEnergy();
    double const end = t + 1.e-4 / domain.units().seconds;
    auto const step = field.advanceBatch(t, end, 1, amr::TimeStepping::subcycle);
    require(step.time == end, "Control clocks diverged");
    auto const b = mesh.totals();
    auto const loss = mesh.lastOutflow();
    require(std::abs(b[3] - a[3] + loss[3]) < 1.e-11 * a[3], "Step mass budget");
    // The cold control has no significant transmutation. A species
    // cannot lose more than the entire mass crossing the diode.
    auto const final = inventory(mesh, domain);
    double isotope = 0.;
    for (std::size_t k = 0; k < initial.size(); ++k)
        isotope = std::max(isotope, std::abs(final[k] - initial[k]) / domain.mass());
    require(isotope <= std::abs(loss[3]) + 1.e-10 * a[3], "Step isotope budget");
    double const defect = (b[4] - a[4]) + (field.potentialEnergy() - w)
        + loss[4] + loss[5] - step.sourceHeat;
    require(std::abs(defect) < 1.e-10 * (std::abs(w) + a[4]), "Step energy budget");
    for (int d = 0; d < 3; ++d)
        require(std::abs(b[d] - a[d] + loss[d]) < 1.e-9 * a[3], "Step momentum budget");
    require(field.potentialEnergy() < 0 && field.residual() < 1.e-9, "Isolated Poisson solve");
    std::cout << "step_s=" << step.time * domain.units().seconds
              << " relative_mass=" << (b[3] - a[3] + loss[3]) / a[3]
              << " max_isotope_change=" << isotope / a[3]
              << " relative_energy=" << defect / (std::abs(w) + a[4]) << '\n';
    t = step.time;
    captureHydro(history, mesh, field, t, domain.growth);
}

std::unique_ptr<Mesh> shock(fs::path const &dir, bool fixed, bool resume) {
    Domain domain{base, fixed ? 1 : 0};
    configure(domain);
    auto mesh = makeMesh(domain.growth, fixed);
    auto const outside = material(1.e-6, 1.e7, true);
    fill(*mesh, domain, outside);
    auto field = solve(*mesh, domain);
    auto const path = dir / (fixed ? "control.bin" : resume ? "restart.bin" : "shock.bin");
    auto history = std::make_unique<Tracers>(path, base);
    seed(*history, 1.25e9);
    double t = 0.;
    captureHydro(*history, *mesh, *field, t, domain.growth);
    advance(*mesh, *field, domain, t, *history);
    if (!fixed) {
        Addition added;
        auto next = makeMesh(1);
        auto bad = outside;
        bad.partial.fill(0.);
        rejects([&] { enlarge(*mesh, *field, *next, bad, domain, t, .05, added); });
        double const accepted = t;
        rejects([&] { enlarge(*mesh, *field, *next, outside, domain, t, 0., added); });
        require(t == accepted && !domain.growth && hydroUnits().seconds == base.seconds, "Partial growth");
        auto after = enlarge(*mesh, *field, *next, outside, domain, t, .05, added);
        checkTransfer(*mesh, *next, domain, added);
        field = std::move(after);
        mesh = std::move(next);
        if (resume)
            restart(dir / "shock.h5", mesh, field, domain, t, 1, history, path);
    }
    auto const mask = detonation::crossingRates(*mesh);
    std::size_t shocks = 0;
    for (auto const &patch : mask) shocks += std::ranges::count(patch, 0.);
    require(shocks > 0, "Control has no compression");
    advance(*mesh, *field, domain, t, *history);
    std::cout << "shock_cells=" << shocks << " W=" << field->potentialEnergy() * domain.energy()
              << " residual=" << field->residual() << '\n';
    return mesh;
}

void run(fs::path const &dir) {
    std::cout << std::setprecision(14);
    require(fs::create_directory(dir), "Use a new test directory");
    rejects([] { Extent{2.e9, 0.}.needsGrowth(base.length(), .1, 0.); });
    refinedCorner();
    freeExpansion(dir, true, false);
    freeExpansion(dir, false, false);
    freeExpansion(dir, false, true);
    auto growing = shock(dir, false, false);
    auto resumed = shock(dir, false, true);
    auto control = shock(dir, true, false);
    double diff = 0., norm = 0.;
    for (std::size_t p = 0; p < growing->size(); ++p) {
        samePatch(*growing, p, *resumed, p);
        require(growing->region(p).box == control->region(p).box &&
                growing->region(p).level == control->region(p).level, "Different overlap layout");
        for (int f = 0; f < 5; ++f) {
            auto const &a = growing->state(p)[f][0], &b = control->state(p)[f][0];
            for (std::size_t i = 0; i < a.size(); ++i) {
                diff += std::abs(a[i] - b[i]);
                norm += std::abs(b[i]);
            }
        }
    }
    std::cout << "control relative mean L1=" << diff / norm << '\n';
    require(diff < 1.e-3 * norm, "Large-box control mismatch");
}

}    // namespace

int main(int argc, char **argv) {
    require(argc == 2, "Expected a fresh output path");
    char mask[] = "--hpx:use-process-mask";
    char *args[] = {argv[0], mask, nullptr};
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=1048576"};
    return hpx::init([&](int, char **) {
        run(argv[1]);
        return hpx::local::finalize();
    }, 2, args, params);
}
