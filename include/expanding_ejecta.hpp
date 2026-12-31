// Synchronized, centered enlargement of a reacting Helmholtz octree.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "physical_constants.hpp"
#include "amr_collectives.hpp"
#include "amr_gravity.hpp"
#include "amr_layout.hpp"
#include "detonation.hpp"
#include "supernova_hydro.hpp"

namespace supernova::ejecta {

// All positions, times and speeds in the guard are physical. Include the
// material/shock front independently of the sampled tracer population.
struct Extent {
    double radius = 0;   // infinity norm from the stationary box center
    double speed = 0;    // upper bound through the next synchronization

    void include(Vector const &x, Vector const &v) {
        for (int d = 0; d < 3; ++d) {
            radius = std::max(radius, std::abs(x[d]));
            speed = std::max(speed, std::abs(v[d]));
        }
    }

    // The serial writer exposes accepted positions. The caller must
    // supply a speed bound for both gas waves and tracer motion.
    void includeHistory(Tracers const &tracers) {
        for (std::size_t i = 0; i < tracers.size(); ++i)
            include(tracers.position(i), {});
    }

    // All tracer owners participate, including empty ones. The live
    // DistributedTracers API also makes the last accepted velocity available.
    void includeHistory(auto const &tracers) {
        for (auto const &p : tracers.local())
            include(p.x, p.v);
        if (amr::distributed::sites() > 1) {
            auto const max = amr::distributed::maximum({radius, speed, 0., 0.});
            radius = max[0];
            speed = max[1];
        }
    }

    bool needsGrowth(double length, double step, double margin) const {
        if (!(length > 0 && std::isfinite(length) && step > 0 && std::isfinite(step) &&
                margin >= 0 && std::isfinite(margin) && radius >= 0 && std::isfinite(radius) &&
                speed >= 0 && std::isfinite(speed)))
            throw std::invalid_argument("Invalid physical ejecta envelope");
        if (radius >= 0.5 * length)
            throw std::out_of_range("Ejecta at boundary, use an earlier synchronized checkpoint");
        return radius + speed * step + margin >= 0.5 * length;
    }
};

struct Domain {
    Units initial;
    int growth = 0;

    Units units() const {
        if (growth < 0 || growth > 15)
            throw std::invalid_argument("Invalid ejecta growth count");
        Units const u{initial.density, initial.velocity, std::ldexp(initial.seconds, growth)};
        if (!(u.density > 0 && std::isfinite(u.density) && u.velocity > 0 &&
                u.seconds > 0 && std::isnormal(u.length())))
            throw std::invalid_argument("Invalid ejecta scales");
        return u;
    }

    double gravity() const {
        auto const u = units();
        return PhysicalConstants::gravitationalConstant<double>() * u.density * u.seconds * u.seconds;
    }

    double mass() const {
        auto const u = units();
        double const l = u.length();
        return u.density * l * l * l;
    }

    double energy() const {
        return mass() * initial.velocity * initial.velocity;
    }
};

// Constant, stationary exterior in code units. Transport order, as in
// white_dwarf::Material. No seeds are created for this numerical atmosphere.
struct Atmosphere {
    double density, energyDensity;
    nuclear::Fractions partial;
};

struct Addition {
    double massG, gasErg;
    nuclear::Fractions isotopeG;
    // Includes the shell and any change from rediscretizing Poisson.
    double bindingBeforeErg, bindingAfterErg;
    int poissonBefore, poissonAfter;
};

namespace detail {

inline auto shifted(amr::PatchBox<3> const &leaf, int width) {
    int const offset = width / 2 * amr::refinementPower(leaf.level);
    return leaf.box.shift({offset, offset, offset});
}

// Each old leaf is one level finer in the new unit cube. Ask the AMR
// builder for the parent splits so a fine outer edge gets a balanced
// exterior collar. Only the low child of each split needs to mark it.
inline auto layout(auto const &mesh) {
    int const width = mesh.baseWidth(), block = mesh.blockSize();
    if (amr::refinementRatio() != 2 || mesh.layoutMode() != amr::LayoutMode::octree ||
        width % (4 * block) || !amr::fitsRefinement(width, mesh.maxLevel() + 1))
        throw std::invalid_argument("Need a dyadic octree with a multiple of four root blocks per axis");
    std::vector<std::vector<amr::PointD<3>>> tags(mesh.maxLevel() + 1);
    for (auto const &leaf : mesh.layout()) {
        auto const box = shifted(leaf, width);
        amr::PointD<3> parent;
        bool low = true;
        for (int d = 0; d < 3; ++d) {
            low &= box.lowerBound(d) % (2 * block) == 0;
            parent[d] = box.lowerBound(d) / 2;
        }
        if (low) tags[leaf.level].push_back(parent);
    }
    return amr::makeLayout<3>(width, std::move(tags), mesh.layoutMode(), block,
        mesh.spatialIndex().topology());
}

template <typename Mesh>
void embed(Mesh const &source, Mesh &next, Atmosphere const &gas) {
    int const width = source.baseWidth();
    auto const physical = [](auto const &mesh) {
        return !mesh.partitioned() && !mesh.omega().rotating() && !mesh.scale().enabled() &&
            mesh.spatialIndex().topology().physical == std::array{true, true, true};
    };
    if (!physical(source) || !physical(next) || source.speciesCount() != int(nuclear::count) ||
        next.layoutMode() != source.layoutMode() || next.baseWidth() != width ||
        next.blockSize() != source.blockSize() || next.maxLevel() != source.maxLevel() + 1)
        throw std::invalid_argument("Incompatible local isolated ejecta hierarchies");
    next.reset(layout(source));
    next.allocateSpecies(source.speciesCount());
    std::size_t copied = 0;
    for (std::size_t p = 0; p < next.size(); ++p) {
        auto const &[level, box] = next.region(p);
        auto &fields = next.state(p);
        auto &mix = next.speciesField(p);
        int const offset = width / 4 * amr::refinementPower(level);
        amr::PointD<3> cell;
        for (int d = 0; d < 3; ++d)
            cell[d] = box.lowerBound(d) - offset;
        if (amr::Region<3>(2 * offset).contains(cell)) {
            // Refuse interpolation, even if a supplied noncanonical layout
            // was valid on the old domain but is split by the new collar.
            if (!level) throw std::logic_error("Coarsened interior during growth");
            auto const donor = source.spatialIndex().locate(source.layout(), level - 1, cell);
            auto const &leaf = source.region(donor);
            if (leaf.level + 1 != level || shifted(leaf, width) != box)
                throw std::logic_error("Ejecta patch alignment changed");
            fields = source.state(donor);
            std::ranges::copy(source.species(donor), mix.density.begin());
            std::ranges::copy(source.speciesModes(donor), mix.higher.begin());
            ++copied;
        } else {
            for (auto &field : fields)
                for (auto &mode : field)
                    std::ranges::fill(mode, 0.);
            std::ranges::fill(fields[3][0], gas.density);
            std::ranges::fill(fields[4][0], gas.energyDensity);
            for (std::size_t k = 0; k < gas.partial.size(); ++k)
                std::fill_n(mix.density.begin() + k * mix.cells, mix.cells, gas.partial[k]);
            // allocateSpecies value-initializes the higher modes.
        }
    }
    if (copied != source.size())
        throw std::logic_error("Missing interior patch during growth");
}

}    // namespace detail

// Call only at a quiescent accepted endpoint, with a fresh diode-enabled
// destination. Retire the old field/mesh after success. Commit the clock
// and global reacting scale only after the new isolated solve succeeds.
template <typename Mesh>
auto enlarge(Mesh const &source, amr::PeriodicGravity<Mesh> const &before, Mesh &next,
    Atmosphere const &gas, Domain &domain, double &codeTime, double bindingTolerance, Addition &added) {
    auto const old = domain.units();
    auto const active = hydroUnits();
    auto const &o = getOptions();
    if (!(bindingTolerance >= 0 && std::isfinite(bindingTolerance)) ||
        !o.burn.hydro || !o.gravity.isolated || !o.gravity.selfGravity ||
        active.density != old.density || active.velocity != old.velocity || active.seconds != old.seconds ||
        !std::isfinite(codeTime) || codeTime < 0 || (codeTime * .5) * 2 != codeTime)
        throw std::invalid_argument("Incompatible reacting ejecta units or clock");
    Domain const larger{domain.initial, domain.growth + 1};
    auto const u = larger.units();
    double sum = 0.;
    for (double x : gas.partial) {
        if (!(x >= 0)) throw std::invalid_argument("Invalid exterior species");
        sum += x;
    }
    if (!(gas.density > 0 && std::isfinite(gas.density) &&
            std::abs(sum - gas.density) <= 1.e-12 * gas.density &&
            gas.energyDensity > 0 && std::isfinite(gas.energyDensity)))
        throw std::invalid_argument("Invalid exterior mass or energy");
    auto const plasma = o.hydro.composition.plasma(gas.partial, 0);
    typename Mesh::State const state{{0., 0., 0., gas.density, gas.energyDensity}};
    if (!(state.recover(plasma).pressure > 0))
        throw std::invalid_argument("Inadmissible exterior plasma");

    detail::embed(source, next, gas);
    auto field = std::make_unique<amr::PeriodicGravity<Mesh>>(next, 1., larger.gravity(),
        std::span<dark_matter::Particle>{}, gravity::Method::multigrid, true);
    double const mass = domain.mass(), energy = domain.energy();
    added.massG = 7 * mass * gas.density;
    added.gasErg = 7 * energy * gas.energyDensity;
    for (std::size_t k = 0; k < gas.partial.size(); ++k)
        added.isotopeG[k] = 7 * mass * gas.partial[k];
    added.bindingBeforeErg = before.potentialEnergy() * energy;
    added.bindingAfterErg = field->potentialEnergy() * larger.energy();
    added.poissonBefore = before.width();
    added.poissonAfter = field->width();
    if (!(added.bindingBeforeErg < 0 && added.bindingAfterErg < 0 &&
            std::abs(added.bindingAfterErg - added.bindingBeforeErg) <=
                -bindingTolerance * added.bindingBeforeErg))
        throw std::runtime_error("Ejecta enlargement exceeded the isolated binding budget");
    globalOptions.burn.timeUnit = u.seconds;
    globalOptions.amr.levels = next.maxLevel();
    codeTime *= .5;
    domain = larger;
    return field;
}

// Console operation before a candidate step. A rejected step may leave a
// larger domain, but never writes a second sample at the same physical time.
// The caller passes the global envelope including any distributed tracers.
template <typename Mesh>
std::optional<Addition> retain(std::unique_ptr<Mesh> &mesh,
    std::unique_ptr<amr::PeriodicGravity<Mesh>> &field, Domain &domain, double &codeTime,
    Extent envelope, double maxStepSeconds, double marginCm, Atmosphere const &gas,
    double bindingTolerance, detonation::Policy const &policy) {
    double const length = domain.units().length();
    if (!envelope.needsGrowth(length, maxStepSeconds, marginCm)) return {};
    if (envelope.needsGrowth(length * 2, maxStepSeconds, marginCm))
        throw std::out_of_range("Reduce the proposed interval or start with a larger domain");
    auto next = std::make_unique<Mesh>(mesh->baseWidth(), mesh->maxLevel() + 1,
        mesh->layoutMode(), mesh->blockSize());
    next->enableDiode();
    next->enableDetonation(policy);
    Addition added;
    field = enlarge(*mesh, *field, *next, gas, domain, codeTime, bindingTolerance, added);
    mesh = std::move(next);
    return added;
}

}    // namespace supernova::ejecta
