// Included from amr_gravity.hpp after PeriodicGravity is defined.
namespace distributed {

template <typename Mesh, typename Source = std::nullptr_t>
Result evolveGravity(Mesh &mesh, double time, double end, int maxCycles, TimeStepping stepping,
    double length, double constant, bool mixed = false,
    std::span<dark_matter::Particle> particles = {}, std::vector<Body> *owned = nullptr,
    Endpoint *endpoint = nullptr, gravity::Method method = gravity::Method::multigrid,
    bool ownerLocal = false, Source source = nullptr) {
    Result result{time};
    std::optional<PeriodicGravity<Mesh>> gravity;
    auto const rebuild = [&] {
        gravity.emplace(mesh, length, constant, &result, particles, mixed, owned, method);
    };
    rebuild();
    if (rank() == 0) {
        result.initialPotential = gravity->potentialEnergy();
    }
    while (result.time < end && result.cycles < maxCycles) {
        double const before = result.time;
        double const dt = gravity->advance(before, end, stepping);
        if (!(dt > 0 && dt <= end - result.time && std::isfinite(dt))) {
            throw std::runtime_error("Invalid distributed Euler-Poisson time step");
        }
        result.time = Mesh::Grid::stepEndTime(result.time, dt, end);
        ++result.cycles;
        result.fineSteps += mesh.lastFineSteps();
        result.updates += mesh.lastCellUpdates();
        if constexpr (requires { mesh.lastSourceHeat(); })
            if (Mesh::reacting()) result.sourceHeat += mesh.lastSourceHeat();
        // Run after acceptance, before the next kick or a saved regrid
        // endpoint. A zero-cycle field refresh never calls the source.
        if constexpr (!std::is_same_v<Source, std::nullptr_t>) {
            if (source(result, result.time - before, gravity)) rebuild();
        }
    }
    result.bytes = mesh.payloadBytes();
    result.packets = mesh.packets();
    if (rank() == 0) {
        result.finalPotential = gravity->potentialEnergy();
        result.expansionWork = gravity->expansionWork();
        result.residual = gravity->residual();
        result.poissonWidth = gravity->width();
    }
    if (endpoint) {
        std::move(*gravity).takeEndpoint(*endpoint, ownerLocal);
    }
    return result;
}

// A regrid is a synchronized console event. Each field evaluation,
// including the candidate, remains a distributed slab solve.
template <typename Mesh>
bool adaptGravity(Mesh &mesh, double threshold, double length,
    std::span<dark_matter::Particle const> particles, Endpoint &before, auto const &refresh) {
#ifdef OCTOII_CUDA
    if (before.device && !resident && !mesh.speciesCount())
        return astro_cuda::hydro::EulerCycle::adaptOwners(mesh, threshold, length, particles,
            before, refresh);
#endif
    // Consume the endpoint even on unchanged layouts or a tagging exception.
    auto phi = std::exchange(before.phi, {});
    auto next = mesh.taggedLayout(threshold);
    if (next.empty()) return false;
    gravity_work::BindingRemap const previous(mesh, phi);
    phi.clear();
    if (!mesh.applyTaggedLayout(std::move(next))) return false;
    Endpoint after;
    refresh(mesh, after);
    std::vector<std::vector<double>> work;
    previous.apply(mesh, length, particles, before.particles, after.particles, after.phi, work);
    return true;
}

}    // namespace distributed
