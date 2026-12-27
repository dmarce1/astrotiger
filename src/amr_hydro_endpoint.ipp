// A synchronized local DG step has no host consumers until the next
// inspection, source update, layout change or CPU step.
namespace amr {

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::publishEndpoint() const requires(hasTracer) {
    // Several readers (including copies of the same mesh) can reach
    // the shared packing scratch at once. No lock spans an HPX exchange.
    static std::mutex staging;
    std::lock_guard lock(staging);
    if (!cudaBatch_.pending.load()) return;
    cudaBatch_.batch->readEndpoint(grids_,
        [](Grid &grid) -> auto & { return grid.np1State_; },
        [](Grid &grid) -> auto & { return grid.species_; });
    // For a single constituent the gas density is the entire mixture.
    // Recreate its host view only when the gas is read.
    if (speciesCount_ == 1)
        for (auto &grid : grids_)
            grid.species_.template limit<D, order, Degree::total>(1, grid.state().getDensity());
    cudaBatch_.pending = false;
}

template <typename I, int D, template <typename, int> class Model>
double HydroImpl<I, D, Model>::advanceEndpoint(double time, double finalTime) requires(hasTracer) {
    auto const count = cells();
    if (!count || count > std::numeric_limits<int>::max() ||
        !astro_cuda::enabled(count * std::max(1, speciesCount_)))
        return 0;
    auto &batch = cudaBatch_.batch;
    if (batch && (batch.use_count() > 1 || !batch->compatible())) {
        hostState();
        batch.reset();
    }
    if (!batch) {
        astro_cuda::hydro::resident<D, false>(cudaBatch_, layout_, exchange_.interfaces,
            width_, omega_, true, 0., 0., nullptr, exchange_.halos, kAder, nullptr, speciesCount_);
    }
    if (!*batch || !batch->canAdvance()) return 0;
    if (!cudaBatch_.pending.load()) {
        for (auto const &grid : grids_)
            grid.checkMeans();
        batch->loadEndpoint(grids_, [](Grid &grid) -> auto const & { return grid.species_; },
            speciesCount_, kAder);
    }
    double const rate = (2 * order - 1) * batch->endpointRate();
    if (!(rate > 0 && std::isfinite(rate))) return 0;
    double const dt = std::min(finalTime - time, I::cfl() / rate);
    if (!(time + dt > time)) return 0;
    // A failed attempt restores the input buffer and leaves the starting
    // composition intact. Replay through the ordinary checked solver, which
    // can record face transfers, perform donor sweeps and reduce the step.
    if (!batch->advanceEndpoint(dt, kAder)) return 0;
    cudaBatch_.pending = true;
    if (!interfaceMass_.empty()) clearMassFluxes();
    for (auto &grid : grids_) {
        grid.species_.deviceStages = speciesCount_ > 1;
        grid.species_.started = grid.species_.limited = false;
    }
    lastFineSteps_ = 1;
    lastCellUpdates_ = count;
    // The public API permits retaining a mutable Fields& across a step.
    // Such a mesh needs an immediately visible endpoint and a rescan on entry.
    if (cudaBatch_.exposed.load(std::memory_order_relaxed)) hostState();
    return dt;
}

}    // namespace amr
