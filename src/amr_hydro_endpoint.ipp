// A local DG interval has no host consumers until the next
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
double HydroImpl<I, D, Model>::advanceEndpoint(double time, double finalTime,
    int coarsest, int finest) requires(hasTracer) {
    bool const local = coarsest < finest;
    auto const count = cells();
    if (!count || count > std::numeric_limits<int>::max() ||
        !astro_cuda::enabled(count * std::max(1, speciesCount_)))
        return 0;
    auto &batch = cudaBatch_.batch;
    if (batch && (batch.use_count() > 1 || !batch->compatible(local ? coarsest : -1))) {
        hostState();
        batch.reset();
    }
    if (local && !batch) {
        batch = std::make_shared<astro_cuda::hydro::Batch<D, false>>(layout_, exchange_.interfaces,
            coarsest, width_, omega_, true, [](int) { return 0.; }, 0., nullptr, exchange_.halos,
            true, true);
    } else if (!batch) {
        astro_cuda::hydro::resident<D, false>(cudaBatch_, layout_, exchange_.interfaces,
            width_, omega_, true, 0., 0., nullptr, exchange_.halos, kAder, nullptr, speciesCount_);
    }
    if (!*batch || (!local && !batch->canAdvance())) return 0;
    if (local) {
        // Another dispatch may have stopped with a fine prefix active.
        batch->select(coarsest, coarsest);
        batch->setRate(omega_);
    }
    if (!cudaBatch_.pending.load()) {
        for (auto const &grid : grids_)
            grid.checkMeans();
        batch->loadEndpoint(grids_, [](Grid &grid) -> auto const & { return grid.species_; },
            speciesCount_, kAder);
    }
    double const rate = (2 * order - 1) * (local ?
        batch->cycleRate(layout_, exchange_.halos) : batch->endpointRate());
    if (!(rate > 0 && std::isfinite(rate))) return 0;
    double const dt = std::min(finalTime - time, I::cfl() / rate);
    if (!(time + dt > time)) return 0;
    // A failed attempt restores the input buffer and leaves the starting
    // composition intact. Replay through the ordinary checked solver, which
    // can record face transfers, perform donor sweeps and reduce the step.
    if (local) {
        if (!batch->advanceCycle(dt, finest)) return 0;
    } else if (!batch->advanceEndpoint(dt, kAder)) return 0;
    cudaBatch_.pending = true;
    if (!interfaceMass_.empty()) clearMassFluxes();
    for (auto &grid : grids_) {
        grid.species_.deviceStages = speciesCount_ > 1;
        grid.species_.started = grid.species_.limited = false;
    }
    lastFineSteps_ = 1 << (finest - coarsest);
    lastCellUpdates_ = local ? 0 : count;
    if (local)
        for (auto const &patch : layout_)
            lastCellUpdates_ += std::size_t(patch.box.volume()) << (patch.level - coarsest);
    // The public API permits retaining a mutable Fields& across a step.
    // Such a mesh needs an immediately visible endpoint and a rescan on entry.
    if (cudaBatch_.exposed.load(std::memory_order_relaxed)) hostState();
    return dt;
}

}    // namespace amr
