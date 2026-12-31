// Included inside HyperSubgrid. The active RK stage supplies the same
// limited gas and partial-density predictors as the scalar EOS path.
#ifdef OCTOII_NUCLEAR_CUDA
    std::unique_ptr<double[]> deviceClosures() const {
        if constexpr (kHelmholtz && kDimensionCount == 3 && kModeCount > 1 && !interiorWidth) {
            size_t const cells = interior.volume();
            size_t const n = cells * kNodeVolume;
            if (reacting() && astro_cuda::enabled(n)) {
                auto data = std::make_unique_for_overwrite<double[]>(4 * n);
                // Keep the species projection on the host. Only Abar and
                // Zbar are required by the fully ionized Helmholtz table.
                forEachSimd<Type>(interior, [&]<typename V>(auto const &point) {
                    auto const i = interior.flatten(point);
                    auto const nodes = solutionNodes<V>(i);
                    auto const plasma = plasmaNodes<V>(stageSpecies(), i);
                    for (int q = 0; q < kNodeVolume; ++q) {
                        auto const state = nodeState(nodes, q);
                        auto *out = data.get() + cells * q + i;
                        cell_simd::store(out, state.getDensity());
                        cell_simd::store(out + n, state.specificEnergy());
                        cell_simd::store(out + 2 * n, plasma[q].abar);
                        cell_simd::store(out + 3 * n, plasma[q].zbar);
                    }
                });
                auto const &h = getOptions().hydro;
                nuclear::gpu::closeHydro({data.get(), 4 * n}, h.densityUnit, h.velocityUnit);
                return data;
            }
        }
        return {};
    }
#endif
