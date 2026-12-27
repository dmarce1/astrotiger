    // Private streaming Runge–Kutta implementation for nodal::SimdHydro.

    // A 2D Q3 element has 24 interior faces and 8 positive boundary points.
    // Store its 24 DG minus FV fluxes first, then its 8 shared boundary
    // fluxes. Two 16-node scratch arrays suffice for all directions.
    static constexpr int firstSurface = Correction::kInternalFaces - nodes;

    template <typename V>
    void rkSurfaces(Grid const &input, Position const &state, Position const &scratch) {
        static_assert(firstSurface + D * nodes / N == nodes);
        auto const plus = faceShocks<V>(state, 1);
        int face = firstSurface;
        Correction::forEachLine([&](int axis, int start, int stride) {
            int const end = start + (N - 1) * stride;
            auto const left = read<V>(input, state.base + end * fields * cells_);
            Gas<V> right;
            for (int f = 0; f < fields; ++f) {
                right[f] = adjacent<V>(input, state, axis, 1, start, f);
            }
            write(time_[1], scratch.base + face++ * fields * cells_,
                surfaceFlux(left, right, axis, plus[axis]));
        });
    }

    template <typename V>
    void rkPredict(Grid const &input, Position const &p, double dt, int stage, Statistics &trial) {
        using std::max;
        auto const u = loadElement<V>(input, p.state);
        Element<V> rate{};
        int face = firstSurface, edge = 0;
        Correction::forEachLine([&](int axis, int start, int stride) {
            std::array<Gas<V>, N> physical;
            std::array<V, N> speed;
            for (int k = 0; k < N; ++k) {
                auto const &node = u[start + k * stride];
                physical[k] = node.fluxAndSpeed(axis, speed[k]);
            }
            auto const high = detail::dgFluxes<D, N>(physical);
            Gas<V> left;
            for (int f = 0; f < fields; ++f) {
                left[f] = adjacent<V>(time_[1], p, axis, -1, face, f);
            }
            for (int k = 0; k < N; ++k) {
                int const i = start + k * stride;
                Gas<V> right;
                if (k + 1 < N) {
                    right = 0.5 *
                        (physical[k] + physical[k + 1] -
                            max(speed[k], speed[k + 1]) * (u[i + stride] - u[i]));
                    write(time_[edge / nodes], p.base + (edge % nodes) * fields * cells_,
                        high[k] - right);
                    ++edge;
                } else {
                    right = read<V>(time_[1], p.base + face * fields * cells_);
                }
                rate[i] += (2 / (h() * DG::weights[k])) * (left - right);
                left = right;
            }
            ++face;
        });
        using std::min;
        V minP(trial.minPredictorPressure);
        for (int i = 0; i < nodes; ++i) {
            Gas<V> const low = u[i] + dt * rate[i];
            minP = min(minP, detail::checkPredictor(low, stage));
            write(predicted_, p.base + i * fields * cells_, low);
        }
        trial.minPredictorPressure = detail::minimum(minP);
    }

    void rkStage(Grid const &input, double dt, std::array<double, N> const &scale, int stage,
        Statistics &trial)
        requires(canStream)
    {
        auto const row = [&](size_t y) { return Rows({y, 0}, {y + 1, cells_}); };
        auto const predictRow = [&](size_t y) {
            forEachSimd<double>(row(y), [&]<typename V>(auto const &point) {
                rkPredict<V>(input, position<rkRows>(point), dt, stage, trial);
            });
        };
        auto const limitRow = [&](size_t y) {
            forEachSimd<double>(row(y), [&]<typename V>(auto const &point) {
                correct<V, false, true>(input, position<rkRows>(point), scale, stage, trial);
            });
        };
        // Row zero needs the last row's positive flux. Delay its prediction
        // and the corrections of rows 0, 1 and the last row. Each other
        // correction can overwrite its input after both neighboring rows
        // have supplied their FV densities. The first three rows stay live
        // because row 1 needs the predicted density of row 2 at the seam.
        for (size_t y = 0; y < cells_; ++y) {
            forEachSimd<double>(row(y), [&]<typename V>(auto const &point) {
                rkSurfaces<V>(input, position(point), position<rkRows>(point));
            });
            if (y >= 1) {
                predictRow(y);
            }
            if (y >= 3) {
                limitRow(y - 1);
            }
        }
        predictRow(0);
        limitRow(0);
        if (cells_ > 1) {
            limitRow(1);
        }
        if (cells_ > 2) {
            limitRow(cells_ - 1);
        }
    }
