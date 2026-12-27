// Included inside Batch. Only a complete Cartesian stencil can run
// without a host halo exchange or a coarse/fine reflux register.
    bool canAdvance() const {
        return closedStencil() && !step_.faces && !prefix_[0].ghosts;
    }

    void loadEndpoint(auto &grids, auto const &composition, int count, bool ader) {
        beginMassFluxes(false);
        setMixture(count, ader, false);
        pack(grids, true);
        uploadPartial<Basis<D>::modes>(Partial::initial, false, grids, composition);
    }

    double endpointRate() {
        return device_->synchronizedRate();
    }

    bool advanceEndpoint(double dt, bool ader) {
        refresh(dt);
        mirror_ = false;
        return device_->synchronizedStep(ader ? &spaceTime<D>() : nullptr,
            getOptions().hydro.dualEnergy.updateSwitch, entropyProjection());
    }

    void readEndpoint(auto &grids, auto const &gas, auto const &composition) {
        device_->eulerRead(packed_.get(), step_.active);
        unpack(grids, gas);
        downloadPartial<Basis<D>::modes>(Partial::initial, step_.active, grids, composition);
        mirror_ = true;
    }
