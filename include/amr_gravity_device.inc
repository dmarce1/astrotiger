// Included inside PeriodicGravity for the Euler CUDA path.
    // Only the six-field Euler meshes have a matching resident GPU cycle.
    bool initializeDevice() requires(Mesh::hasTracer) {
        if (device_) {
            device_.reset();
            width_ = 0;
        }
        if (counts_.size() > 1 && method_ == gravity::Method::multigrid) {
            // All owners must agree, including those without hydro patches.
            ownerGpu_ = !gravity_work::ownerPhase([&] {
                bool const enabled = refinementRatio() == 2 && astro_cuda::enabled(mesh_.cells());
                if (enabled && counts_[distributed::rank()] > std::numeric_limits<int>::max())
                    throw std::length_error("CUDA gravity owner exceeds cell index range");
                return int(!enabled);
            });
        }
        if (refinementRatio() == 2 && !getOptions().hydro.weno() && !traffic_ && mixed_ == !bodies_.empty() && !batch_ &&
            !mesh_.partitioned() && !mesh_.speciesCount() &&
            method_ == gravity::Method::multigrid &&
            mesh_.cells() <= std::numeric_limits<int>::max() && astro_cuda::enabled(mesh_.cells())) {
            solver_.reset();
            particles_.reset();
            width_ = fieldWidth(mesh_.cells());
            device_ = std::make_unique<astro_cuda::hydro::EulerCycle>(
                mesh_, width_, length_, constant_, bodies_);
            binding_ = device_->binding();
            residual_ = device_->residual();
            return true;
        }
        return false;
    }

    // Topology stays on the host. Only the accepted new hierarchy replaces
    // the active one, after the particle and gas work have been settled.
    bool deviceRemap(typename Mesh::Layout const &layout, bool adaptive, bool publishEnd)
        requires(Mesh::hasTracer) {
        size_t cells = 0;
        for (auto const &patch : layout)
            cells += patch.box.volume();
        if (!layout.empty() && !astro_cuda::enabled(cells)) {
            // Automatic selection can cross the cutover in either direction.
            publish();
            return remap([&] {
                if (adaptive) return device_->tryHostRegrid(mesh_, layout);
                mesh_.regrid(layout);
                return true;
            });
        }
        if (cells > std::numeric_limits<int>::max())
            throw std::length_error("Too many cells for CUDA gravity");
        int const width = fieldWidth(cells);
        auto candidate = device_->regrid(mesh_, layout, width, constant_);
        if (!candidate) {
            if (!adaptive)
                throw std::domain_error("Coarsening cannot preserve Euler moments within positivity bounds");
            if (publishEnd) publish();
            return false;
        }
        device_ = std::move(candidate);
        index();
        width_ = width;
        binding_ = device_->binding();
        residual_ = device_->residual();
        pendingGas_ = true;
        if (publishEnd) publish();
        return true;
    }
