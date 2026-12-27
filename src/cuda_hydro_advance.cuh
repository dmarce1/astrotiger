// Synchronized periodic Euler transport in BatchDevice. The existing
// RK base is also the rollback state. ADER needs only this one extra
// spatial buffer, independent of the number of species.
    Buffer<double> analysis_;
    Buffer<euler_step::Sums> sums_;

    double synchronizedRate() override {
        if constexpr (!sr && D == 3) {
            return eulerRate(count_, -1);
        } else if constexpr (!sr) {
            auto *rates = reinterpret_cast<euler_step::Rate *>(projected_.data());
            euler_step::planarRates<<<count_, threads>>>(basis_.data(), cells_.data(),
                input_.data(), params_, rates);
            check(cudaGetLastError(), "CUDA planar nodal speeds");
            euler_step::maxRate<<<1, euler_step::threads>>>(rates, count_);
            check(cudaGetLastError(), "CUDA planar CFL reduction");
            double rate;
            check(cudaMemcpy(&rate, rates, sizeof(rate), cudaMemcpyDeviceToHost),
                "CUDA planar CFL result");
            recordTransfer(cudaMemcpyDeviceToHost, sizeof(rate));
            return rate;
        }
        throw std::logic_error("Synchronized rate requires Euler");
    }

    bool synchronizedStep(SpaceTime<D> const *table, double updateSwitch,
        double const *project) override {
        if constexpr (!sr) {
            constexpr int block = euler_step::threads;
            int const groups = (count_ - 1) / block + 1;
            sums_.reserve(groups);
            if (!analysis_.data())
                analysis_.upload(project, Basis<D>::modes * Basis<D>::nodes);
            if (table) {
                base_.reserve(count_);
                check(cudaMemcpyAsync(base_.data(), input_.data(), sizeof(M) * std::size_t(count_),
                    cudaMemcpyDeviceToDevice), "CUDA ADER snapshot");
            } else {
                saveBase();
            }
            int error = 0;
            try {
                if (table) {
                    mixture_.out = lastStage_;
                    predict(nullptr, *table, nullptr, 0, nullptr, 0, nullptr);
                }
                limited(nullptr, Limiter::moments, true, true, 0, -1, !table, nullptr, 0, true);
                auto *loss = reinterpret_cast<LimiterLoss<D> *>(input_.data() + count_);
                euler_step::endpointSums<<<groups, block>>>(cells_.data(), input_.data(),
                    base_.data(), table ? polynomials_.data() : nullptr, count_, loss, sums_.data());
                check(cudaGetLastError(), "CUDA synchronized moment sums");
                euler_step::project<<<1, block>>>(sums_.data(), groups, error_.data());
                check(cudaGetLastError(), "CUDA synchronized projection");
                euler_step::restore<<<groups, block>>>(basis_.data(), input_.data(), loss,
                    count_, sums_.data());
                check(cudaGetLastError(), "CUDA synchronized moment restoration");
                euler_step::entropy<<<count_, threads>>>(basis_.data(), cells_.data(),
                    input_.data(), params_, GhostTime<D, false>{}, nullptr, nullptr, updateSwitch,
                    analysis_.data(), error_.data());
                check(cudaGetLastError(), "CUDA synchronized entropy");
                if (mixture_.count) {
                    euler_step::balance<<<groups, block>>>(mixture_, input_.data(), error_.data());
                    check(cudaGetLastError(), "CUDA component mass balance");
                    auto endpoint = mixture_;
                    endpoint.state = lastStage_;
                    preparePartials<D, false, true><<<count_, 32>>>(endpoint, input_.data(), 0);
                    check(cudaGetLastError(), "CUDA component projection");
                }
                error_.download(&error, 1);
            } catch (...) {
                std::swap(base_, input_);
                throw;
            }
            if (error) {
                std::swap(base_, input_);
                if (table) --completed;
                return false;
            }
            if (mixture_.count)
                std::swap(mixture_.initial, lastStage_);
            if (!table) completed += 3;
            limitsCompleted += table ? 1 : 4;
            return true;
        }
        throw std::logic_error("Synchronized transport requires Euler");
    }
