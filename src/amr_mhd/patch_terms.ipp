// Local and distributed patch interiors, including waiting ADER parents.
// Included inside namespace amr by amr_mhd.cpp.

// Jobs contain the evolved fields and, for CT, the potential instead of
// its redundant curl. A waiting ADER parent already has a partial residual.
// Continue its floating-point sum in the original order on the owner.
template <int D, int N>
size_t MHD<D, N>::termStride(bool waiting) const {
    size_t const fields = ct_ ? F - D - 1 : F;
    return fields * (M + (waiting ? evolvedModes() : 0)) +
        (ct_ ? std::tuple_size_v<Potential> : 0);
}

template <int D, int N>
void MHD<D, N>::packTerms(size_t p, std::vector<double> &out, bool result, int tick,
    bool ownerEdges) const {
    auto const append = [&](Fields const &fields, int modes) {
        for (int f = 0; f < F; ++f) {
            if (!staggered(f)) {
                for (int m = 0; m < modes; ++m) {
                    auto const &mode = fields[f][m];
                    out.insert(out.end(), std::begin(mode), std::end(mode));
                }
            }
        }
    };
    bool const waiting = tick >= 0 && tick % ticks(p) != 0;
    append(result ? rhs_[p] : u_[p], result ? evolvedModes() : M);
    if (ct_) {
        auto const &patch = result ? emf_[p] : (waiting ? predictorA_[p] : a_[p]);
        if (result && ownerEdges) {
            electricRows(p, patch, [&](auto row) { out.insert(out.end(), row.begin(), row.end()); });
        } else {
            for (auto const &cell : patch)
                out.insert(out.end(), cell.begin(), cell.end());
        }
    }
    if (!result && waiting) {
        append(rhs_[p], evolvedModes());
    }
}

template <int D, int N>
void MHD<D, N>::unpackTerms(size_t p, std::span<double const> &in, bool result, int tick) {
    size_t const n = region(p).box.volume();
    auto const read = [&](auto &row) {
        if (in.size() < row.size()) {
            throw std::runtime_error("Truncated distributed MHD batch");
        }
        std::copy_n(in.data(), row.size(), std::begin(row));
        in = in.subspan(row.size());
    };
    bool const waiting = tick >= 0 && tick % ticks(p) != 0;
    auto const fluid = [&](Fields &fields, int modes, bool load) {
        for (int f = 0; f < F; ++f) {
            if (!staggered(f)) {
                for (int m = 0; m < modes; ++m) {
                    auto &row = fields[f][m];
                    if (row.size() != n) {
                        row.resize(n);
                    }
                    if (load) {
                        read(row);
                    }
                }
            }
        }
    };
    fluid(result ? rhs_[p] : u_[p], result ? evolvedModes() : M, true);
    if (ct_) {
        auto &patch = result ? emf_[p] : a_[p];
        patch.resize(n);
        if (result) {
            electricRows(p, patch, [&](auto row) { read(row); });
        } else {
            for (auto &cell : patch)
                read(cell);
            emf_[p].resize(n);
        }
    }
    if (!result) {
        fluid(rhs_[p], evolvedModes(), waiting);
    }
}

template <int D, int N>
std::vector<double> MHD<D, N>::remoteTerms(distributed::MagneticJob job, bool ownerEdges) {
    if (job.dimensions != D || job.order != N || job.shape.empty() || job.shape.size() % (D + 1) ||
        job.shape.size() / (D + 1) > size_t(std::numeric_limits<int>::max())) {
        throw std::invalid_argument("Invalid distributed MHD patch sizes");
    }
    MHD mesh(job.width, job.finest, LayoutMode::patch, 2);
    int steps = job.fineSteps;
    for (int l = 0; l < job.finest && steps > 1 && steps % refinementRatio() == 0; ++l)
        steps /= refinementRatio();
    if (steps != 1 || job.tick < -1 || job.tick >= job.fineSteps) {
        throw std::invalid_argument("Invalid distributed MHD stage clock");
    }
    mesh.last_ = job.finest;
    mesh.lastFineSteps_ = job.fineSteps;
    mesh.ch_ = job.cleaningSpeed;
    std::copy_n(job.background.begin(), D, mesh.background_.begin());
    // Only relative offsets enter the volume and internal face kernels.
    // No global index, halo map, edge map, or rollback copies on a worker.
    size_t remaining = job.data.size();
    for (size_t i = 0; i < job.shape.size(); i += D + 1) {
        int const level = job.shape[i];
        if (level < 0 || level > job.finest) {
            throw std::invalid_argument("Invalid distributed MHD patch level");
        }
        int const width = job.width * refinementPower(level);
        Point hi;
        for (int d = 0; d < D; ++d) {
            hi[d] = job.shape[i + 1 + d];
            if (hi[d] < 1 || hi[d] > width) {
                throw std::invalid_argument("Invalid distributed MHD patch extent");
            }
        }
        Region<D> const box(hi);
        layout_detail::checkPatchSize(box);
        mesh.layout_.push_back({level, box});
        bool const waiting = job.tick >= 0 && job.tick % mesh.ticks(int(mesh.size() - 1)) != 0;
        size_t const stride = mesh.termStride(waiting);
        if (size_t(box.volume()) > remaining / stride) {
            throw std::runtime_error("Truncated distributed MHD input");
        }
        remaining -= size_t(box.volume()) * stride;
    }
    auto const *plan = job.token ? &distributed::magneticPlan(job) : nullptr;
    if (!plan && (remaining || !job.faces.empty()))
        throw std::runtime_error("Unused distributed MHD input");
    if (plan && mesh.ct_ && refinementRatio() != 2)
        for (int i = 0; i < refinementRatio(); ++i)
            mesh.childMaps_.emplace_back(i, refinementRatio());
    mesh.u_.resize(mesh.size());
    mesh.rhs_.resize(mesh.size());
    if (mesh.ct_) {
        mesh.a_.resize(mesh.size());
        mesh.emf_.resize(mesh.size());
    }
    if (job.tick >= 0) {
        mesh.prediction_.resize(mesh.size());
    }
    std::span<double const> input(job.data);
    for (size_t p = 0; p < mesh.size(); ++p) {
        mesh.unpackTerms(p, input, false, job.tick);
    }
    // Reuse the received buffer for the reply. An empty reply is reserved
    // for a physical rejection and triggers the usual whole-interval retry.
    size_t const patches = mesh.size();
    Mass transfers;
    if (job.recordMass) {
        transfers.interior.resize(patches);
        for (size_t p = 0; p < patches; ++p)
            transfers.interior[p].resize(mesh.interiorCount(p));
        mesh.mass_ = &transfers;
    }
    try {
        if (plan)
            mesh.loadDonors(*plan, input, job.tick, job.fineDt);
        job.data.clear();
        if (plan) {
            size_t const rows = mesh.ct_ ? F - D - 1 : F;
            size_t const stride = rows * mesh.evolvedModes() +
                (mesh.ct_ ? std::tuple_size_v<Potential> : 0);
            size_t size = plan->faces.size() * mesh.fluxStride();
            for (size_t p = 0; p < patches; ++p)
                size += mesh.region(p).box.volume() * stride;
            job.data.reserve(size);
        }
        forPatches(patches, [&](int p) {
            mesh.interiorTerms(p, job.tick, job.fineDt, true);
            if (ownerEdges && mesh.ct_)
                mesh.interiorElectric(p);
        });
        for (size_t p = 0; p < patches; ++p) {
            mesh.packTerms(p, job.data, true, job.tick, ownerEdges);
            if (job.recordMass) {
                auto const &row = transfers.interior[p];
                job.data.insert(job.data.end(), row.begin(), row.end());
            }
        }
        if (plan)
            mesh.solveFaces(*plan, patches, job.data, job.tick);
    } catch (BadState const &) {
        return {};
    }
    return std::move(job.data);
}

template <int D, int N>
void MHD<D, N>::interiorTerms(int p, int tick, double fineDt, bool remote, bool predicted) {
    size_t slot = 0;
    bool const ader = tick >= 0;
    int const period = ader ? ticks(p) : 1;
    bool const start = !ader || tick % period == 0;
    int const n = region(p).box.volume();
    if (start) {
        for (auto &field : rhs_[p]) {
            for (auto &mode : field) {
                mode = 0.;
            }
        }
    }
    if (ct_) {
        std::ranges::fill(emf_[p], Potential{});
    }
    if (ader) {
        if (start || remote) {
            prediction_[p].resize(n);
            if (!remote && ct_ && period > 1) {
                predictorA_[p] = a_[p];
            }
        }
        double const dt = start || remote ? period * fineDt : 0.;
        for (int c = 0; c < n; ++c) {
            if ((start || remote) && !predicted) {
                predict({p, c}, dt);
            }
            volume<true>({p, c}, false, tick);
        }
        interiorFaces(p, [&](Interface const &face) {
            interface<true>(face, nullptr, 0, true, true, tick, nullptr, slot++);
        });
    } else {
        for (int c = 0; c < n; ++c) {
            volume({p, c});
        }
        interiorFaces(p, [&](Interface const &face) {
            interface(face, nullptr, 0, true, true, 0, nullptr, slot++);
        });
    }
}

template <int D, int N>
void MHD<D, N>::patchTerms(Workspace &work, int first, int last, int tick, double fineDt,
    bool predicted) {
    auto const active = [&](size_t p) {
        int const level = region(p).level;
        return level >= first && level <= last && (tick < 0 || ct_ || tick % ticks(p) == 0);
    };
    if (owners_.empty()) {
        forPatches(size(), [&](int p) {
            if (active(p)) {
                interiorTerms(p, tick, fineDt, false, predicted);
            }
        });
        return;
    }

    auto const count = ownerSites_;
    std::vector<distributed::MagneticJob> jobs(count);
    std::vector<size_t> sizes(count);
    for (size_t p = 0; p < size(); ++p) {
        if (owners_[p] && active(p)) {
            auto const &[level, box] = region(p);
            auto &shape = jobs[owners_[p]].shape;
            shape.push_back(level);
            for (int d = 0; d < D; ++d) {
                shape.push_back(box.span(d));
            }
            bool const waiting = tick >= 0 && tick % ticks(p) != 0;
            sizes[owners_[p]] += box.volume() * termStride(waiting);
            traffic_.cells += box.volume();
        }
    }
    auto &plan = work.faces;
    planFaces(plan, jobs, first, last, tick);
    for (size_t i = 1; i < count; ++i) {
        auto &job = jobs[i];
        job.recordMass = mass_ != nullptr;
        job.dimensions = D;
        job.order = N;
        job.width = width_;
        job.finest = last_;
        job.fineSteps = lastFineSteps_;
        job.tick = tick;
        job.fineDt = fineDt;
        job.cleaningSpeed = ch_;
        std::copy_n(background_.begin(), D, job.background.begin());
        job.data.reserve(sizes[i] + plan.donors[i].size() * termStride(false));
    }
    for (size_t p = 0; p < size(); ++p) {
        if (owners_[p] && active(p)) {
            packTerms(p, jobs[owners_[p]].data, false, tick);
        }
    }
    for (size_t i = 1; i < count; ++i) {
        auto &data = jobs[i].data;
        for (auto [p, c] : plan.donors[i]) {
            for (int f = 0; f < F; ++f)
                if (!staggered(f))
                    for (auto const &row : u_[p][f])
                        data.push_back(row[c]);
            if (ct_) {
                bool const waiting = tick >= 0 && tick % ticks(p) != 0;
                auto const &a = (waiting ? predictorA_ : a_)[p][c];
                data.insert(data.end(), a.begin(), a.end());
            }
        }
    }
    auto &replies = plan.replies;
    replies = distributed::magneticBatches(std::move(jobs), traffic_, [&] {
        forPatches(size(), [&](int p) {
            if (!active(p)) {
                return;
            }
            if (!owners_[p]) {
                interiorTerms(p, tick, fineDt);
            } else if (tick >= 0 && tick % ticks(p) == 0) {
                // Recompute predictors on the one-cell skin for the shared
                // mortars and slope limiter, keeping them off the wire.
                auto const &box = region(p).box;
                prediction_[p].resize(box.volume());
                int const period = ticks(p);
                double const dt = period * fineDt;
                if (ct_ && period > 1) {
                    predictorA_[p] = a_[p];
                }
                forEach(box, [&](Point const &x) {
                    for (int d = 0; d < D; ++d) {
                        if (x[d] == box.lowerBound(d) || x[d] + 1 == box.upperBound(d)) {
                            predict({p, int(box.flatten(x))}, dt);
                            break;
                        }
                    }
                });
            }
        });
    });
    auto &input = plan.input;
    input.resize(count);
    for (size_t i = 1; i < count; ++i) {
        input[i] = std::span<double const>(replies[i]);
    }
    for (size_t p = 0; p < size(); ++p) {
        if (owners_[p] && active(p)) {
            if (replies[owners_[p]].empty()) {
                throw BadState{};
            }
            auto &remaining = input[owners_[p]];
            unpackTerms(p, remaining, true, tick);
            if (mass_) {
                auto &row = mass_->interior[p];
                if (row.size() > remaining.size())
                    throw std::runtime_error("Short MHD interior mass reply");
                double const weight = mass_->interval(region(p).level);
                for (size_t j = 0; j < row.size(); ++j)
                    row[j] += weight * remaining[j];
                remaining = remaining.subspan(row.size());
            }
        }
    }
    for (size_t i = 1; i < count; ++i) {
        size_t const stride = fluxStride();
        if (input[i].size() % stride || input[i].size() / stride != plan.counts[i])
            throw std::runtime_error("Invalid distributed MHD flux count");
        if (input[i].empty())
            std::vector<double>().swap(replies[i]);
    }
}
