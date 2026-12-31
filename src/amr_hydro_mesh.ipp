#pragma once

namespace amr {

template <typename I, int D, template <typename, int> class Model>
HydroImpl<I, D, Model>::HydroImpl(int width, int levels, Layout const &layout,
    std::vector<size_t> owners, Options::Grid::Omega omega, cosmology::ScaleFactor scale,
    bool keepIndex, bool diode)
  : width_(width), levels_(levels), mode_(LayoutMode::patch), blockSize_(4),
    omega_(omega), scale_(scale) {
    if (owners.size() != layout.size() || width < 2 || levels < 0 || levels > 14 ||
        !fitsHierarchy<D>(width, levels) ||
        std::ranges::any_of(owners, [](size_t i) { return i >= distributed::sites(); })) {
        throw std::invalid_argument("Invalid distributed AMR decomposition");
    }
    checkFrame();
    if constexpr (isHelmholtz && D == 3)
        diode_.enabled = diode;
    else if (diode)
        throw std::invalid_argument("Diode hydro requires 3D Helmholtz RK");
    auto plan = planFor(layout);
    // Only workers routing moving particles need spatial lookup after setup.
    if (!keepIndex) {
        plan.index = {};
    }
    partition_.emplace(layout, plan, std::move(owners), omega_.rotating());
    plan.interfaces.shrink_to_fit();
    install(layout, std::move(plan));
}

// No locality may continue to the next exchange if a peer needs to retry.
// Keep the serial path free of collectives and propagate the original error.
template <typename I, int D, template <typename, int> class Model>
template <typename F>
void HydroImpl<I, D, Model>::checkedPhase(F const &work) {
    if (!partition_) {
        work();
        return;
    }
    hydro_detail::checkedMaximum<typename Grid::InvalidMean>([&] {
        work();
        return hydro_detail::Vote{};
    }, distributed::maximum);
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::exchangeTraces(
    int start, Trace what, distributed::InteriorWork const *during) {
    if (!partition_) {
        return;
    }
    using distributed::HaloUse;
    constexpr int spatial = Grid::kModeVolume;
    // Face relaxation compares matching high moments as well as lower modes.
    constexpr int lower = isSrhd ? Grid::kLowerModes : spatial;
    constexpr int spacetime = kModeSize<D + 1, order>;
    bool const predictor = what == Trace::predictor;
    bool const first = predictor || what == Trace::limitedStart;
    size_t const n = speciesCount_ > 1 ? speciesCount_ : 0;
    bool const weno = getOptions().hydro.weno();
    bool const normals = hasTracer && (first || what == Trace::limited);
    auto const packet = [&](Cell c, HaloUse use) {
        int const level = region(c.patch).level;
        auto p = weno ? weno_detail::packet(use, what, level, start, predictor ? spacetime : spatial) :
            distributed::HydroPacket::select(use, what, level, start,
                predictor ? spacetime : spatial, lower);
        // Mixed RK donors normally send only their increments. Include the
        // live mean when both levels are active so the sensor sees the same
        // stage on each owner, independently of the provisional flux.
        if constexpr (hasTracer && !kAder) {
            if ((what == Trace::rkFirst || what == Trace::rkSecond) && !p.state &&
                level >= start && (use.interface & (HaloUse::finer |
                    (level > start ? HaloUse::coarser : 0)))) {
                p.state = 1;
            }
        }
        return p;
    };
    auto const length = [&](Cell c, HaloUse use) -> size_t {
        auto const p = packet(c, use);
        size_t count = Grid::kFieldCount * (p.state + p.history);
        count += normals && use.interface && p.state;
        count += p.energy + p.energyHistory * (predictor ? (refinementRatio() == 2 ? 2 : 3) : 1);
        if (p.species) count += n * (p.state + first);
        if (p.speciesHistory) count += n * (spatial - first);
        return count;
    };
    auto const visit = [&](Cell c, HaloUse use, auto const &transfer) {
        auto const p = packet(c, use);
        auto &grid = grids_[c.patch];
        if constexpr (hasTracer) {
            // The far patch may see a shock outside our one-cell halo.
            // Carry its owner decision with the trace, in the same packet.
            if (normals && use.interface && p.state) {
                auto &flags = grid.shockFlags_;
                double bits = flags.empty() ? 0 : flags[c.index];
                transfer(bits);
                if (!owns(c.patch)) {
                    if (bits && flags.empty()) flags.resize(grid.np1State_[0][0].size());
                    if (!flags.empty()) flags[c.index] = static_cast<unsigned char>(bits);
                }
            }
        }
        auto const send = [&](auto &values, int modes) {
            for (auto &field : values)
                for (int m = 0; m < modes; ++m)
                    transfer(field[m][c.index]);
        };
        int const stage = what == Trace::rkFirst ? 0 : 1;
        if (n && (p.species || p.speciesHistory)) {
            auto &b = grid.species_;
            auto const plane = [&](auto &values) {
                for (size_t i = c.index; i < values.size(); i += b.cells)
                    transfer(values[i]);
            };
            if (weno && !first && what != Trace::limited) {
                if (p.species)
                    plane(weno_detail::partial(b).density);
                if (p.speciesHistory) {
                    plane(b.increments[stage].density);
                    plane(b.increments[stage].higher);
                }
            } else {
                auto &field = predictor ? b.increments[0] : p.species ? b.trial : b.increments[stage];
                plane(field.density);
                plane(field.higher);
            }
            if (first) {
                // Original means anchor extrapolated tracer fractions.
                auto &initial = b.substep ? b.previous : static_cast<species::Field&>(b);
                plane(initial.density);
                if (p.speciesHistory) plane(initial.higher);
            }
        }
        if constexpr (kAder) {
            if (predictor) {
                if (p.energyHistory) {
                    // At r=2 the only interior endpoint is the midpoint, where P1 vanishes.
                    using Basis = ader::Basis<D, order, Degree::total>;
                    constexpr int zero = Basis::average[0];
                    constexpr int two = Basis::time[Basis::time[zero].higher].higher;
                    auto &energy = grid.spaceTime_[D + 1];
                    transfer(energy[zero][c.index]);
                    if (refinementRatio() != 2) transfer(energy[Basis::time[zero].higher][c.index]);
                    transfer(energy[two][c.index]);
                } else {
                    send(grid.spaceTime_, p.state);
                }
                return;
            }
        }
        if (p.energy)
            transfer(grid.np1State_[D + 1][0][c.index]);
        else if (p.state)
            send(grid.np1State_, p.state);
        if constexpr (!kAder) {
            if (p.save && !owns(c.patch)) {
                if (p.energy) {
                    grid.nState_[D + 1][0][c.index] = grid.np1State_[D + 1][0][c.index];
                } else {
                    for (int f = 0; f < Grid::kFieldCount; ++f)
                        for (int m = 0; m < p.state; ++m)
                            grid.nState_[f][m][c.index] = grid.np1State_[f][m][c.index];
                }
            }
            if (p.history)
                send(grid.stageStates_[stage], p.history);
            else if (p.energyHistory)
                transfer(grid.stageStates_[stage][D + 1][0][c.index]);
        }
    };
    partition_->selectedHalos(length, visit, during);
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::exchangeGravityPotential(std::vector<std::vector<double>> &phi, bool endpoint) {
    if (!partition_) {
        return;
    }
    for (size_t p = 0; p < size(); ++p) {
        if (!owns(p)) {
            phi[p].resize(partition_->interfaceCount(p));
        }
    }
    // Reuse the patch trace ordering, including the compact mortar
    // indices. Idle owners participate with an empty exchange.
    // Only the midpoint potential needs the density. Balance and share
    // sweeps during thermal settlement remain one scalar per donor.
    bool weighted = false;
    if constexpr (isHelmholtz && D == 3)
        weighted = endpoint && diode_.enabled;
    partition_->template halos<distributed::HaloStencil::interfaces>(0, layout_, 1 + weighted, 0,
        [&](Cell c, bool, auto const &transfer) {
            transfer(phi[c.patch][c.index]);
            if constexpr (isHelmholtz && D == 3)
                if (weighted) transfer(grids_[c.patch].np1State_[D][0][c.index]);
        });
}

template <typename I, int D, template <typename, int> class Model>
HydroImpl<I, D, Model>::HydroImpl(int width, int levels, LayoutMode mode, int blockSize,
    Options::Grid::Omega omega, cosmology::ScaleFactor scale)
  : width_(width)
  , levels_(levels)
  , mode_(mode)
  , blockSize_(blockSize)
  , omega_(omega)
  , scale_(scale) {
    if (levels < 0 || levels > 14 || width < 2 || !fitsHierarchy<D>(width, levels)) {
        throw std::invalid_argument("AMR requires a positive base and finest width at most 32768");
    }
    checkFrame();
    reset(makeLayout<D>(width_, {}, mode_, blockSize_));
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::checkFrame() const {
    if (scale_.enabled()) {
        if (D != 3 || !hasTracer) {
            throw std::invalid_argument("grid.scale requires 3D Euler AMR");
        }
        AmrFrame::supercomovingFactors(scale_.at(0).a);
    }
    if (omega_.rotating()) {
        if constexpr (D != 3 || !hasTracer) {
            throw std::invalid_argument("Grid rotation requires 3D AMR");
        }
        solverOmega(scale_.initial);
    }
}

template <typename I, int D, template <typename, int> class Model>
Options::Grid::Omega HydroImpl<I, D, Model>::solverOmega(double a) const {
    // dtheta/ds = a² dtheta/dt. Leave room for the finest DG CFL rate,
    // including possible growth over a scale-limited synchronization step.
    double const factor = omega_.clock == RotationClock::physical ? a * a : 1;
    double const limit = std::numeric_limits<double>::max() /
        (3 * (2 * order - 1) * (width_ * refinementPower(levels_))) / (varyingRotation() ? 1.25 : 1);
    auto const component = [&](double w) {
        if (
#ifndef NDEBUG
            !std::isfinite(w) ||
#endif
            !(std::abs(static_cast<long double>(w) * factor) < limit)) {
            throw std::invalid_argument("grid.omega must give a finite AMR CFL rate");
        }
        return w * factor;
    };
    return {component(omega_.x), component(omega_.y), component(omega_.z),
        RotationClock::supercomoving};
}

template <typename I, int D, template <typename, int> class Model>
auto HydroImpl<I, D, Model>::planFor(Layout const& layout) const -> Exchange {
    if (partition_) {
        throw std::logic_error("Replace distributed AMR layouts on the synchronized console mesh");
    }
    Topology<D> topology{};
    if constexpr (isHelmholtz && D == 3)
        topology.physical.fill(diode_.enabled);
    auto index = validateLayout(layout, width_, levels_, topology);
    for (auto const& [level, box] : layout) {
        if (box.pad(1).volume() > std::numeric_limits<int>::max()) {
            throw std::invalid_argument("Padded AMR patch exceeds cell index range");
        }
        if (mode_ == LayoutMode::octree) {
            for (int d = 0; d < D; ++d) {
                if (box.span(d) != blockSize_ || box.lowerBound(d) % blockSize_) {
                    throw std::invalid_argument("Octree leaves must be aligned, fixed-size blocks");
                }
            }
        }
    }
    return Exchange(layout, width_, std::move(index), true, hasTracer || getOptions().hydro.weno());
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::reset(Layout const& layout) {
    auto plan = planFor(layout);
    speciesCount_ = 0;
    install(layout, std::move(plan));
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::restore(Layout const& layout, std::span<Fields> fields, bool advancing,
    std::span<species::Block> remapped) {
    auto plan = planFor(layout);
    if (layout.size() != fields.size()) {
        throw std::invalid_argument("Inconsistent number of checkpoint patches");
    }
    for (size_t p = 0; p < layout.size(); ++p) {
        auto const& box = layout[p].box;
        for (auto const& field : fields[p]) {
            for (auto const& mode : field) {
                if (mode.size() != size_t(box.volume())) {
                    throw std::invalid_argument("Inconsistent checkpoint patch shape");
                }
            }
        }
        if constexpr (!isHelmholtz) {
            if (advancing)
                Grid::checkRestartNodes(fields[p], box);
        }
    }
    int const count = remapped.empty() ? 0 : remapped.front().count;
    if (!remapped.empty() && (remapped.size() != layout.size() || count <= 0 || partition_)) {
        throw std::invalid_argument("Incompatible checkpoint species patches");
    }
    for (size_t p = 0; p < remapped.size(); ++p) {
        auto const& b = remapped[p];
        if (b.count != count || b.cells != size_t(layout[p].box.volume()) ||
            b.density.size() != b.cells * count ||
            b.higher.size() != b.density.size() * (Grid::kModeVolume - 1)) {
            throw std::invalid_argument("Invalid checkpoint species shape");
        }
    }
    if constexpr (isHelmholtz) {
        if (getOptions().hydro.localPlasma() && count != getOptions().hydro.species)
            throw std::invalid_argument("Missing local EOS checkpoint composition");
        species::Field empty;
        for (size_t p = 0; p < layout.size(); ++p) {
            auto& mixture = count ? static_cast<species::Field&>(remapped[p]) : empty;
            if (advancing) {
                Grid::checkPlasma(fields[p], layout[p].box, mixture, [](size_t, auto const&) {
                    throw std::runtime_error("Inadmissible hydro node in checkpoint");
                });
            } else {
                Grid::template checkPlasma<false>(fields[p], layout[p].box, mixture);
            }
        }
    }
    install(layout, std::move(plan), fields, remapped);
    speciesCount_ = count;
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::install(Layout const& layout, Exchange&& plan,
    std::span<Fields> fields, std::span<species::Block> remapped) {
    cudaBatch_ = {};
    rollback_.clear();
    corrections_.clear();
    interfaceMass_.clear();
    lastCellUpdates_ = 0;
    lastFineSteps_ = 0;
    grids_.clear();
    grids_.reserve(layout.size());
    auto const rate = omega_.rotating() && !varyingRotation() ? solverOmega(scale_.initial) : omega_;
    for (size_t p = 0; p < layout.size(); ++p) {
        auto const& [level, box] = layout[p];
        if (!owns(p)) {
            Point extent;
            extent.fill(1);
            // WENO needs all diagonal donors. The DG limiter needs only
            // the volume prefix and, for dual energy, the energy mean.
            auto const donors = partition_->ghostCount(p);
            int const volumes = getOptions().hydro.weno() ? donors : partition_->volumeCount(p);
            extent.back() = std::max(1, volumes);
            grids_.emplace_back(Region<D>(extent), 1.0 / (width_ * refinementPower(level)));
            auto &remote = grids_.back();
            // Unowned patches never advance, commit or restore an RK step.
            if constexpr (kAder) {
                remote.nState_ = {};
            } else {
                remote.stageStates_.back() = {};
            }
            if (!volumes) {
                remote.np1State_ = {};
                if constexpr (kAder) {
                    remote.spaceTime_ = {};
                } else {
                    remote.nState_ = {};
                    remote.stageStates_[0] = {};
                    remote.stageStates_[1] = {};
                }
            }
            if constexpr (hasTracer) {
                if (donors > volumes) {
                    remote.np1State_[D + 1][0].resize(donors);
                    if constexpr (kAder) {
                        using Basis = ader::Basis<D, order, Degree::total>;
                        constexpr int zero = Basis::average[0];
                        constexpr int two = Basis::time[Basis::time[zero].higher].higher;
                        auto &e = remote.spaceTime_[D + 1];
                        e[zero].resize(donors);
                        if (refinementRatio() != 2) e[Basis::time[zero].higher].resize(donors);
                        e[two].resize(donors);
                    } else {
                        remote.nState_[D + 1][0].resize(donors);
                        remote.stageStates_[0][D + 1][0].resize(donors);
                        remote.stageStates_[1][D + 1][0].resize(donors);
                    }
                }
            }
            if constexpr (D == 3 && hasTracer) {
                for (int d = 0; d < D; ++d) {
                    grids_.back().motion_.origin[d] = box.lowerBound(d);
                }
            }
        } else {
            grids_.emplace_back(box, 1.0 / (width_ * refinementPower(level)), fields.empty() ? nullptr : &fields[p]);
        }
        if (!remapped.empty()) {
            grids_.back().species_ = std::move(remapped[p]);
        }
        if constexpr (D == 3 && hasTracer) {
            grids_.back().motion_.omega = rate;
        }
    }
    exchange_ = std::move(plan);
    layout_ = layout;
    if constexpr (isHelmholtz && D == 3)
        if (diode_.enabled) indexDiode();
    speeds_.resize(size());
    faces_.clear();
}

template <typename I, int D, template <typename, int> class Model>
size_t HydroImpl<I, D, Model>::cells() const {
    size_t n = 0;
    for (auto const& patch : layout_) {
        n += patch.box.volume();
    }
    return n;
}

template <typename I, int D, template <typename, int> class Model>
std::array<double, D + 2> HydroImpl<I, D, Model>::totals() const {
    std::array<double, D + 2> result{};
    for (size_t p = 0; p < size(); ++p) {
        if (!owns(p)) {
            continue;
        }
        double const h = grids_[p].cellWidth_;
        double const volume = D == 2 ? h * h : h * h * h;
        for (size_t f = 0; f < result.size(); ++f) {
            result[f] += volume * state(p)[f][0].sum();
        }
    }
    return result;
}

// Only the face and stencil donors have storage on a non-owning rank.
template <int D, int order, bool aderStep>
static void allocateRemoteSpecies(species::Block &block, int count,
    distributed::Partition<D> const &partition, size_t p) {
    if (count <= 1)
        return;
    bool const weno = getOptions().hydro.weno();
    size_t const cells = weno ? partition.ghostCount(p) : partition.interfaceCount(p);
    if (!cells)
        return;
    constexpr int modes = kModeSize<D, order>;
    block.resize(count, cells, aderStep ? 1 : modes);
    block.remote = true;
    block.storage.resize(2 * cells);
    block.trial.resize(count, cells, aderStep && !weno ? 1 : modes);
    block.increments.resize(aderStep ? 1 : 2);
    for (auto &field : block.increments)
        field.resize(count, cells, aderStep ? kModeSize<D + 1, order> : modes);
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::initialize(Initial const& initial) {
    hostState();
    speciesCount_ = 0;
    auto const initializePatch = [&](size_t p) {
        auto const& box = region(p).box;
        Point origin;
        for (int d = 0; d < D; ++d) {
            origin[d] = box.lowerBound(d);
        }
        grids_[p].initialize(initial, origin);
        if constexpr (D == 3 && hasTracer) {
            if (scale_.initial != 1) {
                auto const factors = AmrFrame::supercomovingFactors(scale_.initial);
                auto& fields = state(p);
                for (size_t f = 0; f < factors.size(); ++f) {
                    for (auto& mode : fields[f]) {
                        mode *= factors[f];
                    }
                }
            }
        }
    };
    checkedPhase([&] {
        onOwners(initializePatch);
        if constexpr (isHelmholtz) {
            if (getOptions().hydro.localPlasma()) {
                speciesCount_ = getOptions().hydro.species;
                if (partition_ && speciesCount_ > 1)
                    for (size_t p = 0; p < size(); ++p)
                        if (!owns(p))
                            allocateRemoteSpecies<D, order, kAder>(
                                grids_[p].species_, speciesCount_, *partition_, p);
            }
        }
    });
    exchangeTraces(-1, Trace::state);
    if constexpr (hasTracer) {
        if (getOptions().hydro.weno()) {
            checkedPhase([&] { limit(0, {0, -1}); });
        } else {
            moments_.assign(size(), {});
            checkedPhase([&] { limit(0, {0, -1}, true, moments_, true); });
            restoreMoments(0, moments_);
        }
    } else {
        checkedPhase([&] { limit(0, {0, -1}); });
        onOwners([&](size_t p) {
            auto& grid = grids_[p];
            grid.enforceRealizability();
            if constexpr (isHelmholtz) {
                if (speciesCount_)
                    grid.species_.template limit<D, order, Degree::total>(
                        speciesCount_, state(p).getDensity());
            }
        });
    }
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::initializeSpecies(int count, Mixture const& mixture) {
    setSpecies(count, &mixture);
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::setSpecies(int count, Mixture const* initial) {
    hostState();
    if constexpr (isHelmholtz) {
        if (getOptions().hydro.localPlasma() && count != getOptions().hydro.species)
            throw std::invalid_argument("Species count differs from the local EOS composition");
    }
    std::vector<species::Block> next(size());
    for (size_t p = 0; p < size(); ++p) {
        auto& block = next[p];
        if (!owns(p)) {
            allocateRemoteSpecies<D, order, kAder>(block, count, *partition_, p);
            continue;
        }
        auto const& [level, box] = region(p);
        int const width = width_ * refinementPower(level);
        auto const stride = box.strides();
        block.resize(count, box.volume(), Grid::kModeVolume);
        if (!initial)
            continue;
        auto const& mixture = *initial;
        block.initialize<D, order, Degree::total>(
            grids_[p].state().getDensity(),
            [&](size_t i, auto const& xi, auto fractions) {
                if (mixture) {
                    std::array<double, D> x;
                    for (int d = 0; d < D; ++d) {
                        auto const cell = box.lowerBound(d) + i / stride[d] % box.span(d);
                        // Halving 1 + xi is exact at the reference nodes.
                        x[d] = std::fma(0.5, 1 + xi[d], double(cell)) / width;
                    }
                    mixture(x, fractions);
                } else {
                    species::bands(box.lowerBound(0) + int(i / stride[0]), width, fractions);
                }
            },
            !mixture);
    }
    for (size_t p = 0; p < size(); ++p) {
        grids_[p].species_ = std::move(next[p]);
    }
    speciesCount_ = count;
}

// Only the two means used by the tagging indicator cross an owner boundary.
// The interface prefix uses the same compact indices as visitNeighbors.
template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::exchangeTagFields() {
    for (size_t p = 0; p < size(); ++p) {
        if (owns(p)) continue;
        size_t const n = partition_->interfaceCount(p);
        for (int f : {D, D + 1}) {
            auto &mean = state(p)[f][0];
            if (mean.size() < n) mean.resize(n);
        }
    }
    partition_->template halos<distributed::HaloStencil::interfaces>(0, layout_, 2, 0,
        [&](Cell c, bool, auto const &transfer) {
            for (int f : {D, D + 1}) transfer(state(c.patch)[f][0][c.index]);
        });
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::checkOwnedRestart(bool advancing) {
    for (size_t p = 0; p < size(); ++p) {
        if (!owns(p)) continue;
        auto const &box = region(p).box;
        if constexpr (isHelmholtz) {
            auto &parts = grids_[p].species_;
            if (advancing) {
                Grid::checkPlasma(state(p), box, parts, [](size_t, auto const &) {
                    throw std::runtime_error("Inadmissible hydro node in checkpoint");
                });
            } else {
                Grid::template checkPlasma<false>(state(p), box, parts);
            }
        } else if (advancing) {
            Grid::checkRestartNodes(state(p), box);
        }
    }
}

// Reconstruct before packing any modes. The sender cannot assume that
// checkpointed polynomials are current in a finite-volume run.
template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::prepareProjection() {
    if (getOptions().hydro.weno()) {
        exchangeTraces(-1, Trace::state);
        checkedPhase([&] {
            limit(0, {0, -1});
            if constexpr (isHelmholtz)
                onOwners([&](size_t p) { grids_[p].enforceRealizability(); });
        });
    }
}

template <typename I, int D, template <typename, int> class Model>
bool HydroImpl<I, D, Model>::projectOwners(HydroImpl &next, Donor const &remote) {
    bool const weno = getOptions().hydro.weno();
    std::vector<Fields> fields(next.size());
    std::vector<Moments> removed(hasTracer && !weno ? next.size() : 0);
    checkedPhase([&] {
        next.onOwners([&](size_t p) {
            auto const &[level, box] = next.region(p);
            auto &out = fields[p] = std::move(next.state(p));
            Moments loss;
            forEach(box, [&](Point x) {
                size_t const i = box.flatten(x);
                auto const values = sample(level, x, &loss, &remote);
                for (int s = 0; s < speciesCount_; ++s)
                    next.speciesField(p).store(s, i, speciesCount_ == 1 ?
                        values[D] : sampleSpecies(level, x, s, &remote));
                for (int f = 0; f < Grid::kFieldCount; ++f)
                    cell_simd::store(out[f], i, values[f]);
            });
            if constexpr (hasTracer)
                if (!weno) removed[p] = loss;
        });
    });
    if constexpr (hasTracer)
        if (!weno && !next.correctRemap(next.layout_, fields, removed)) return false;
    auto const limitSpecies = [&](size_t p) {
        if (speciesCount_)
            next.speciesField(p).template limit<D, order, Degree::total>(
                speciesCount_, next.state(p).getDensity());
    };
    checkedPhase([&] {
        next.onOwners([&](size_t p) {
            next.state(p) = std::move(fields[p]);
            limitSpecies(p);
            if constexpr (isHelmholtz)
                if (getOptions().hydro.localPlasma())
                    Grid::checkPlasma(next.state(p), next.region(p).box, next.grids_[p].species_);
        });
    });
    if (weno) {
        next.exchangeTraces(-1, Trace::state);
        checkedPhase([&] {
            next.limit(0, {0, -1});
            next.onOwners([&](size_t p) {
                limitSpecies(p);
                if constexpr (isHelmholtz)
                    next.grids_[p].enforceRealizability();
            });
        });
    }
    return true;
}

// A new patch can straddle several old patches, or a feature can disappear
// from several levels at once. Only regridding needs the recursive projection.
template <typename I, int D, template <typename, int> class Model>
typename HydroImpl<I, D, Model>::Modes HydroImpl<I, D, Model>::sample(
    int level, Point x, Moments* removed, Donor const *remote) const {
    auto const [p, i] = exchange_.locate(layout_, level, x);
    auto const source = region(p).level;
    Modes result{};
    if (source > level) {
        for (int c = 0; c < refinementPower(D); ++c) {
            auto const fine = sample(level + 1, childPoint(x, c), nullptr, remote);
            for (int f = 0; f < Grid::kFieldCount; ++f) {
                auto const term = restrictChild<D, order>(fine[f], c);
                for (int m = 0; m < Grid::kModeVolume; ++m) {
                    result[f][m] += term[m];
                }
            }
        }
        // Bound only the final parent projection. Defer any moment
        // redistribution until the entire new layout is available.
        if (removed) {
            typename Grid::template State<double> mean;
            for (int f = 0; f < Grid::kFieldCount; ++f) {
                mean[f] = result[f][0];
            }
            double const theta = [&] {
                if constexpr (isHelmholtz) {
                    auto const plasma = stellar_eos::projectPlasma<double, 1>(
                        [&](int s) {
                            return std::array{speciesCount_ == 1 ? mean.getDensity() :
                                sampleSpecies(level, x, s, remote)[0]};
                        });
                    return Grid::positiveScale(mean, result, plasma[0]);
                } else {
                    return Grid::positiveScale(mean, result);
                }
            }();
            if constexpr (hasTracer) {
                if (theta < 1) {
                    removed->accumulateLoss([&](int f, int m) { return (1 - theta) * result[f][m]; });
                }
            }
            for (auto& field : result) {
                for (int m = 1; m < Grid::kModeVolume; ++m) {
                    field[m] *= theta;
                }
            }
        }
    } else {
        if (remote && !owns(p)) {
            auto const *values = (*remote)(p, i);
            for (auto &field : result) {
                std::copy_n(values, field.size(), field.begin());
                values += field.size();
            }
        } else {
            for (int f = 0; f < Grid::kFieldCount; ++f)
                result[f] = cell_simd::load<double>(state(p)[f], i);
        }
        for (int l = source + 1; l <= level; ++l) {
            Point descendant = x;
            for (int& coord : descendant) {
                coord /= refinementPower(level - l);
            }
            int const c = childIndex(descendant);
            for (auto& field : result) {
                field = prolong<D, order>(field, c);
            }
        }
    }
    return result;
}

// Project each partial density with the same Legendre operators as the
// fluid. This includes jumps between layouts separated by several levels.
template <typename I, int D, template <typename, int> class Model>
auto HydroImpl<I, D, Model>::sampleSpecies(
    int level, Point x, int s, Donor const *remote) const -> Partial {
    auto const [p, i] = exchange_.locate(layout_, level, x);
    int const source = region(p).level;
    Partial result{};
    if (source > level) {
        for (int c = 0; c < refinementPower(D); ++c) {
            auto const term =
                restrictChild<D, order>(sampleSpecies(level + 1, childPoint(x, c), s, remote), c);
            for (int m = 0; m < Grid::kModeVolume; ++m)
                result[m] += term[m];
        }
    } else {
        if (remote && !owns(p)) {
            auto const *values = (*remote)(p, i) + (Grid::kFieldCount + s) * Grid::kModeVolume;
            std::copy_n(values, result.size(), result.begin());
        } else {
            result = grids_[p].species_.template load<double, Grid::kModeVolume>(s, i);
        }
        for (int l = source + 1; l <= level; ++l) {
            Point desc = x;
            for (int& coord : desc)
                coord /= refinementPower(level - l);
            result = prolong<D, order>(result, childIndex(desc));
        }
    }
    return result;
}

template <typename I, int D, template <typename, int> class Model>
bool HydroImpl<I, D, Model>::correctRemap(Layout const &layout, std::span<Fields> fields,
    std::span<Moments> removed) requires(hasTracer)
{
    // Restriction is exact for linear tests. Only clipped parents can
    // lose a moment. Keep the old mesh intact until the repair is feasible.
    bool const lost = std::ranges::any_of(removed, &Moments::changed);
    if (!(partition_ ? distributed::maximum({double(lost), 0, 0, 0})[0] : lost)) {
        return true;
    }
    using Weights = std::array<std::array<std::valarray<double>, 1>, 2>;
    std::vector<Weights> weights(layout.size());
    forPatches(layout.size(), [&](size_t p) {
        if (partition_ && !owns(p)) return;
        auto const &box = layout[p].box;
        for (auto &w : weights[p]) {
            w[0].resize(box.volume());
        }
        auto const &u = fields[p];
        forEachSimd<double>(box, [&]<typename V>(auto const &x) {
            size_t const i = box.flatten(x);
            typename Grid::template State<V> mean;
            for (int d = 0; d < D + 2; ++d) {
                mean[d] = cell_simd::load<V>(u[d][0], i);
            }
            auto const minimum = [&](int f) {
                return Grid::bernsteinMinimum(cell_simd::load<V>(u[f], i));
            };
            removed[p].capacity(weights[p], i, mean, minimum(D), minimum(D + 1),
                Grid::densityFraction());
        });
    });
    Moments total;
    auto const weighted = [&](size_t p) {
        double const h = 1. / (width_ * refinementPower(layout[p].level));
        Moments part;
        part.add(removed[p], h * Moments::volume(h));
        return part.sums;
    };
    if (partition_) {
        total.sums = distributed::sumPatches<double, total.sums.size()>(
            *this, distributed::sites(), weighted, [&](size_t bytes) {
                partition_->bytes += bytes;
                ++partition_->packets;
            });
    } else {
        for (size_t p = 0; p < layout.size(); ++p) {
            double const h = 1. / (width_ * refinementPower(layout[p].level));
            total.add(removed[p], h * Moments::volume(h));
        }
    }
    typename Moments::Projection projection;
    if (!total.changed()) {
        return true;
    }
    if (!total.project(projection)) {
        return false;
    }
    forPatches(layout.size(), [&](size_t p) {
        if (partition_ && !owns(p)) return;
        auto const &box = layout[p].box;
        forEachSimd<double>(box, [&]<typename V>(auto const &x) {
            projection.template apply<V>(fields[p], weights[p], box.flatten(x));
        });
    });
    return true;
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::regrid(Layout const& layout) {
    if (!tryRegrid(layout)) {
        throw std::domain_error("Coarsening cannot preserve Euler moments within positivity bounds");
    }
}

template <typename I, int D, template <typename, int> class Model>
bool HydroImpl<I, D, Model>::tryRegrid(Layout const &layout) {
    hostState();
    auto plan = planFor(layout);
    bool const weno = getOptions().hydro.weno();
    if (weno) {
        // A checkpoint or external source may have changed only the averages.
        // Reconstruct before sampling children on the proposed finer mesh.
        limit(0, {0, -1});
        if constexpr (isHelmholtz)
            onOwners([&](size_t p) { grids_[p].enforceRealizability(); });
    }
    // Stage only the new solution. Release old RK storage before allocating
    // the new stages. A pure DG repartition copies all modes exactly.
    std::vector<Fields> remapped(layout.size());
    std::vector<species::Block> partial(speciesCount_ ? layout.size() : 0);
    if constexpr (hasTracer) {
        if (!weno)
            moments_.assign(layout.size(), {});
    }
    forPatches(layout.size(), [&](size_t p) {
        auto const &[level, box] = layout[p];
        auto &out = remapped[p];
        out = Grid::createSubgrid(box.volume());
        if (speciesCount_)
            partial[p].resize(speciesCount_, box.volume(), Grid::kModeVolume);
        Moments removed;
        forEach(box, [&](Point x) {
            size_t const i = box.flatten(x);
            auto const values = sample(level, x, &removed);
            for (int s = 0; s < speciesCount_; ++s)
                partial[p].store(s, i, speciesCount_ == 1 ? values[D] : sampleSpecies(level, x, s));
            for (int f = 0; f < Grid::kFieldCount; ++f) {
                cell_simd::store(out[f], i, values[f]);
            }
        });
        if constexpr (hasTracer) {
            if (!weno)
                moments_[p] = removed;
        }
    });
    if constexpr (hasTracer) {
        if (!weno && !correctRemap(layout, remapped, moments_)) {
            return false;
        }
    }
    if (speciesCount_) {
        for (size_t p = 0; p < layout.size(); ++p)
            partial[p].limit<D, order, Degree::total>(speciesCount_, remapped[p].getDensity());
    }
    if constexpr (isHelmholtz) {
        if (getOptions().hydro.localPlasma()) {
            for (size_t p = 0; p < layout.size(); ++p)
                Grid::checkPlasma(remapped[p], layout[p].box, partial[p]);
        }
    }
    install(layout, std::move(plan), remapped, partial);
    if (weno) {
        // The conservative transfer chose the new averages. Regenerate
        // the polynomial cache, including for consecutive regrids.
        limit(0, {0, -1});
        onOwners([&](size_t p) {
            auto &grid = grids_[p];
            if (speciesCount_)
                grid.species_.template limit<D, order, Degree::total>(
                    speciesCount_, state(p).getDensity());
            if constexpr (isHelmholtz)
                grid.enforceRealizability();
        });
    }
    return true;
}

template <typename I, int D, template <typename, int> class Model>
bool HydroImpl<I, D, Model>::adapt(double threshold) {
    return applyTaggedLayout(taggedLayout(threshold));
}

template <typename I, int D, template <typename, int> class Model>
auto HydroImpl<I, D, Model>::taggedLayout(double threshold) const -> Layout {
    if (partition_) {
        throw std::logic_error("Adapt distributed AMR on the synchronized console mesh");
    }
    if (levels_ == 0) {
        return {};
    }
    if (!(threshold > 0 && std::isfinite(threshold))) {
        throw std::invalid_argument("AMR threshold must be finite and positive");
    }
    std::vector<std::vector<Point>> tags(levels_);
    auto const tag = [&](Cell cell, bool refine) {
        auto const& [level, box] = region(cell.patch);
        Point x;
        int i = cell.index;
        for (int d = D - 1; d >= 0; --d) {
            int const n = int(box.span(d));
            x[d] = box.lowerBound(d) + i % n;
            i /= n;
        }
        // Keep existing refinement for weaker jumps than those that trigger it.
        if (level > 0) {
            tags[level - 1].push_back(parent(x));
        }
        if (refine && level < levels_) {
            tags[level].push_back(x);
        }
    };
    auto const compare = [&](Cell a, Cell b) {
        auto const& u = state(a.patch);
        auto const& v = state(b.patch);
        auto const jump = [&](double l, double r) { return std::abs(r - l) / std::max(l, r); };
        double const indicator =
            std::max(jump(u.getDensity()[0][a.index], v.getDensity()[0][b.index]),
                jump(u.getEnergy()[0][a.index], v.getEnergy()[0][b.index]));
        if (indicator >= 0.5 * threshold) {
            tag(a, indicator >= threshold);
            tag(b, indicator >= threshold);
        }
    };
    visitNeighbors(compare);
    auto next = makeLayout<D>(width_, std::move(tags), mode_, blockSize_, spatialIndex().topology());
    if (std::equal(layout_.begin(), layout_.end(), next.begin(), next.end(),
            [](auto const& a, auto const& b) { return a.level == b.level && a.box == b.box; })) {
        return {};
    }
    return next;
}

}    // namespace amr
