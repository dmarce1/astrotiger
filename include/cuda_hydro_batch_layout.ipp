// Build the cell, face and exchange layout in the hydro::Batch constructor.

    Batch(auto const& layout, auto const& interfaces, int start, int width,
        Options::Grid::Omega omega, bool hllc, auto const& stepSize,
        double uniformSpacing = 0, TransverseShocks<D> const* shocks = nullptr,
        std::span<typename amr::ExchangePlanD<D>::Halo const> halos = {}, bool subcycle = false,
        bool ader = false, amr::distributed::Partition<D> const *partition = nullptr, int species = 0)
      : partitioned_(partition != nullptr), width_(width), coarsest_(subcycle ? start : -1) {
        if (partition && ((!subcycle && start != -1) || halos.size() != layout.size()))
            throw std::invalid_argument("A CUDA partition requires the entire local exchange plan");
        if (std::size(interfaces) > std::numeric_limits<int>::max())
            throw std::length_error("Too many CUDA hydro interfaces");
        std::size_t count = 0, imported = 0;
        for (std::size_t p = 0; p < layout.size(); ++p) {
            auto const &patch = layout[p];
            if (subcycle && (patch.level < start || patch.level >= int(prefix_.size())))
                throw std::invalid_argument("CUDA subcycling requires all occupied AMR levels");
            if (patch.level >= start) {
                if (partition && !partition->owns(p))
                    imported += partition->volumeCount(p);
                else
                    count += patch.box.volume();
            }
        }
        // Distributed dispatch has already agreed on a common backend.
        if (!count || count + imported > std::numeric_limits<int>::max() ||
            (!partition && !enabled(count * std::max(1, species)))) {
            return;
        }
        auto const& options = getOptions().hydro;
        count_ = count;
        ordinal_ = deviceIndex();
        gamma_ = options.gamma;
        pressureSwitch_ = options.dualEnergy.pressureSwitch;
        fuShuThreshold_ = options.fuShuThreshold;
        Parameters const params{relativistic ? options.gamma : EulerStateHLLC<double, D>::kGamma,
            pressureSwitch_, {omega.x, omega.y, omega.z}, omega.rotating(), hllc, fuShuThreshold_};
        CellMetrics metrics;
        std::vector<Cell<D>> cells(count + imported);
        offset_.resize(layout.size(), -1);
        // Fine levels occupy a contiguous prefix. The suffix stays on the
        // device while a fine step reads the waiting parent's predictor.
        std::array<int, 15> next{};
        auto const slot = [&](int l) { return subcycle ? l : 0; };
        for (std::size_t p = 0; p < layout.size(); ++p) {
            auto const &patch = layout[p];
            if (patch.level >= start && (!partition || partition->owns(p)))
                prefix_[slot(patch.level)].cells += int(patch.box.volume());
        }
        for (int l = 13; l >= 0; --l) {
            next[l] = prefix_[l + 1].cells;
            prefix_[l].cells += next[l];
        }
        for (std::size_t p = 0; p < layout.size(); ++p) {
            auto const& [level, box] = layout[p];
            if (level < start || (partition && !partition->owns(p))) {
                continue;
            }
            offset_[p] = next[slot(level)];
            double const h = uniformSpacing ? uniformSpacing : 1.0 / (width << level);
            dt_ = stepSize(level);
            auto const *metric = metrics.get(h, 2 * dt_ / h, slot(level));
            auto const strides = box.strides();
            forEach(box, [&](auto const& x) {
                int const i = offset_[p] + int(box.flatten(x));
                auto& cell = cells[i];
                for (int d = 0; d < D; ++d) {
                    int const seam = uniformSpacing ? int((width - 1) * strides[d]) : 0;
                    cell.low[d] = x[d] > box.lowerBound(d) ? i - strides[d]
                        : uniformSpacing ? i + seam : -1;
                    cell.high[d] = x[d] + 1 < box.upperBound(d) ? i + strides[d]
                        : uniformSpacing ? i - seam : -1;
                    if (shocks && shocks->template face<double>(i, d)) {
                        cell.transverse |= 1u << d;
                        hadShocks_ = true;
                    }
                }
                cell.metric = metric;
                cell.rotationSlot = slot(level);
                if constexpr (D == 3) {
                    for (int d = 0; d < 3; ++d)
                        cell.lattice.set(d, x[d]);
                }
            });
            next[slot(level)] += int(box.volume());
        }
        if (partition) {
            int end = int(count);
            for (int l = subcycle ? 14 : 0; l >= 0; --l) {
                for (int p = 0; p < int(layout.size()); ++p) {
                    auto const &[level, box] = layout[p];
                    int const n = partition->volumeCount(p);
                    if (slot(level) != l || !n) continue;
                    offset_[p] = end;
                    remotePatches_.push_back(p);
                    auto const *metric = metrics.get(1.0 / (width << level), 0., l, true);
                    for (int i = 0; i < n; ++i) {
                        auto &cell = cells[end++];
                        // A remote left cell may supply a positive face to
                        // this rank. It never receives a volume or lift.
                        for (int d = 0; d < D; ++d)
                            cell.low[d] = cell.high[d] = -1;
                        cell.rotationSlot = l;
                        cell.metric = metric;
                        if constexpr (D == 3) {
                            cell.lattice.absent = !omega.rotating();
                            if (omega.rotating()) {
                                int j = partition->donorIndex({p, i});
                                for (int d = D - 1; d >= 0; --d) {
                                    int const x = box.lowerBound(d) + j % box.span(d);
                                    j /= box.span(d);
                                    cell.lattice.set(d, x);
                                }
                            }
                        }
                    }
                }
                prefix_[l].imports = end - int(count);
            }
        }
        // Mark unique cells in place before assigning the one-based slots.
        constexpr int history = 1, publish = 2;
        for (auto const &face : interfaces) {
            if (offset_[face.left.patch] < 0 || offset_[face.right.patch] < 0)
                continue;
            int const l = offset_[face.left.patch] + face.left.index;
            int const r = offset_[face.right.patch] + face.right.index;
            if (face.half < 0) {
                cells[l].high[face.axis] = r;
                cells[r].low[face.axis] = l;
            } else {
                int const left = layout[face.left.patch].level;
                int const right = layout[face.right.patch].level;
                ++prefix_[slot(std::max(left, right))].faces;
                if (subcycle) {
                    // RK predicts each donor. ADER exports only the parent
                    // polynomials still needed by the host limiter.
                    if (!ader || left < right) cells[l].mortar = history;
                    if (!ader || right < left) cells[r].mortar = history;
                }
            }
        }
        std::vector<Donors<D>> sources;
        if ((!halos.empty() && (subcycle || start < 0)) && !uniformSpacing) {
            // Recipient prefixes follow the same fine-first order as cells.
            // Their donors may live in a waiting parent's suffix.
            for (int l = subcycle ? 14 : 0; l >= 0; --l) {
                for (std::size_t p = 0; p < layout.size(); ++p) {
                    if (slot(layout[p].level) != l) continue;
                    auto const &box = layout[p].box;
                    for (int d = 0; d < D; ++d) {
                        for (auto const &g : halos[p].faces[d]) {
                            if (g.child < 0 && g.count == 1)
                                continue;
                            auto x = g.point(box.pad(1));
                            bool const high = x[d] == box.upperBound(d);
                            x[d] += high ? -1 : 1;
                            auto &cell = cells[offset_[p] + box.flatten(x)];
                            if (sources.size() >= std::numeric_limits<int>::max())
                                throw std::length_error("Too many CUDA hydro ghosts");
                            (high ? cell.high[d] : cell.low[d]) = -1 - int(sources.size());
                            auto &source = sources.emplace_back();
                            source.child = g.child;
                            for (int j = 0; j < g.count; ++j) {
                                auto const [patch, i] = halos[p].donor(g, j);
                                source.cell[j] = offset_[patch] + i;
                                // Restriction can also read fine siblings that
                                // have no subface of their own.
                                if (subcycle && !ader)
                                    cells[source.cell[j]].mortar = history;
                            }
                        }
                    }
                }
                prefix_[l].ghosts = int(sources.size());
            }
        } else if (!uniformSpacing) {
            for (auto const &cell : cells)
                for (int d = 0; d < D; ++d)
                    complete_ &= cell.low[d] >= 0 && cell.high[d] >= 0;
        }
        if (subcycle && (ader || (!partition && !relativistic)) && !halos.empty()) {
            // The entropy stencil can also request a waiting coarse cell
            // across a fine edge or corner, without sharing a face.
            for (std::size_t p = 0; p < layout.size(); ++p) {
                for (auto const &g : halos[p].corners) {
                    auto const [q, i] = g.first;
                    if (offset_[q] >= 0 && (!partition || partition->owns(q)) && layout[q].level < layout[p].level)
                        cells[offset_[q] + i].mortar = history;
                }
            }
        }
        std::vector<int> indices;
        if (partition) {
            // A cell can be requested by more than one peer. Reuse the
            // topology as a temporary mark, without a per-cell host bitmap.
            partition->forEachExport([&](amr::Cell c) {
                cells[offset_[c.patch] + c.index].mortar |= publish;
            });
        }
        if (subcycle || partition) {
            for (int l = subcycle ? 14 : 0; l >= 0; --l) {
                for (int p = 0; p < int(layout.size()); ++p) {
                    if (slot(layout[p].level) != l || offset_[p] < 0) continue;
                    bool const remote = partition && !partition->owns(p);
                    int const n = remote ? partition->volumeCount(p) : int(layout[p].box.volume());
                    for (int i = 0; i < n; ++i) {
                        auto &mark = cells[offset_[p] + i].mortar;
                        if (!mark) continue;
                        if (remote) {
                            if (!ader) remoteHistory_.push_back({p, i});
                            mark = 0;
                            continue;
                        }
                        if (!ader && (mark & publish)) {
                            exports_.push_back({p, i});
                            indices.push_back(offset_[p] + i);
                            if (!(mark & history)) {
                                mark = 0;
                                continue;
                            }
                        }
                        boundary_.push_back({p, i});
                        mark = int(boundary_.size());
                    }
                }
                prefix_[l].boundary = int(boundary_.size());
                prefix_[l].history = int(remoteHistory_.size());
                prefix_[l].exports = int(exports_.size());
            }
            for (int j = 0; j < int(remoteHistory_.size()); ++j) {
                auto const [p, i] = remoteHistory_[j];
                cells[offset_[p] + i].mortar = int(boundary_.size()) + j + 1;
            }
        }
        device_ = Device<D, relativistic>::create(basis<D>(), cells.data(), int(cells.size()),
            metrics, params, !relativistic && hllc && !uniformSpacing && !partition && complete_);
        if (!indices.empty()) device_->configureExports(indices.data(), int(indices.size()));
        if (!sources.empty())
            device_->configureGhosts(sources.data(), int(sources.size()));
        for (int l = 13; l >= 0; --l)
            prefix_[l].faces += prefix_[l + 1].faces;
        if (prefix_[0].faces) {
            std::vector<Mortar> faces(prefix_[0].faces);
            auto index = mortarIndex(subcycle);
            for (auto const &face : interfaces) {
                if (face.half < 0 || offset_[face.left.patch] < 0 || offset_[face.right.patch] < 0)
                    continue;
                int const l = offset_[face.left.patch] + face.left.index;
                int const r = offset_[face.right.patch] + face.right.index;
                int const left = layout[face.left.patch].level;
                int const right = layout[face.right.patch].level;
                bool const coarseLeft = left < right;
                faces[index(left, right)] = {
                    coarseLeft ? r : l, coarseLeft ? l : r, -1, -1,
                    static_cast<unsigned char>(face.axis), static_cast<unsigned char>(face.half),
                    static_cast<unsigned char>(coarseLeft)};
            }
            // Use the already uploaded topology as scratch for row heads.
            // Build in reverse interface order for deterministic accumulation.
            std::vector<MortarRow> rows;
            for (auto &c : cells) c.low[0] = -1;
            for (int j = int(faces.size()) - 1; j >= 0; --j) {
                auto &m = faces[j];
                m.nextFine = cells[m.fine].low[0];
                m.nextCoarse = cells[m.coarse].low[0];
                cells[m.fine].low[0] = cells[m.coarse].low[0] = j;
            }
            for (int i = 0; i < int(count); ++i)
                if (cells[i].low[0] >= 0 || (subcycle && !ader && cells[i].mortar))
                    rows.push_back({i, cells[i].low[0]});
            // An active fine cell can touch a waiting parent one level down.
            // No row below that level participates in the current tick.
            prefix_[0].rows = int(rows.size());
            if (subcycle) {
                for (int l = 1; l < int(prefix_.size()); ++l) {
                    auto const end = prefix_[l - 1].cells;
                    prefix_[l].rows = int(std::lower_bound(rows.begin(), rows.end(), end,
                        [](MortarRow row, int cell) { return row.cell < cell; }) - rows.begin());
                }
            }
            device_->configureMortars(mortarBasis<D>(), faces.data(), int(faces.size()),
                rows.data(), int(rows.size()));
        }
        step_ = {int(count), int(count), prefix_[0].faces, -1, prefix_[0].rows};
        if (subcycle) dt_ = stepSize(start);
        if (partition) {
            boundaryCount_ = prefix_[0].boundary;
            step_.owned = int(count_);
            step_.imports = prefix_[0].imports;
            device_->select(step_);
        }
        packed_ = std::make_unique_for_overwrite<State[]>(count + imported);
    }
