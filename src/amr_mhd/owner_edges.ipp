// Included inside namespace amr by amr_mhd.cpp.
// Interior edges need no mortar fluxes. Finish them inside the patch
// action, before imported donor rows or interpatch solves can contribute.
template <int D, int N>
void MHD<D, N>::interiorElectric(int p) {
    auto const &box = region(p).box;
    auto const stride = box.strides();
    for (int i = 0; i < D; ++i)
        for (int j = i + 1; j < D; ++j) {
            int const a = stride[i], b = stride[j];
            std::array<int, 4> slot;
            for (int q = 0; q < 4; ++q)
                slot[q] = Basis::index(i, j, N * (q & 1), N * (q >> 1));
            forEach(box.shrink(i, {1, 0}).shrink(j, {1, 0}), [&](Point const &x) {
                int const c = box.flatten(x);
                std::array<int, 4> const cells{c, c - a, c - b, c - a - b};
                std::array<double, Basis::depth> line{};
                for (int q = 0; q < 4; ++q)
                    for (int k = 0; k < Basis::depth; ++k)
                        line[k] += 0.25 * emf_[p][cells[q]][slot[q] + k];
                std::copy(line.begin(), line.end(), emf_[p][c].begin() + slot[0]);
            });
        }
}

// Send only quadrant zero for a fused interior edge. Walk the remaining
// contiguous rows in basis order on both ends. All four partial traces
// are still needed at patch boundaries, including a periodic wrap.
template <int D, int N>
void MHD<D, N>::electricRows(size_t p, auto &patch, auto const &visit) const {
    auto const &box = region(p).box;
    forEach(box, [&](Point const &x) {
        auto cell = std::span(patch[box.flatten(x)]);
        size_t pos = 0;
        auto const skip = [&](size_t slot) {
            visit(cell.subspan(pos, slot - pos));
            pos = slot + Basis::depth;
        };
        for (int i = 0; i < D; ++i)
            for (int j = i + 1; j < D; ++j) {
                bool const highI = x[i] + 1 < box.upperBound(i);
                bool const highJ = x[j] + 1 < box.upperBound(j);
                if (x[i] > box.lowerBound(i) && highJ)
                    skip(Basis::index(i, j, 0, N));
                if (highI && x[j] > box.lowerBound(j))
                    skip(Basis::index(i, j, N, 0));
                if (highI && highJ)
                    skip(Basis::index(i, j, N, N));
            }
        if (pos < cell.size())
            visit(cell.subspan(pos));
    });
}

// One circulation per edge, including split lines (Stone et al. 2020,
// Fig. 7, doi:10.3847/1538-4365/ab929b). Keep the original DG restriction,
// quadrants, child order and fine clock. The first coarsest active incident
// patch owns the sum. Waiting rings without an active cell stay local.
template <int D, int N>
void MHD<D, N>::synchronizeElectric(Workspace &work, int first, int last) {
    if (owners_.empty()) {
        synchronize(emf_, TraceAction::electric);
        if (work.checks && work.checks->inspectElectric)
            work.checks->inspectElectric(emf_);
        return;
    }
    using Line = std::array<double, Basis::depth>;
    auto const scatter = [&](size_t start, Line const &common) {
        for (int q = 0; q < 4;) {
            auto const &e = edges_[start++];
            auto line = common;
            if constexpr (D == 3)
                if (e.half >= 0)
                    line = prolong<1, N>(line, e.half);
            auto &dst = emf_[e.cell.patch][e.cell.index];
            std::copy(line.begin(), line.end(), dst.begin() + e.slot);
            q += e.completesQuadrant();
        }
    };
    std::vector<distributed::ElectricJob> jobs(ownerSites_);
    std::vector<std::vector<size_t>> starts(ownerSites_);
    for (size_t end = 0; end < edges_.size();) {
        size_t const start = end;
        Cell const origin = edges_[start].cell;
        int const level = region(origin.patch).level;
        int lowest = levels_ + 1;
        size_t peer = 0;
        unsigned char split = 0;
        bool same = true, mixed = false, cross = false;
        for (int q = 0; q < 4;) {
            auto const &e = edges_[end++];
            int const p = e.cell.patch, l = region(p).level;
            same &= p == origin.patch;
            mixed |= l != level;
            cross |= owners_[p] != owners_[origin.patch];
            if (first <= l && l <= last && l < lowest) {
                lowest = l;
                peer = owners_[p];
            }
            if constexpr (D == 3)
                if (e.half >= 0)
                    split |= 1u << q;
            q += e.completesQuadrant();
        }
        // A periodic wrap can have the same patch on both sides. Only
        // strict predecessors along both transverse axes were fused.
        if (peer && same && edges_[start + 1].cell.index < origin.index &&
            edges_[start + 2].cell.index < origin.index) {
            Line common;
            auto const &src = emf_[origin.patch][origin.index];
            std::copy_n(src.begin() + edges_[start].slot, Basis::depth, common.begin());
            scatter(start, common);
            ++traffic_.interiorEdges;
            continue;
        }
        if (peer) {
            auto &job = jobs[peer];
            job.ratio = refinementRatio();
            starts[peer].push_back(start);
            if constexpr (D == 3)
                job.split.push_back(split);
            ++traffic_.boundaryEdges;
            traffic_.mixedEdges += mixed;
            traffic_.crossEdges += cross;
            traffic_.crossMixedEdges += cross && mixed;
        }
        Line common{};
        for (size_t pos = start; pos < end; ++pos) {
            auto const &e = edges_[pos];
            auto const src = emf_[e.cell.patch][e.cell.index].begin() + e.slot;
            if (peer) {
                auto &data = jobs[peer].data;
                data.insert(data.end(), src, src + Basis::depth);
            } else {
                Line term;
                std::copy_n(src, Basis::depth, term.begin());
                if constexpr (D == 3)
                    if (e.half >= 0)
                        term = restrictChild<1, N>(term, e.half);
                for (int k = 0; k < Basis::depth; ++k)
                    common[k] += 0.25 * term[k];
            }
        }
        if (!peer)
            scatter(start, common);
    }

    auto const replies = work.checks && work.checks->exchange ?
        work.checks->exchange(std::move(jobs), traffic_) :
        distributed::electricBatches(std::move(jobs), traffic_);
    if (replies.size() != ownerSites_)
        throw std::runtime_error("Missing MHD electric owner");
    for (size_t peer = 0; peer < ownerSites_; ++peer) {
        auto const &data = replies[peer];
        if (data.empty() && !starts[peer].empty())
            throw BadState{};
        if (data.size() != starts[peer].size() * Basis::depth)
            throw std::runtime_error("Incorrect MHD electric reply size");
        auto src = data.begin();
        for (size_t start : starts[peer]) {
            Line common;
            std::copy_n(src, Basis::depth, common.begin());
            src += Basis::depth;
            scatter(start, common);
        }
    }
    // Impose the full parent trace only after every shared sum is final.
    synchronize(emf_, TraceAction::hanging);
    if (work.checks && work.checks->inspectElectric)
        work.checks->inspectElectric(emf_);
}
