// The first active incident patch owns the solve. A waiting CT ring with
// neither patch active still supplies its original edge-only contribution.
// Included inside namespace amr by amr_mhd.cpp.

template <int D, int N>
size_t MHD<D, N>::faceOwner(FacePlan const &plan, Interface const &face) const {
    for (int p : {face.left.patch, face.right.patch}) {
        int const l = region(p).level;
        if (l >= plan.first && l <= plan.last)
            return owners_[p];
    }
    return 0;
}

template <int D, int N>
void MHD<D, N>::planFaces(FacePlan &plan, std::vector<distributed::MagneticJob> &jobs,
    int first, int last, int tick) {
    if (!ct_ && tick >= 0 && lastFineSteps_ > 1)
        first = firstActiveLevel(tick, first, last);
    if (plan.first != first || plan.last != last) {
        plan.first = first;
        plan.last = last;
        plan.token = distributed::nextMeshToken();
        plan.counts.assign(jobs.size(), 0);
        plan.donors.clear();
        plan.donors.resize(jobs.size());
        std::vector<int> slot(size(), -1), next(jobs.size());
        for (size_t p = 0; p < size(); ++p) {
            int const l = region(p).level;
            if (l >= first && l <= last)
                slot[p] = next[owners_[p]]++;
        }
        // Pack each missing cell once per destination even when it serves
        // many subfaces. Cell ordinals within each level follow first use.
        std::vector<std::unordered_map<std::uint64_t, int>> seen(jobs.size());
        std::vector<std::array<int, 15>> counts(jobs.size());
        for (auto const &f : plan_.interfaces) {
            size_t const peer = faceOwner(plan, f);
            if (!peer)
                continue;
            auto const encode = [&](Cell c) -> Cell {
                if (owners_[c.patch] == peer && slot[c.patch] >= 0)
                    return {slot[c.patch], c.index};
                int const l = region(c.patch).level;
                auto const key = (std::uint64_t(c.patch) << 32) | unsigned(c.index);
                auto const [it, fresh] = seen[peer].try_emplace(key, counts[peer][l]);
                if (fresh) {
                    if (counts[peer][l] == std::numeric_limits<int>::max())
                        throw std::overflow_error("Too many MHD mortar donors");
                    plan.donors[peer].push_back(c);
                    ++counts[peer][l];
                }
                return {-1 - l, it->second};
            };
            Cell const a = encode(f.left), b = encode(f.right);
            jobs[peer].faces.push_back({a.patch, a.index, b.patch, b.index, f.axis, f.half});
            ++plan.counts[peer];
        }
        for (size_t peer = 1; peer < jobs.size(); ++peer) {
            auto &cells = plan.donors[peer];
            if (cells.empty())
                continue;
            std::array<size_t, 15> offset{};
            for (int l = 1; l <= last_; ++l)
                offset[l] = offset[l - 1] + counts[peer][l - 1];
            std::vector<Cell> sorted(cells.size());
            for (Cell c : cells)
                sorted[offset[region(c.patch).level]++] = c;
            cells.swap(sorted);
        }
    }
    for (size_t i = 1; i < jobs.size(); ++i) {
        if (plan.counts[i]) {
            jobs[i].token = plan.token;
            traffic_.plans += !jobs[i].faces.empty();
            traffic_.faces += plan.counts[i];
            traffic_.donors += plan.donors[i].size();
        }
    }
}

// Donors are dense one-dimensional rows grouped by level, not padded
// ghost patches. Only cell-local trace and predictor kernels access them.
template <int D, int N>
void MHD<D, N>::loadDonors(distributed::MagneticPlan const &plan, std::span<double const> &data,
    int tick, double fineDt) {
    size_t const patches = size();
    if (patches > size_t(std::numeric_limits<int>::max() - last_ - 1))
        throw std::overflow_error("Too many MHD donor patches");
    std::array<int, 15> counts{};
    auto const level = [&](int p, int c) {
        if (p < 0) {
            if (p < -1 - last_ || c < 0 || size_t(c) >= plan.faces.size() ||
                c == std::numeric_limits<int>::max())
                throw std::runtime_error("Invalid MHD mortar donor");
            int const l = -1 - p;
            counts[l] = std::max(counts[l], c + 1);
            return l;
        }
        if (size_t(p) >= patches || c < 0 || c >= region(p).box.volume())
            throw std::runtime_error("Invalid MHD mortar cell");
        return region(p).level;
    };
    for (auto const &[a, i, b, j, axis, half] : plan.faces) {
        int const delta = std::abs(level(a, i) - level(b, j));
        if ((a < 0 && b < 0) || axis < 0 || axis >= D || delta > 1 ||
            (delta ? (half < 0 || half >= refinementPower(D - 1)) : half != -1))
            throw std::runtime_error("Invalid MHD mortar geometry");
    }
    size_t donors = 0;
    for (int count : counts)
        donors += count;
    if (data.size() % termStride(false) || data.size() / termStride(false) != donors)
        throw std::runtime_error("Invalid MHD donor payload");
    if (!donors)
        return;
    for (int l = 0; l <= last_; ++l) {
        Point hi;
        hi.fill(1);
        hi[0] = counts[l];
        layout_.push_back({l, Region<D>(hi)});
    }
    u_.resize(size());
    if (ct_)
        a_.resize(size());
    if (tick >= 0)
        prediction_.resize(size());
    for (int l = 0; l <= last_; ++l) {
        int const p = int(patches) + l;
        if (!counts[l])
            continue;
        for (int f = 0; f < F; ++f) {
            if (staggered(f))
                continue;
            for (auto &row : u_[p][f])
                row.resize(counts[l]);
        }
        if (ct_)
            a_[p].resize(counts[l]);
        if (tick >= 0)
            prediction_[p].resize(counts[l]);
        for (int i = 0; i < counts[l]; ++i) {
            for (int f = 0; f < F; ++f) {
                if (!staggered(f))
                    for (auto &row : u_[p][f]) {
                        row[i] = data.front();
                        data = data.subspan(1);
                    }
            }
            if (ct_) {
                auto &a = a_[p][i];
                std::copy_n(data.begin(), a.size(), a.begin());
                data = data.subspan(a.size());
            }
            if (tick >= 0)
                predict({p, i}, ticks(p) * fineDt);
        }
    }
}

// A returned flux supplies both lifts and the original flux register.
// Send only projected fluid modes and the nodal induction samples needed
// by CT. The fine-side projection must precede either coarse restriction.
template <int D, int N>
void MHD<D, N>::solveFaces(distributed::MagneticPlan const &plan, size_t patches,
    std::vector<double> &reply, int tick) {
    auto const patch = [patches](int p) { return p < 0 ? int(patches) + (-1 - p) : p; };
    for (auto const &[a, i, b, j, axis, half] : plan.faces) {
        Interface const f{{patch(a), i}, {patch(b), j}, axis, half};
        int const span = tick >= 0 && !ct_ ? std::min(ticks(f.left.patch), ticks(f.right.patch)) : 1;
        auto const flux = tick < 0 ? faceFlux<false>(f, span, 0) : faceFlux<true>(f, span, tick);
        for (int field = 0; field < F; ++field) {
            if (!staggered(field)) {
                auto const modal = dgAnalyze<double, D - 1, N, lobatto>(flux[field]);
                reply.insert(reply.end(), modal.begin(), modal.begin() + faceModes());
            } else if (field != State::kPsi && field != 5 + axis) {
                reply.insert(reply.end(), flux[field].begin(), flux[field].end());
            }
        }
    }
}

template <int D, int N>
auto MHD<D, N>::receiveFlux(FacePlan &plan, size_t owner, int axis) const -> Face {
    Face flux{};
    auto &data = plan.input[owner];
    for (int f = 0; f < F; ++f) {
        if (ct_ && (f == State::kPsi || f == 5 + axis))
            continue;
        auto &row = flux[f];
        size_t const count = staggered(f) ? row.size() : faceModes();
        if (data.size() < count)
            throw std::runtime_error("Truncated MHD mortar flux");
        std::copy_n(data.begin(), count, row.begin());
        data = data.subspan(count);
    }
    if (data.empty())
        std::vector<double>().swap(plan.replies[owner]);
    return flux;
}
