// Included from amr_poisson.cpp after the multigrid implementation.
// Use the selected solver's native slabs. FFT ownership can differ from
// the paired x planes required by local multigrid restriction.
void PeriodicPoisson::checkMethod(gravity::Method method) {
    if (method == gravity::Method::multigrid)
        return;
    if (method == gravity::Method::fft || method == gravity::Method::p3m) {
#ifdef OCTOII_DISTRIBUTED_GRAVITY
        return;
#else
        throw std::invalid_argument("Distributed FFT and P3M require OCTOII_DISTRIBUTED_GRAVITY=ON");
#endif
    }
    throw std::invalid_argument("Distributed periodic gravity requires multigrid, FFT or P3M");
}

PeriodicPoisson::PeriodicPoisson(int width, double length, double constant, int symmetricCycles,
    bool gpu, gravity::Method method, bool p3mClouds)
  : impl_(std::make_unique<Impl>(width, length, constant, symmetricCycles, gpu, method, p3mClouds)) {}

PeriodicPoisson::~PeriodicPoisson() = default;

bool PeriodicPoisson::device() const {
    return impl_->gpu;
}

double PeriodicPoisson::spacing() const {
    return impl_->h;
}

std::span<double const> PeriodicPoisson::potentialSlab() const {
#ifdef OCTOII_DISTRIBUTED_GRAVITY
    if (impl_->fft) return impl_->fft->potentialSlab();
#endif
    return impl_->levels.front().phi;
}

double const *PeriodicPoisson::deviceSlab() const {
#ifdef OCTOII_CUDA
    if (impl_->deviceGrid) return impl_->deviceGrid->potential();
#endif
    return nullptr;
}

int PeriodicPoisson::firstPlane() const {
#ifdef OCTOII_DISTRIBUTED_GRAVITY
    if (impl_->fft) return impl_->fft->firstPlane();
#endif
    return impl_->levels.front().x.first;
}

int PeriodicPoisson::planeCount() const {
#ifdef OCTOII_DISTRIBUTED_GRAVITY
    if (impl_->fft) return impl_->fft->planeCount();
#endif
    return impl_->levels.front().x.size();
}

size_t PeriodicPoisson::owner(int i) const {
#ifdef OCTOII_DISTRIBUTED_GRAVITY
    if (impl_->fft) return impl_->fft->owner(i);
#endif
    return impl_->levels.front().slabs.owner(i);
}

std::span<double> PeriodicPoisson::scalarSource() {
#ifdef OCTOII_DISTRIBUTED_GRAVITY
    if (impl_->fft) return impl_->fft->scalarSource();
#endif
    return impl_->levels.front().rhs;
}

#ifdef OCTOII_DISTRIBUTED_GRAVITY
static void recordFftTraffic(Result &traffic, gravity::DistributedFft const &field, int n) {
    auto const cells = size_t(field.planeCount()) * n * n;
    traffic.poissonCells += cells;
    if (field.usedGpu()) traffic.gpuPoissonCells += cells;
    traffic.poissonBytes += field.bytes();
    traffic.gravityBytes += field.bytes();
    traffic.poissonPackets += field.packets();
    traffic.gravityPackets += field.packets();
}
#endif

double PeriodicPoisson::solve(Result &traffic) {
#ifdef OCTOII_DISTRIBUTED_GRAVITY
    if (impl_->fft) {
        impl_->fft->solve();
        recordFftTraffic(traffic, *impl_->fft, impl_->n);
        return 0.;
    }
#endif
    return impl_->solve(traffic);
}

void PeriodicPoisson::solveP3mCorrection([[maybe_unused]] Result &traffic) {
#ifdef OCTOII_DISTRIBUTED_GRAVITY
    if (impl_->fft) {
        impl_->fft->solveP3mCorrection();
        recordFftTraffic(traffic, *impl_->fft, impl_->n);
        return;
    }
#endif
    throw std::invalid_argument("A particle mesh correction requires a periodic P3M grid");
}

double PeriodicPoisson::background() const {
#ifdef OCTOII_DISTRIBUTED_GRAVITY
    if (impl_->fft) return impl_->fft->background();
#endif
    return impl_->background;
}

std::span<double const> PeriodicPoisson::potentialRow(int i, int j) const {
#ifdef OCTOII_DISTRIBUTED_GRAVITY
    if (impl_->fft) return {impl_->fft->potentialRow(i, j), size_t(impl_->n)};
#endif
    auto const &fine = impl_->levels.front();
    return Read(fine.phi).subspan(fine.at(fine.localPlane(i, true), j, 0), impl_->n);
}

double PeriodicPoisson::potential(int i, int j, int k) const {
    return potentialRow(i, j)[k & (impl_->n - 1)];
}

bool PeriodicPoisson::wideGather() const {
#ifdef OCTOII_DISTRIBUTED_GRAVITY
    if (impl_->fft) return impl_->fft->wideGather();
#endif
    return impl_->wide;
}

std::array<long double, 3> PeriodicPoisson::wideAcceleration(int i, int j, int k) const {
    return gravity::detail::wideForce(3, 1, impl_->h, [&](int axis, int offset) {
        return potential(i + (axis == 0 ? offset : 0), j + (axis == 1 ? offset : 0),
            k + (axis == 2 ? offset : 0));
    });
}

std::array<double, 3> PeriodicPoisson::acceleration(int i, int j, int k) const {
#ifdef OCTOII_DISTRIBUTED_GRAVITY
    if (impl_->fft) return impl_->fft->acceleration(i, j, k);
#endif
    auto const &fine = impl_->levels.front();
    int const x = fine.localPlane(i, false);
    if (impl_->wide) [[unlikely]]
        return gravity::detail::narrowAcceleration(wideAcceleration(i, j, k));
    int const y = j & (impl_->n - 1), z = k & (impl_->n - 1);
    size_t const p = fine.at(x, y, z);
    auto const &v = fine.phi;
    double const factor = impl_->gradientScale ? impl_->gradientScale : 0.5 / impl_->h;
    return {(v[p - fine.plane] - v[p + fine.plane]) * factor,
        (v[fine.at(x, y - 1, z)] - v[fine.at(x, y + 1, z)]) * factor,
        (v[fine.at(x, y, z - 1)] - v[fine.at(x, y, z + 1)]) * factor};
}

#ifdef OCTOII_DISTRIBUTED_GRAVITY
IsolatedPoisson::IsolatedPoisson(int width, double length, double constant, int degree)
  : impl_(std::make_unique<PeriodicPoisson::Impl>(
        width, length, constant, 0, false, gravity::Method::multigrid)) {
    impl_->openBoundary(degree);
}

IsolatedPoisson::~IsolatedPoisson() = default;
int IsolatedPoisson::firstPlane() const { return impl_->levels.front().x.first; }
int IsolatedPoisson::planeCount() const { return impl_->levels.front().x.size(); }
double IsolatedPoisson::spacing() const { return impl_->h; }
std::span<double> IsolatedPoisson::scalarSource() { return impl_->levels.front().rhs; }
double IsolatedPoisson::solve(Result &traffic, double *boundarySeconds) {
    return impl_->solve<true>(traffic, boundarySeconds);
}
bool IsolatedPoisson::outsideExpansion() const { return impl_->outside; }

size_t IsolatedPoisson::owner(int i) const {
    if (i < 0 || i >= impl_->n)
        throw std::out_of_range("Invalid isolated plane");
    return impl_->levels.front().slabs.owner(i);
}

double IsolatedPoisson::potential(int i, int j, int k) const {
    auto const &fine = impl_->levels.front();
    if (i < fine.x.first || i >= fine.x.end || j < 0 || j >= impl_->n || k < 0 || k >= impl_->n)
        throw std::out_of_range("Potential outside the isolated slab");
    return fine.phi[fine.at(i - fine.x.first, j, k)];
}

std::array<double, 3> IsolatedPoisson::acceleration(int i, int j, int k) const {
    auto const &fine = impl_->levels.front();
    int const n = impl_->n;
    if (i < fine.x.first || i >= fine.x.end || j < 0 || j >= n || k < 0 || k >= n)
        throw std::out_of_range("Acceleration outside the isolated slab");
    int const x = i - fine.x.first;
    size_t const p = fine.at(x, j, k);
    auto const sample = [&](int axis, int offset) {
        if (axis == 0)
            return fine.phi[offset < 0 ? p - fine.plane : p + fine.plane];
        int const t = (axis == 1 ? j : k) + offset;
        if (t < 0 || t >= n)
            return fine.side(2 * (axis - 1) + int(t >= n), x, axis == 1 ? k : j, p);
        return fine.phi[p + (axis == 1 ? offset * n : offset)];
    };
    if (impl_->wide) [[unlikely]]
        return gravity::detail::wideAcceleration(3, 1, impl_->h, sample);
    std::array<double, 3> result;
    for (int d = 0; d < 3; ++d)
        result[d] = (sample(d, -1) - sample(d, 1)) * impl_->gradientScale;
    return result;
}
#endif
