// Periodic Euler-Poisson coupling at synchronized AMR cycle boundaries.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <iterator>
#include <limits>
#include <memory>
#include <numeric>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <valarray>
#include <vector>

#include "amr_binding_remap.hpp"
#include "amr_collectives.hpp"
#include "amr_field_work.hpp"
#include "amr_gravity_work.hpp"
#include "amr_hydro.hpp"
#include "amr_launch.hpp"
#include "amr_moment_sum.hpp"
#include "amr_parallel.hpp"
#include "amr_particles.hpp"
#include "amr_poisson.hpp"
#ifdef ASTROTIGER_CUDA
#include "cuda_euler_cycle.hpp"
#endif
#include "dark_matter.hpp"
#include "gravity.hpp"
#include "gravity_kick.hpp"

namespace amr {

template <typename Mesh>
class PeriodicGravity {
    static_assert(Mesh::dimensions == 3 && Mesh::hasTracer);
    using Vector = std::array<double, 3>;
    using Fields = typename Mesh::Fields;
    using Buffers = std::vector<std::vector<double>>;

    struct Diagnostics {
        Vector maximum;
        double potentialEnergy;
    };

    Mesh &mesh_;
    double length_;
    double constant_;
    gravity::Method method_;
    int width_ = 0;
    std::unique_ptr<gravity::Solver> solver_;    // Single-locality path only.
#ifdef ASTROTIGER_CUDA
    std::unique_ptr<astro_cuda::hydro::EulerCycle> device_;
#endif
    std::unique_ptr<distributed::PeriodicPoisson> poisson_;
    std::vector<Diagnostics> diagnostics_;    // Only the Poisson solver needs these.
    std::vector<size_t> counts_, offsets_;
    // Interleaved xyz components. Remote owners take over the received
    // buffer instead of making a second copy for the two half-kicks.
    std::vector<double> acceleration_;
    distributed::Result *traffic_;
    bool mixed_;
    double maximum_ = 0;
    double residual_ = 0;
    double binding_ = 0;
    gravity_work::FieldWork fieldWork_;
    Buffers phi_, work_;
    gravity::KickCorrection particleCorrection_;
    double particleLimit_ = std::numeric_limits<double>::infinity();
    std::optional<dark_matter::Particles> particles_;
    std::span<dark_matter::Particle const> bodies_;
    std::optional<distributed::ParticleBatch> batch_;
    double peak_ = 0;

    // Intersect a leaf cell at resolution n with the Poisson grid at
    // resolution width_. The common lattice has spacing 1/(n*width_).
    // Intersections are exact even on a non-power-of-two hydro mesh.
    void overlaps(PointD<3> x, int n, auto const &visit) const {
        auto const line = [&](int d, auto const &next) {
            int const lo = x[d] * width_;
            int const hi = lo + width_;
            for (int j = lo / n; j * n < hi; ++j) {
                next(j, std::min(hi, (j + 1) * n) - std::max(lo, j * n));
            }
        };
        line(0, [&](int i, int dx) {
            line(1, [&](int j, int dy) {
                line(2, [&](int k, int dz) { visit(i, j, k, double(dx) * dy * dz); });
            });
        });
    }

    // Both the packed density and force use the original patch ordering
    // within each owner. Rebuild the offsets only on a change of topology.
    void index() {
        counts_.assign(traffic_ ? distributed::sites() : 1, 0);
        offsets_.resize(mesh_.size());
        for (size_t p = 0; p < mesh_.size(); ++p) {
            auto &count = counts_.at(mesh_.owner(p));
            offsets_[p] = count;
            count += mesh_.region(p).box.volume();
        }
    }

    int fieldWidth() const {
        // O(active cells) storage. Do not expand the entire domain to
        // the resolution of a possibly very small, deeply refined patch.
        size_t const cells = mesh_.cells();
        // A centered periodic gradient vanishes on a two-cell mesh.
        int width = mixed_ ? 4 : 2;
        while (size_t(width) * width * width < cells) {
            width *= 2;
        }
        return width;
    }

    void prepareSolver() {
        if (batch_.has_value() != (mixed_ && counts_.size() > 1)) {
            throw std::invalid_argument("Distributed particle ownership must match the gravity solve");
        }
        int const width = fieldWidth();
        if (width != width_) {
            constexpr int symmetricCycles = 24;
            if (counts_.size() > 1) {
                poisson_ = std::make_unique<distributed::PeriodicPoisson>(
                    width, length_, constant_, symmetricCycles);
            } else {
                solver_.reset();
                solver_ = std::make_unique<gravity::Solver>(width, length_,
                    gravity::Options{.boundary = gravity::Boundary::periodic,
                        .gravitationalConstant = constant_, .tolerance = 1.e-11,
                        .symmetricCycles = method_ == gravity::Method::fmm ? 0 : symmetricCycles,
                        .method = method_});
            }
            width_ = width;
        }
    }

    double const *density(Buffers const &densities, size_t p) const {
        size_t const owner = mesh_.owner(p);
        return owner ? densities[owner].data() + offsets_[p] :
                       std::begin(mesh_.state(p).getDensity()[0]);
    }

    void project(Buffers const &densities, double dt,
        std::span<dark_matter::Particle> initial) {
        // The single-site path gathers directly from the potential. In a
        // distributed batch the owners have already drifted their particles.
        if (!initial.empty() && !mixed_) {
            throw std::invalid_argument("Particle gravity must be enabled on all localities");
        }
        if (mixed_ && !batch_) {
            if (!initial.empty()) {
                particles_.emplace(initial, length_);
            } else if (!particles_) {
                throw std::invalid_argument("Missing particles on the Poisson locality");
            }
            if (dt > 0) {
                particles_->kickDrift(*solver_, 0.5 * dt, dt);
            }
        }
        for (size_t site = 1; site < counts_.size(); ++site) {
            if (densities[site].size() < counts_[site] ||
                (!batch_ && densities[site].size() != counts_[site])) {
                throw std::runtime_error("Incorrect distributed AMR gravity density size");
            }
        }
        if (batch_) {
            batch_->receiveRoot(densities, counts_);
        }
        int const width = width_;
        auto rho = poisson_ ? poisson_->scalarSource() : solver_->scalarSource();
        std::fill(rho.begin(), rho.end(), 0.);
        // Several leaves may deposit into the same cell. Sum in layout
        // order, using the Poisson cell volume as the denominator.
        for (size_t p = 0; p < mesh_.size(); ++p) {
            auto const &[level, box] = mesh_.region(p);
            int const n = mesh_.baseWidth() << level;
            double const invVolume = 1. / (double(n) * n * n);
            auto const *means = density(densities, p);
            forEach(box, [&](auto x) {
                double const coefficient = means[box.flatten(x)] * invVolume;
                overlaps(x, n, [&](int i, int j, int k, double volume) {
                    rho[(size_t(i) * width + j) * width + k] += coefficient * volume;
                });
            });
        }
        if (particles_) {
            particles_->deposit(rho, width);
        } else if (batch_) {
            peak_ = batch_->deposit(rho, width);
        }
        // FMM is a symmetric map K on the deposited masses. Its binding
        // energy change is exactly (rho1-rho0) dot (phi0+phi1)/2. The
        // seven-point residual correction belongs only to multigrid.
        if (method_ == gravity::Method::multigrid)
            fieldWork_.deposit(rho);
    }

    void interpolate(Buffers const &densities, Buffers &forces, auto const &field, bool step) {
        if (method_ == gravity::Method::multigrid)
            fieldWork_.finish(field, width_, length_, constant_, step);
        int const width = width_;
        diagnostics_.resize(mesh_.size());
        for (size_t site = 0; site < counts_.size(); ++site) {
            auto &out = site ? forces[site] : acceleration_;
            size_t const size = (step ? 5 : 4) * counts_[site];
            out.reserve(size + (batch_ ? batch_->forceSize(site) : 0) + (site != 0));
            out.resize(size);
        }
        if (batch_) {
            batch_->gather(field, width, acceleration_, forces);
        }

        // Gather with the volume adjoint of deposition. The periodic
        // centered difference then imparts zero net force up to solve error.
        double const invVolume = 1. / (double(width) * width * width);
        forPatches(mesh_.size(), [&](size_t p) {
            auto const &[level, box] = mesh_.region(p);
            int const n = mesh_.baseWidth() << level;
            auto const *means = density(densities, p);
            auto &patch = diagnostics_[p];
            size_t const owner = mesh_.owner(p);
            auto &buffer = owner ? forces[owner] : acceleration_;
            patch.maximum = {};
            long double energy = 0;
            forEach(box, [&](auto x) {
                size_t const cell = box.flatten(x);
                Vector g{};
                double phi = 0, residualWork = 0;
                overlaps(x, n, [&](int i, int j, int k, double volume) {
                    auto const force = field.acceleration(i, j, k);
                    double const weight = volume * invVolume;
                    phi += weight * field.potential(i, j, k);
                    if (step && method_ == gravity::Method::multigrid) {
                        residualWork += weight * fieldWork_[(size_t(i) * width + j) * width + k];
                    }
                    for (int d = 0; d < 3; ++d) {
                        g[d] += weight * force[d];
                    }
                });
                energy += means[cell] * phi;
                auto const offset = offsets_[p] + cell;
                buffer[3 * counts_[owner] + offset] = phi;
                if (step) {
                    buffer[4 * counts_[owner] + offset] = residualWork;
                }
                for (int d = 0; d < 3; ++d) {
                    buffer[3 * (offsets_[p] + cell) + d] = g[d];
                    patch.maximum[d] = std::max(patch.maximum[d], std::abs(g[d]));
                }
            });
            patch.potentialEnergy = double(0.5L * energy / (double(n) * n * n));
        });
        Vector maximum{};
        long double binding = 0;
        for (auto const &patch : diagnostics_) {
            binding += patch.potentialEnergy;
            for (int d = 0; d < 3; ++d) {
                maximum[d] = std::max(maximum[d], patch.maximum[d]);
            }
        }
        maximum_ = std::accumulate(maximum.begin(), maximum.end(), 0.);
        // Both species see the combined potential. Cache this endpoint
        // before any drift mutates the particle coordinates.
        double const volume = length_ * length_ * length_;
        if (particles_) {
            binding += particles_->potentialEnergy(*solver_) / volume;
        } else if (batch_) {
            binding += batch_->potentialEnergy(field, width_) / volume;
        }
        binding_ = double(binding);
        if (step && mixed_) {
            auto const add = [&](Vector const &x, double amount) {
                auto const [p, i] = host(x);
                size_t const owner = mesh_.owner(p);
                auto &buffer = owner ? forces[owner] : acceleration_;
                buffer[4 * counts_[owner] + offsets_[p] + i] += amount / cellVolume(p);
            };
            if (batch_) {
                fieldWork_.drift(field, width, length_, batch_->sources(), add);
            } else {
                fieldWork_.drift(field, width, length_, bodies_, add);
            }
        }
    }

    void gather(double dt, std::span<dark_matter::Particle> initial) {
        if (counts_.size() == 1) {
            Buffers forces(1);
            prepareSolver();
            project({}, dt, initial);
            residual_ = solver_->solve(solver_->scalarSource()).final.relativeResidual;
            interpolate({}, forces, *solver_, dt > 0);
            return;
        }
        size_t const me = distributed::rank();
        size_t const sites = counts_.size();
        Buffers forces(sites);
        std::exception_ptr failure;
        {
            Buffers outgoing(sites);
            if (me) {
                auto &out = outgoing[0];
                // Leave room for a few migration tags without growing a
                // large gas buffer for the first particle that crosses.
                size_t const n = batch_ && dt ? batch_->size() : 0;
                out.reserve(counts_[me] + 3 * n + 4 * std::min(n, size_t(8)));
                for (size_t p = 0; p < mesh_.size(); ++p) {
                    if (mesh_.owns(p)) {
                        auto const &rho = mesh_.state(p).getDensity()[0];
                        out.insert(out.end(), std::begin(rho), std::end(rho));
                    }
                }
            }
            if (batch_) {
                try {
                    auto const old = std::span<double const>(acceleration_);
                    batch_->route(mesh_, me, dt, dt ? old.subspan(3 * counts_[me]) : old,
                        outgoing, *traffic_);
                } catch (...) {
                    failure = std::current_exception();
                }
            }
            if (me) {
                std::vector<double>().swap(acceleration_);
            }
            for (auto const &out : outgoing) {
                traffic_->gravityBytes += sizeof(double) * out.size();
                traffic_->gravityPackets += !out.empty();
            }
            auto const densities = distributed::exchange(std::move(outgoing));
            // The entire communicator must enter the V-cycle or leave
            // together, even if a source or a migration was malformed.
            try {
                prepareSolver();
                if (!me) {
                    project(densities, dt, initial);
                } else if (batch_) {
                    batch_->receive(densities);
                }
            } catch (...) {
                failure = std::current_exception();
            }
            if (distributed::maximum({double(bool(failure)), 0, 0, 0})[0]) {
                if (failure) {
                    std::rethrow_exception(failure);
                }
                throw std::runtime_error("A peer failed to prepare distributed gravity");
            }
            residual_ = poisson_->solve(*traffic_);
            if (!me) {
                try {
                    interpolate(densities, forces, *poisson_, dt > 0);
                    for (size_t site = 1; site < sites; ++site) {
                        // Include the global CFL bound even on idle ranks.
                        forces[site].push_back(maximum_);
                        traffic_->gravityBytes += sizeof(double) * forces[site].size();
                        ++traffic_->gravityPackets;
                    }
                } catch (...) {
                    // Empty replies signal failure to every waiting worker.
                    // A successful reply always includes at least the bound.
                    failure = std::current_exception();
                    for (auto &buffer : forces) {
                        buffer.clear();
                    }
                }
            }
        }
        auto received = distributed::exchange(std::move(forces));
        if (failure) {
            std::rethrow_exception(failure);
        }
        if (me) {
            if (received[0].size() < (dt ? 5 : 4) * counts_[me] + 1 ||
                (!batch_ && received[0].size() != (dt ? 5 : 4) * counts_[me] + 1)) {
                throw std::runtime_error("Distributed AMR gravity solve failed on locality zero");
            }
            acceleration_ = std::move(received[0]);
            maximum_ = acceleration_.back();
            acceleration_.pop_back();
        }
    }

    // The acceleration acts on every density mode. For P1 basis functions
    // <xi P1(xi)> = 1/3, so the lever arm includes h rho_1 / (6 rho_0).
    // Recompute it on the second pass instead of caching three more fields.
    void visitForces(size_t p, auto const &visit) {
        using Table = DgModeTable<double, 3, Mesh::order, Degree::total>;
        auto const &[level, box] = mesh_.region(p);
        double const h = length_ / (mesh_.baseWidth() << level);
        double const volume = h * h * h;
        auto const &rho = mesh_.state(p).getDensity();
        forEach(box, [&](auto const &x) {
            size_t const i = box.flatten(x);
            double const mean = rho[0][i];
            if (mean == 0) {
                return;
            }
            Vector center;
            for (int d = 0; d < 3; ++d) {
                double const slope = rho[Table::pairs[d][0].high][i];
                center[d] = h * (x[d] + 0.5 + (slope / mean) / 6.);
            }
            double *const g = acceleration_.data() + 3 * (offsets_[p] + i);
            visit(center, volume * mean, Vector{g[0], g[1], g[2]}, g);
        });
    }

    void solve(double dt = 0, std::span<dark_matter::Particle> initial = {}) {
        gather(dt, initial);
        // The force reply carries the potential and (on a step) the
        // projected field and particle work before any particle forces.
        size_t const n = counts_[traffic_ ? distributed::rank() : 0];
        phi_.resize(mesh_.size());
        forPatches(mesh_.size(), [&](size_t p) {
            if (!mesh_.owns(p)) {
                return;
            }
            size_t const cells = mesh_.region(p).box.volume();
            auto const first = acceleration_.begin() + 3 * n + offsets_[p];
            phi_[p].assign(first, first + cells);
            if (dt) {
                for (size_t i = 0; i < cells; ++i) {
                    work_[p][i] += first[n + i];
                }
            }
        });
        acceleration_.erase(acceleration_.begin() + 3 * n, acceleration_.begin() + (dt ? 5 : 4) * n);
        using Moments = gravity::KickMoments;
        using Sums = Moments::Sums;
        // Only owners have the P1 density modes. Send 16 numbers per
        // patch, avoiding three additional density fields per remote cell.
        std::vector<Sums> rows(mesh_.size());
        forPatches(mesh_.size(), [&](size_t p) {
            if (mesh_.owns(p)) {
                Moments part;
                visitForces(p, [&](Vector const &x, double mass, Vector const &g, double *) {
                    part.add(x, mass, g);
                });
                rows[p] = part.pack();
            }
        });
        auto const row = [&](size_t p) -> Sums const & { return rows[p]; };
        auto const account = [&](size_t bytes) {
            traffic_->gravityBytes += bytes;
            ++traffic_->gravityPackets;
        };
        gravity::KickCorrection correction;
        if (mixed_) {
            // Reduce in patch order, then include particles exactly once.
            // The final scalar is the peak density for patch owners, or
            // the completed step limit for a single-site calculation.
            auto const finish = [&](Sums const &sums) {
                auto const gas = Moments::unpack(sums);
                auto const c = batch_ ? batch_->balance(*poisson_, width_, gas) :
                                        particles_->balance(*solver_, gas);
                if (!batch_) {
                    particles_->finishKick(*solver_, 0.5 * dt);
                }
                return std::array<double, 10>{c.center[0], c.center[1], c.center[2],
                    c.translation[0], c.translation[1], c.translation[2],
                    c.rotation[0], c.rotation[1], c.rotation[2],
                    batch_ ? peak_ : particles_->stepLimit(constant_)};
            };
            auto const reply = distributed::sumPatches<long double, Sums{}.size()>(
                mesh_, counts_.size(), row, account, finish);
            for (int d = 0; d < 3; ++d) {
                correction.center[d] = reply[d];
                correction.translation[d] = reply[3 + d];
                correction.rotation[d] = reply[6 + d];
            }
            if (batch_) {
                std::exception_ptr failure;
                std::array<double, 4> bounds{};
                try {
                    auto const offset = 3 * counts_[distributed::rank()];
                    batch_->finishKick(std::span<double>(acceleration_).subspan(offset),
                        correction, 0.5 * dt, bounds);
                } catch (...) {
                    failure = std::current_exception();
                }
                bounds[3] = failure ? 1 : 0;
                bounds = distributed::maximum(bounds);
                if (bounds[3]) {
                    if (failure) {
                        std::rethrow_exception(failure);
                    }
                    throw std::runtime_error("A peer failed to update distributed particles");
                }
                particleLimit_ = dark_matter::detail::stepLimit(constant_, 1., width_,
                    length_, reply.back(), bounds[0], bounds[1]);
            } else {
                particleLimit_ = reply.back();
            }
        } else {
            auto const sums = distributed::sumPatches<long double, Sums{}.size()>(
                mesh_, counts_.size(), row, account);
            auto const gas = Moments::unpack(sums);
            correction = gas.correction();
        }
        forPatches(mesh_.size(), [&](size_t p) {
            if (mesh_.owns(p)) {
                visitForces(p, [&](Vector const &x, double, Vector g, double *out) {
                    auto const corrected = correction.apply(x, g);
                    std::copy(corrected.begin(), corrected.end(), out);
                });
            }
        });
        particleCorrection_ = correction;
        // Bound the added velocity for every leaf before the first kick.
        // Each centroid is at most L away from the barycenter per axis.
        // This keeps the same conservative CFL bound on idle workers too.
        for (int d = 0; d < 3; ++d) {
            maximum_ += std::abs(correction.translation[d]) +
                2 * length_ * std::abs(correction.rotation[d]);
        }
    }

    Vector localAcceleration(size_t p, size_t i) const {
        size_t const base = 3 * (offsets_[p] + i);
        return {acceleration_[base], acceleration_[base + 1], acceleration_[base + 2]};
    }

    // A constant velocity shift in each leaf is exact in the modal space.
    // Use mean-in-time momentum for the work, preserving internal energy
    // pointwise as well as leaving density and entropy tracer unchanged.
    void kick(size_t p, Fields &u, double dt, bool first) {
        auto &adjust = work_[p];
        if (first) {
            adjust.resize(u[3][0].size());
        }
        for (size_t i = 0; i < u[3][0].size(); ++i) {
            Vector delta = localAcceleration(p, i);
            for (double &v : delta) {
                v *= dt;
            }
            for (size_t m = 0; m < u[3].size(); ++m) {
                double const rho = u[3][m][i];
                double work = 0;
                for (int d = 0; d < 3; ++d) {
                    auto &momentum = u[d][m][i];
                    double const change = rho * delta[d];
                    work += delta[d] * (momentum + 0.5 * change);
                    momentum += change;
                }
                u[4][m][i] += work;
                if (m == 0) {
                    // Only the mean is settled by face work. On retry
                    // replace the entire rejected kick at this cell.
                    adjust[i] = first ? -work : adjust[i] - work;
                }
            }
        }
    }

    double cellVolume(size_t p) const {
        double const h = length_ / (mesh_.baseWidth() << mesh_.region(p).level);
        return h * h * h;
    }

    auto host(Vector const &x) const {
        return gravity_work::particleCell(mesh_, length_, x);
    }

    // Charge the actual affine-corrected kinetic work at the position
    // of each kick. The drift carries the intermediate kinetic energy,
    // including across a locality boundary. At the second endpoint
    // reconstruct the intermediate momentum by reversing the last kick.
    void particleKick(double half) {
        if (!mixed_) {
            return;
        }
        auto const account = [&](dark_matter::Particle const &body, Vector const &g) {
            double work = 0;
            for (int d = 0; d < 3; ++d) {
                double const dv = half * g[d];
                work += dv * (body.momentum[d] + 0.5 * dv);
            }
            auto const [p, i] = host(body.position);
            work_[p][i] -= std::copysign(1., half) * body.mass * work / cellVolume(p);
        };
        if (batch_) {
            size_t i = 3 * counts_[distributed::rank()];
            for (auto const &body : batch_->bodies()) {
                account(body.particle, {acceleration_[i], acceleration_[i + 1], acceleration_[i + 2]});
                i += 3;
            }
        } else {
            dark_matter::detail::Cloud const cloud(width_, length_);
            for (auto const &body : bodies_) {
                account(body, particleCorrection_.apply(body.position,
                    cloud.acceleration(*solver_, body.position)));
            }
        }
    }

    // Use the same CIC interpolation as the particle energy diagnostic.
    void bindings(auto const &field, auto const &bodies, std::vector<double> &out) const {
        out.clear();
        out.reserve(bodies.size());
        dark_matter::detail::Cloud const cloud(width_, length_);
        for (auto const &body : bodies) {
            double phi = 0;
            cloud.visit(body.position,
                [&](int i, int j, int k, double w) { phi += w * field.potential(i, j, k); });
            out.push_back(0.5 * body.mass * phi);
        }
    }

    // The device field and the host solver are mutually exclusive. A
    // change of resolution can cross the automatic device threshold.
    void initializeField(std::span<dark_matter::Particle> initial = {}) {
        index();
#ifdef ASTROTIGER_CUDA
        if (device_) {
            device_.reset();
            width_ = 0;
        }
        if (!traffic_ && !mixed_ && initial.empty() && !batch_ &&
            !mesh_.partitioned() && !mesh_.speciesCount() &&
            method_ == gravity::Method::multigrid &&
            mesh_.cells() <= std::numeric_limits<int>::max() && astro_cuda::enabled(mesh_.cells())) {
            solver_.reset();
            width_ = fieldWidth();
            device_ = std::make_unique<astro_cuda::hydro::EulerCycle>(
                mesh_, width_, length_, constant_);
            binding_ = device_->binding();
            residual_ = device_->residual();
            return;
        }
#endif
        solve(0, initial);
    }

    void materializePotential() {
#ifdef ASTROTIGER_CUDA
        if (device_) {
            phi_.resize(mesh_.size());
            for (size_t p = 0; p < mesh_.size(); ++p) {
                auto const *first = device_->potential(p);
                phi_[p].assign(first, first + mesh_.region(p).box.volume());
            }
        }
#endif
    }

    bool remap(auto const &change) {
        if (mesh_.partitioned()) {
            throw std::logic_error("Regrid gravity on the synchronized console hierarchy");
        }
        materializePotential();
        gravity_work::BindingRemap const previous(mesh_, phi_);
#ifdef ASTROTIGER_CUDA
        if (device_) phi_.clear();
#endif
        if (!change()) {
            return false;
        }
        std::vector<double> old, next;
        if (mixed_) bindings(*solver_, bodies_, old);
        initializeField();
        if (mixed_) bindings(*solver_, bodies_, next);
        materializePotential();
        previous.apply(mesh_, length_, bodies_, old, next, phi_, work_);
#ifdef ASTROTIGER_CUDA
        if (device_) {
            // Only the means of gas energy changed. The new field remains valid.
            device_->upload(mesh_);
            phi_.clear();
            work_.clear();
        }
#endif
        return true;
    }

public:
    // Construct after initialization or restart. All further mesh changes
    // go through adapt() or regrid() so the gravitational field follows.
    // Keep any supplied particle storage alive and unchanged between calls.
    PeriodicGravity(Mesh &mesh, double length, double constant,
        std::span<dark_matter::Particle> particles, gravity::Method method = gravity::Method::multigrid)
      : PeriodicGravity(mesh, length, constant, nullptr, particles, !particles.empty(), nullptr,
            method) {}

    PeriodicGravity(Mesh &mesh, double length, double constant,
        distributed::Result *traffic = nullptr)
      : PeriodicGravity(mesh, length, constant, traffic, {}, false) {}

    // An empty owner still participates in every mixed collective.
    PeriodicGravity(Mesh &mesh, double length, double constant,
        distributed::Result *traffic, std::span<dark_matter::Particle> particles, bool mixed,
        std::vector<distributed::Body> *owned = nullptr,
        gravity::Method method = gravity::Method::multigrid)
      : mesh_(mesh)
      , length_(length)
      , constant_(constant)
      , method_(method)
      , traffic_(traffic)
      , mixed_(mixed)
      , bodies_(particles) {
        if (traffic && method_ == gravity::Method::fmm)
            throw std::invalid_argument("AMR FMM gravity requires a single locality");
        if (mesh.omega().rotating() || mesh.scale().enabled()) {
            throw std::invalid_argument("Periodic self-gravity requires a stationary mesh");
        }
        if (owned) {
            batch_.emplace(*owned, length_, particles);
        }
        initializeField(particles);
    }

    // The console already has all Poisson slabs and the particle source
    // list. Recover remote leaf potentials here, without increasing the
    // distributed patch reply or repeating a solve before a regrid.
    void takeEndpoint(distributed::Endpoint &out) && {
        materializePotential();
        out.phi = std::move(phi_);
#ifdef ASTROTIGER_CUDA
        if (device_) {
            out.particles.clear();
            return;
        }
#endif
        if (solver_) {
            bindings(*solver_, bodies_, out.particles);
            return;
        }
        double const inv = 1. / (double(width_) * width_ * width_);
        forPatches(mesh_.size(), [&](size_t p) {
            if (!mesh_.owns(p)) {
                auto const &[level, box] = mesh_.region(p);
                int const n = mesh_.baseWidth() << level;
                out.phi[p].resize(box.volume());
                forEach(box, [&](auto x) {
                    double phi = 0;
                    overlaps(x, n, [&](int i, int j, int k, double volume) {
                        phi += (volume * inv) * poisson_->potential(i, j, k);
                    });
                    out.phi[p][box.flatten(x)] = phi;
                });
            }
        });
        if (batch_) {
            bindings(*poisson_, batch_->sources(), out.particles);
        } else {
            out.particles.clear();
        }
    }

    bool adapt(double threshold) {
        return remap([&] { return mesh_.adapt(threshold); });
    }

    void regrid(typename Mesh::Layout const &layout) {
        remap([&] {
            mesh_.regrid(layout);
            return true;
        });
    }

    double potential(size_t p, size_t i) const {
#ifdef ASTROTIGER_CUDA
        if (device_) {
            if (p >= mesh_.size() || i >= size_t(mesh_.region(p).box.volume()))
                throw std::out_of_range("Expected a local AMR gravity cell");
            return device_->potential(p)[i];
        }
#endif
        return phi_.at(p).at(i);
    }

    int width() const {
        return width_;
    }
    double residual() const {
        return residual_;
    }
    double potentialEnergy() const {
        return binding_;
    }
    Vector acceleration(size_t p, size_t i) const {
        // Offsets start at zero on each owner. A remote offset can alias
        // a perfectly valid local cell even when it fits in the buffer.
        if (p >= offsets_.size() || !mesh_.owns(p) || i >= size_t(mesh_.region(p).box.volume())) {
            throw std::out_of_range("Expected a local AMR gravity cell");
        }
#ifdef ASTROTIGER_CUDA
        if (device_) return device_->acceleration(p, i);
#endif
        return localAcceleration(p, i);
    }

    bool resident() const {
#ifdef ASTROTIGER_CUDA
        return bool(device_);
#else
        return false;
#endif
    }

    double advance(double time, double finalTime, TimeStepping stepping) {
        double const dt = advanceOne(time, finalTime, stepping);
#ifdef ASTROTIGER_CUDA
        if (device_) device_->download(mesh_);
#endif
        return dt;
    }

    // A caller may keep all stages and endpoints on the device until
    // the next event requiring an observable host state.
    distributed::Result advanceBatch(double time, double end, int cycles, TimeStepping stepping) {
        distributed::Result result{time};
        result.initialPotential = binding_;
        try {
            while (result.time < end && result.cycles < cycles) {
                double const dt = advanceOne(result.time, end, stepping);
                result.time = Mesh::Grid::stepEndTime(result.time, dt, end);
                ++result.cycles;
                result.fineSteps += mesh_.lastFineSteps();
                result.updates += mesh_.lastCellUpdates();
            }
        } catch (...) {
#ifdef ASTROTIGER_CUDA
            if (device_ && result.cycles) device_->download(mesh_);
#endif
            throw;
        }
#ifdef ASTROTIGER_CUDA
        if (device_ && result.cycles) device_->download(mesh_);
#endif
        result.finalPotential = binding_;
        result.residual = residual_;
        result.poissonWidth = width_;
        return result;
    }

private:
    double advanceOne(double time, double finalTime, TimeStepping stepping) {
#ifdef ASTROTIGER_CUDA
        if (device_) {
            double const dt = device_->advance(mesh_, time, finalTime, stepping);
            binding_ = device_->binding();
            residual_ = device_->residual();
            return dt;
        }
#endif
        // Hydro uses a unit cube. Divide physical time by L, with velocities
        // unchanged. RAMSES-style time centering uses old and new gravity
        // on either side of a complete synchronized (possibly subcycled) step.
        double const remaining = finalTime - time;
        double const allowed = std::min(remaining, particleLimit_);
        double const limit = allowed / length_;
        work_.resize(mesh_.size());
        typename Mesh::Kick const source{
            [&](size_t p, Fields &u, double half) {
                // Replace a rejected trial's work when hydro retries.
                kick(p, u, length_ * half, true);
            },
            length_ * maximum_, true};
        double const dt = mesh_.advance(0., limit, stepping, source);
        double const physical = dt == limit ? allowed : length_ * dt;
        if (!(time + physical > time)) {
            throw std::runtime_error("Euler-Poisson time step stalled");
        }
        // Only move particles once hydro has accepted the step, keeping
        // retries and all fine substeps on the old gravitational field.
        if (batch_) {
            if (!distributed::rank()) {
                fieldWork_.save(*poisson_, width_, batch_->sources());
            }
        } else if (solver_) {
            if (mixed_ || method_ == gravity::Method::multigrid)
                fieldWork_.save(*solver_, width_, bodies_);
        } else if (!distributed::rank()) {
            fieldWork_.save(*poisson_, width_, bodies_);
        }
        particleKick(0.5 * physical);
        auto mid = std::move(phi_);
        solve(physical);
        particleKick(-0.5 * physical);
        forPatches(mesh_.size(), [&](size_t p) {
            if (mesh_.owns(p)) {
                kick(p, mesh_.state(p), 0.5 * physical, false);
                for (size_t i = 0; i < mid[p].size(); ++i) {
                    mid[p][i] = 0.5 * (mid[p][i] + phi_[p][i]);
                }
            }
        });
        mesh_.exchangeGravityPotential(mid);
        mesh_.visitMassFluxes([&](Cell l, Cell r, double dl, double dr) {
            // Subtract div(M phi_face) and phi_mid delta rho together.
            // Both sides receive half the signed potential drop, in
            // their own volumes. A fine mortar replaces the coarse flux.
            double const drop = 0.5 * (mid[l.patch][l.index] - mid[r.patch][r.index]);
            if (mesh_.owns(l.patch)) {
                work_[l.patch][l.index] += dl * drop;
            }
            if (mesh_.owns(r.patch)) {
                work_[r.patch][r.index] += dr * drop;
            }
        });
        mesh_.clearMassFluxes();
        gravity_work::apply(mesh_, work_);
        return physical;
    }
};

namespace distributed {

template <typename Mesh>
Result evolveGravity(Mesh &mesh, double time, double end, int maxCycles, TimeStepping stepping,
    double length, double constant, bool mixed = false,
    std::span<dark_matter::Particle> particles = {}, std::vector<Body> *owned = nullptr,
    Endpoint *endpoint = nullptr) {
    Result result{time};
    PeriodicGravity gravity(mesh, length, constant, &result, particles, mixed, owned);
    if (rank() == 0) {
        result.initialPotential = gravity.potentialEnergy();
    }
    while (result.time < end && result.cycles < maxCycles) {
        double const dt = gravity.advance(result.time, end, stepping);
        if (!(dt > 0 && dt <= end - result.time && std::isfinite(dt))) {
            throw std::runtime_error("Invalid distributed Euler-Poisson time step");
        }
        result.time = Mesh::Grid::stepEndTime(result.time, dt, end);
        ++result.cycles;
        result.fineSteps += mesh.lastFineSteps();
        result.updates += mesh.lastCellUpdates();
    }
    result.bytes = mesh.payloadBytes();
    result.packets = mesh.packets();
    if (rank() == 0) {
        result.finalPotential = gravity.potentialEnergy();
        result.residual = gravity.residual();
        result.poissonWidth = gravity.width();
        if (endpoint) {
            std::move(gravity).takeEndpoint(*endpoint);
        }
    }
    return result;
}

}    // namespace distributed

}    // namespace amr

namespace problems {

void runAmrGravity(Run const &run);

}    // namespace problems
