// Periodic or isolated gravity at synchronized AMR cycle boundaries.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <iterator>
#include <limits>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <valarray>
#include <vector>

#include "amr_apex.hpp"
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
#ifdef OCTOII_CUDA
#include "amr_cuda_work.hpp"
#include "cuda_euler_cycle.hpp"
#endif
#include "amr_slab_gas.hpp"
#include "amr_slab_particles.hpp"
#include "dark_matter.hpp"
#include "dark_matter_p3m.hpp"
#include "gravity.hpp"
#include "gravity_kick.hpp"
#include "options.hpp"

namespace amr {

template <typename Mesh>
class PeriodicGravity {
    static_assert(Mesh::dimensions == 3 && (Mesh::hasTracer || Mesh::isHelmholtz));
    using Vector = std::array<double, 3>;
    using Fields = typename Mesh::Fields;
    using Buffers = std::vector<std::vector<double>>;

    Mesh &mesh_;
    double length_;
    double constant_;
    gravity::Method method_;
    bool isolated_;
    int width_ = 0;
    std::unique_ptr<gravity::Solver> solver_;    // Single-locality path only.
#ifdef OCTOII_CUDA
    std::unique_ptr<astro_cuda::hydro::EulerCycle> device_;
    bool pendingGas_ = false, pendingParticles_ = false;
#endif
    std::unique_ptr<distributed::PeriodicPoisson> poisson_;
    std::optional<distributed::SlabGas<Mesh>> slabs_;
    std::vector<size_t> counts_, offsets_;
    gravity_work::OwnedPatches owned_;
    // Interleaved xyz components retained locally for both half-kicks.
    std::vector<double> acceleration_;
    distributed::Result *traffic_;
    bool mixed_;
    bool ownerGpu_ = false;
#ifdef OCTOII_CUDA
    Buffers heat_;
#endif
    double maximum_ = 0;
    double residual_ = 0;
    double binding_ = 0;
    double frameScale_ = 1., expansionWork_ = 0.;
    gravity_work::FieldWork fieldWork_;
    Buffers phi_, work_;
    gravity::KickCorrection particleCorrection_;
    double particleLimit_ = std::numeric_limits<double>::infinity();
    std::optional<dark_matter::Particles> particles_;
    std::span<dark_matter::Particle> bodies_;
    std::optional<distributed::ParticleBatch> batch_;
    double peak_ = 0;
    // Cached in particle ID order locally or on each sampling slab.
    std::vector<double> pairPhi_;

    bool mixedP3m() const { return mixed_ && gravity::particleSplit(method_); }
    bool periodicResidual() const { return !isolated_ && method_ == gravity::Method::multigrid; }

#include "amr_gravity_p3m.inc"
#include "amr_gravity_local.inc"
#ifdef OCTOII_CUDA
#include "amr_gravity_device.inc"
#endif

    // Both the packed density and force use the original patch ordering
    // within each owner. Rebuild the offsets only on a change of topology.
    void index() {
        counts_.assign(traffic_ ? distributed::sites() : 1, 0);
        offsets_.resize(mesh_.size());
        size_t local = 0;
        for (size_t p = 0; p < mesh_.size(); ++p) {
            auto &count = counts_.at(mesh_.owner(p));
            offsets_[p] = count;
            count += mesh_.region(p).box.volume();
            local += mesh_.owns(p);
        }
        owned_.reset(mesh_, local);
    }

    int fieldWidth(size_t cells) const {
        // O(active cells) storage. Do not expand the entire domain to
        // the resolution of a possibly very small, deeply refined patch.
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
        int const width = fieldWidth(mesh_.cells());
        if (width != width_) {
            int const symmetricCycles = method_ == gravity::Method::multigrid ? 24 : 0;
            if (counts_.size() > 1) {
                poisson_ = std::make_unique<distributed::PeriodicPoisson>(
                    width, length_, constant_, symmetricCycles, ownerGpu_, gravity::meshMethod(method_));
                slabs_.emplace(mesh_, *poisson_, width);
            } else {
                solver_.reset();
                solver_ = std::make_unique<gravity::Solver>(width, length_,
                    gravity::Options{.boundary = isolated_ ? gravity::Boundary::james : gravity::Boundary::periodic,
                        .gravitationalConstant = constant_, .tolerance = 1.e-11,
                        .symmetricCycles = symmetricCycles,
                        .method = gravity::meshMethod(method_)});
            }
            width_ = width;
        }
    }

    static auto views(Buffers const &packets) {
        std::vector<std::span<double const>> in;
        in.reserve(packets.size());
        for (auto const &packet : packets) {
            in.emplace_back(packet);
        }
        return in;
    }

    void gather(double dt, std::span<dark_matter::Particle> initial) {
        if (counts_.size() == 1) {
            prepareSolver();
            std::vector<double> previous;
            if (mixedP3m() && dt > 0) previous.swap(pairPhi_);
            OCTOII_APEX_PHASE(fieldTime, "gravity.deposit");
            project(dt, initial);
            OCTOII_APEX_NEXT(fieldTime, "gravity.solve");
            residual_ = solver_->solve(solver_->scalarSource()).final.relativeResidual;
            OCTOII_APEX_NEXT(fieldTime, "gravity.interpolate");
            interpolate(dt > 0, previous);
            return;
        }

        size_t const me = distributed::rank(), sites = counts_.size();
        size_t const cells = counts_[me];
        bool const step = dt > 0;
        bool const multigrid = method_ == gravity::Method::multigrid;
        bool const residualStep = multigrid && step;
        // Never enter a solve with a missing owner or an invalid cloud.
        auto const prepare = [&](auto const &operation) {
            std::exception_ptr failure;
            double value = 0;
            try {
                value = operation();
            } catch (...) {
                failure = std::current_exception();
            }
            auto const status = distributed::maximum({value, double(bool(failure)), 0, 0});
            if (status[1]) {
                if (failure) {
                    std::rethrow_exception(failure);
                }
                throw std::runtime_error("A peer failed to prepare distributed gravity");
            }
            return status[0];
        };

        auto const stage = [&](auto const &operation) {
            if (ownerGpu_) {
                prepare([&] {
                    operation();
                    return 0.;
                });
            } else {
                operation();
            }
        };

        Buffers out(sites);
        bool const migrate = prepare([&] {
            prepareSolver();
            if (batch_) {
                batch_->useDevice(ownerGpu_);
                auto const old = std::span<double const>(acceleration_);
                batch_->route(mesh_, me, dt, old.subspan(step ? 3 * cells : 0), out, *traffic_);
            }
            return std::any_of(out.begin(), out.end(), [](auto const &v) { return !v.empty(); });
        });
        if (migrate) {
            batch_->receive(distributed::exchangeGravity(std::move(out), *traffic_));
            out = Buffers(sites);
        }
        distributed::SlabParticles clouds(*poisson_, width_, length_, false,
            mixedP3m() ? gravity::p3m::radius : 0);
        size_t const gasSize = (step ? 5 : 4) * cells;
        acceleration_.resize(gasSize + (batch_ ? 3 * batch_->size() : 0));
        auto const gas = std::span<double>(acceleration_).first(gasSize);
        // FFT has no multigrid residual to send. Keep the work slot
        // locally for the particle drift contribution to the gas.
        if (step && !multigrid) std::ranges::fill(gas.subspan(4 * cells), 0.);
        Buffers replies(sites);
        {
            stage([&] {
                OCTOII_APEX_PHASE(packTime, "gravity.pack");
                slabs_->pack(out);
                if (batch_) clouds.pack(*batch_, out);
            });
            // Queries stay on the intersected slabs until interpolation.
            auto packets = distributed::exchangeGravity(std::move(out), *traffic_);
            auto in = views(packets);
            distributed::SlabParticles::MixedField correction;
            decltype(in) queries;
            if (mixedP3m()) {
                queries = in;
                prepare([&] {
                    slabs_->skipGas(queries);
                    auto rho = poisson_->scalarSource();
                    std::fill(rho.begin(), rho.end(), 0.);
                    return clouds.deposit(queries, rho);
                });
                poisson_->solveP3mCorrection(*traffic_);
            }
            peak_ = prepare([&] {
                if (mixedP3m())
                    clouds.mixedCorrection(queries, correction, *traffic_, constant_, method_);
                auto rho = poisson_->scalarSource();
                OCTOII_APEX_PHASE(depositTime, "gravity.deposit");
                slabs_->deposit(in, rho);
                double const peak = batch_ ? clouds.deposit(in, rho) : 0.;
                if (multigrid) fieldWork_.deposit(rho);
                return peak;
            });
            if (!batch_) {
                // Gas interpolation uses the layout alone.
                packets.clear();
            }
            residual_ = poisson_->solve(*traffic_);
            if (multigrid) stage([&] { fieldWork_.finish(*poisson_, width_, length_, constant_, step); });
            stage([&] {
                OCTOII_APEX_PHASE(sampleTime, "gravity.interpolate");
                slabs_->sample(replies, fieldWork_.residualWork(), residualStep, *traffic_, gas,
                    fieldWork_.deviceResidualWork());
            });
            if (batch_) stage([&] {
                if (mixedP3m())
                    clouds.sampleMixed(in, fieldWork_, step, replies, *traffic_, correction, pairPhi_);
                else
                    clouds.sample(in, fieldWork_, step, replies, *traffic_);
            });
        }
        auto const packets = distributed::exchangeGravity(std::move(replies), *traffic_);
        auto in = views(packets);
        stage([&] {
            OCTOII_APEX_PHASE(unpackTime, "gravity.unpack");
            slabs_->unpack(in, gas, residualStep);
            if (batch_) {
                auto const forces = std::span<double>(acceleration_).subspan(gasSize);
                clouds.unpack(*batch_, in, forces, mesh_, *traffic_, [&](Vector const &x, double amount) {
                    auto const [p, i] = host(x);
                    gas[4 * cells + offsets_[p] + i] += amount / cellVolume(p);
                });
            }
        });
    }

    // The acceleration acts on every density mode. For P1 basis functions
    // <xi P1(xi)> = 1/3, so the lever arm includes h rho_1 / (6 rho_0).
    // Recompute it on the second pass instead of caching three more fields.
    void visitForces(size_t p, auto const &visit) {
        using Table = DgModeTable<double, 3, Mesh::order, Degree::total>;
        auto const &[level, box] = mesh_.region(p);
        double const h = length_ / (mesh_.baseWidth() * amr::refinementPower(level));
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

    void solve(double dt = 0, std::span<dark_matter::Particle> initial = {}, double weight = 1.) {
        OCTOII_APEX_PHASE(fieldTime, "gravity.field");
        gather(dt, initial);
        // The force reply carries the potential and (on a step) the
        // projected field and particle work before any particle forces.
        size_t const n = counts_[traffic_ ? distributed::rank() : 0];
        phi_.resize(mesh_.size());
        using Moments = gravity::KickMoments;
        using Sums = Moments::Sums;
        // Send binding with the existing patch moments. Accumulate each
        // in layout order, including cells whose mean density is zero.
        constexpr size_t stride = Sums{}.size() + 1;
        gravity_work::ForceLoop const loop(owned_.size());
        bool const serial = counts_.size() == 1 && loop.drains == 1;
        std::array<long double, stride> total{};
        std::vector<double> rows(serial ? 0 : loop.count * stride);
        auto maximum = loop.maximum([&](size_t j, auto &bounds) {
            size_t const p = owned_[j];
            size_t const cells = mesh_.region(p).box.volume();
            auto const first = acceleration_.begin() + 3 * n + offsets_[p];
            phi_[p].assign(first, first + cells);
            int const width = mesh_.baseWidth() * amr::refinementPower(mesh_.region(p).level);
            auto const &means = mesh_.state(p).getDensity()[0];
            long double energy = 0;
            for (size_t i = 0; i < cells; ++i) {
                energy += means[i] * first[i];
                for (int d = 0; d < 3; ++d) {
                    auto const g = acceleration_[3 * (offsets_[p] + i) + d];
                    bounds[d] = std::max(bounds[d], std::abs(g));
                }
            }
            double const binding = double(0.5L * energy / (double(width) * width * width));
            Moments part;
            visitForces(p, [&](Vector const &x, double mass, Vector const &g, double *) {
                part.add(x, mass, g);
            });
            gravity_work::storeRow(rows, j, total, part.pack(), binding);
            if (dt) {
                for (size_t i = 0; i < cells; ++i) {
                    work_[p][i] += weight * first[n + i];
                }
            }
        });
        acceleration_.erase(acceleration_.begin() + 3 * n, acceleration_.begin() + (dt ? 5 : 4) * n);
        if (poisson_) {
            maximum = distributed::maximum(maximum);
        }
        maximum_ = maximum[0] + maximum[1] + maximum[2];
        auto const account = [&](size_t bytes) {
            traffic_->gravityBytes += bytes;
            ++traffic_->gravityPackets;
        };
        auto const moments = [](auto const &sums) {
            Sums packed;
            std::copy_n(sums.begin(), packed.size(), packed.begin());
            return Moments::unpack(packed);
        };
        auto const finish = [&](auto const &sums) {
            auto const gas = moments(sums);
            double energy = 0;
            gravity::KickCorrection c;
            if (batch_) {
                auto const raw = std::span<double const>(acceleration_).subspan(3 * n);
                c = batch_->balance(gas, raw, energy, mixedP3m());
            } else if (mixedP3m()) {
                c = finishMixed(gas, energy, dt);
            } else if (particles_) {
                energy = particles_->potentialEnergy(*solver_);
                c = particles_->balance(*solver_, gas);
                particles_->finishKick(*solver_, 0.5 * dt);
            } else {
                c = gas.correction();
            }
            binding_ = double(sums.back() + energy / (length_ * length_ * length_));
            return std::array<double, 9>{c.center[0], c.center[1], c.center[2],
                c.translation[0], c.translation[1], c.translation[2],
                c.rotation[0], c.rotation[1], c.rotation[2]};
        };
        auto const prepare = [&](auto const &sums) {
            if (batch_) batch_->fold(moments(sums), *traffic_);
        };
        auto const reply = serial ? (prepare(total), finish(total)) :
            distributed::sumGravityPatches<stride>(mesh_, counts_.size(), std::move(rows), account, finish, prepare);
        gravity::KickCorrection correction;
        for (int d = 0; d < 3; ++d) {
            correction.center[d] = reply[d];
            correction.translation[d] = reply[3 + d];
            correction.rotation[d] = reply[6 + d];
        }
        if (mixed_) {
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
                particleLimit_ = dark_matter::detail::stepLimit(constant_, 1.,
                    mixedP3m() ? gravity::p3m::refinement * width_ : width_,
                    length_, peak_, bounds[0], bounds[1]);
            } else if (!mixedP3m()) {
                particleLimit_ = particles_->stepLimit(constant_);
            }
        }
#ifdef OCTOII_CUDA
        if (ownerGpu_) {
            gravity_work::ownerPhase([&] {
                // Preserve the ordered long-double patch fold above. Keep
                // only the local centroids until the affine update returns.
                std::vector<astro_cuda::hydro::GravityCenter> centers(n);
                for (auto &c : centers) c.x[0] = std::numeric_limits<double>::quiet_NaN();
                forPatches(mesh_.size(), [&](size_t p) {
                    if (!mesh_.owns(p)) return;
                    visitForces(p, [&](Vector const &x, double, Vector, double *out) {
                        auto const i = (out - acceleration_.data()) / 3;
                        std::copy(x.begin(), x.end(), centers[i].x);
                    });
                });
                astro_cuda::hydro::correctOwnerGravity(int(n), centers.data(), reply.data(),
                    acceleration_.data());
                return 0;
            });
        } else
#endif
        {
            forPatches(mesh_.size(), [&](size_t p) {
                if (mesh_.owns(p)) {
                    visitForces(p, [&](Vector const &x, double, Vector g, double *out) {
                        auto const corrected = correction.apply(x, g);
                        std::copy(corrected.begin(), corrected.end(), out);
                    });
                }
            });
        }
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
    void kick(size_t p, Fields &u, double dt, bool first, double *previous = nullptr) {
        auto &adjust = work_[p];
        if (first) {
            adjust.resize(u[3][0].size());
        }
#ifdef OCTOII_CUDA
        if (ownerGpu_) {
            gravity_work::ownerKick(u, acceleration_.data() + 3 * offsets_[p], dt, adjust,
                first ? nullptr : &heat_[p], previous, first ? nullptr : phi_[p].data());
            return;
        }
#else
        (void)previous;
#endif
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
        double const h = length_ / (mesh_.baseWidth() * amr::refinementPower(mesh_.region(p).level));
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
            auto const g = std::span<double const>(acceleration_).subspan(
                3 * counts_[distributed::rank()]);
            std::vector<double> charges;
            batch_->kickEnergy(g, half, charges);
            size_t j = 0;
            for (auto const &body : batch_->bodies()) {
                auto const [p, i] = host(body.particle.position);
                work_[p][i] += charges[j++] / cellVolume(p);
            }
        } else if (mixedP3m()) {
            for (size_t i = 0; i < bodies_.size(); ++i)
                account(bodies_[i], mixedForce(i));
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
            if (mixedP3m()) phi += pairPhi_[out.size()];
            out.push_back(dark_matter::detail::bindingEnergy(body.mass, phi));
        }
    }

    // The device field and the host solver are mutually exclusive. A
    // change of resolution can cross the automatic device threshold.
    void initializeField() {
        index();
#ifdef OCTOII_CUDA
        if constexpr (Mesh::hasTracer)
            if (!mesh_.scale().enabled() && initializeDevice()) return;
#endif
        solve(0, bodies_);
    }

    void materializePotential() {
#ifdef OCTOII_CUDA
        if (device_) {
            phi_.resize(mesh_.size());
            for (size_t p = 0; p < mesh_.size(); ++p) {
                auto const *first = device_->potential(p);
                phi_[p].assign(first, first + mesh_.region(p).box.volume());
            }
        }
#endif
    }

    void particleBindings(std::vector<double> &out) const {
#ifdef OCTOII_CUDA
        if (device_) {
            device_->bindings(out);
            return;
        }
#endif
        bindings(*solver_, bodies_, out);
    }

    bool remap(auto const &change) {
        if (mesh_.partitioned()) {
            throw std::logic_error("Regrid gravity on the synchronized console hierarchy");
        }
        materializePotential();
        gravity_work::BindingRemap const previous(mesh_, phi_, isolated_);
#ifdef OCTOII_CUDA
        if (device_) phi_.clear();
#endif
        if (!change()) {
            return false;
        }
        std::vector<double> old, next;
        if (mixed_) particleBindings(old);
        initializeField();
        if (mixed_) particleBindings(next);
        materializePotential();
        previous.apply(mesh_, length_, bodies_, old, next, phi_, work_, frameScale_);
#ifdef OCTOII_CUDA
        if constexpr (Mesh::hasTracer) {
            if (device_) {
                // Only the means of gas energy changed. The new field remains valid.
                device_->upload(mesh_);
                phi_.clear();
                work_.clear();
            }
        }
#endif
        return true;
    }

public:
    // Construct after initialization or restart. All further mesh changes
    // go through adapt() or regrid() so the gravitational field follows.
    // Keep any supplied particle storage alive and unchanged between calls.
    PeriodicGravity(Mesh &mesh, double length, double constant,
        std::span<dark_matter::Particle> particles, gravity::Method method = gravity::Method::multigrid,
        bool isolated = false)
      : PeriodicGravity(mesh, length, constant, nullptr, particles, !particles.empty(), nullptr,
            method, isolated) {}

    PeriodicGravity(Mesh &mesh, double length, double constant,
        distributed::Result *traffic = nullptr)
      : PeriodicGravity(mesh, length, constant, traffic, {}, false) {}

    // An empty owner still participates in every mixed collective.
    PeriodicGravity(Mesh &mesh, double length, double constant,
        distributed::Result *traffic, std::span<dark_matter::Particle> particles, bool mixed,
        std::vector<distributed::Body> *owned = nullptr,
        gravity::Method method = gravity::Method::multigrid, bool isolated = false)
      : mesh_(mesh)
      , length_(length)
      , constant_(constant)
      , method_(method)
      , isolated_(isolated)
      , traffic_(traffic)
      , mixed_(mixed)
      , bodies_(particles) {
        if (isolated && (!Mesh::isHelmholtz || method != gravity::Method::multigrid))
            throw std::invalid_argument("Isolated AMR gravity requires local Helmholtz multigrid");
        if constexpr (Mesh::isHelmholtz) {
            if (mixed || traffic || mesh.partitioned() || (Mesh::reacting() && length != 1))
                throw std::invalid_argument("Helmholtz gravity requires local gas and a unit box for burning");
        }
        if (!mixed_ && method_ == gravity::Method::treepm)
            throw std::invalid_argument("TreePM requires dark matter particles");
        if (traffic) distributed::PeriodicPoisson::checkMethod(gravity::meshMethod(method_));
        if (mesh.omega().rotating() || (mesh.scale().enabled() &&
                (mixed || isolated || length != 1. || !getOptions().abel.hydro))) {
            throw std::invalid_argument("Expanding gravity requires Abel gas in a periodic unit cube");
        }
        if (owned) {
            batch_.emplace(*owned, length_, particles);
        }
        initializeField();
    }

    // A regrid needs the old leaf binding, never the uniform field.
    void takeEndpoint(distributed::Endpoint &out, bool ownerLocal = false) && {
        publish();
        materializePotential();
        out.phi = std::move(phi_);
        out.device = ownerGpu_;
        if (ownerLocal || distributed::resident) {
            // Each patch owner settles its own binding change after remap.
            if (batch_) batch_->saveBinding();
            return;
        }
#ifdef OCTOII_CUDA
        if (device_) {
            device_->bindings(out.particles);
            return;
        }
#endif
        if (solver_) {
            bindings(*solver_, bodies_, out.particles);
            return;
        }
        auto const me = distributed::rank();
        Buffers outgoing(counts_.size());
        if (me) {
            outgoing[0].reserve(counts_[me]);
            for (auto const &patch : out.phi) {
                outgoing[0].insert(outgoing[0].end(), patch.begin(), patch.end());
            }
            out.phi.clear();
        }
        auto const packets = distributed::exchangeGravity(std::move(outgoing), *traffic_);
        if (batch_) batch_->saveBinding();
        if (me) {
            return;
        }
        auto in = views(packets);
        for (size_t p = 0; p < mesh_.size(); ++p) {
            if (!mesh_.owns(p)) {
                auto &row = in[mesh_.owner(p)];
                size_t const cells = mesh_.region(p).box.volume();
                if (row.size() < cells) {
                    throw std::runtime_error("Incomplete regrid potential");
                }
                out.phi[p].assign(row.begin(), row.begin() + cells);
                row = row.subspan(cells);
            }
        }
        if (batch_) {
            std::move(*batch_).bindings(out.particles);
        } else {
            out.particles.clear();
        }
    }

    // Deferred batches can cross any number of synchronization and topology
    // events. Publish before a host observer reads cells or particle storage.
    void publish() {
#ifdef OCTOII_CUDA
        if constexpr (Mesh::hasTracer) {
            if (device_ && pendingGas_) {
                device_->download(mesh_, pendingParticles_);
                pendingGas_ = pendingParticles_ = false;
            }
        }
#endif
    }

    bool adapt(double threshold, bool publishEnd = true) {
#ifdef OCTOII_CUDA
        if constexpr (Mesh::hasTracer) {
            if (device_) {
                auto const next = device_->taggedLayout(mesh_, threshold);
                if (!next.empty()) return deviceRemap(next, true, publishEnd);
                if (publishEnd) publish();
                return false;
            }
        }
#endif
        auto next = mesh_.taggedLayout(threshold);
        return !next.empty() && remap([&] { return mesh_.applyTaggedLayout(std::move(next)); });
    }

    void regrid(typename Mesh::Layout const &layout, bool publishEnd = true) {
#ifdef OCTOII_CUDA
        if constexpr (Mesh::hasTracer) {
            if (device_) {
                deviceRemap(layout, false, publishEnd);
                return;
            }
        }
#endif
        remap([&] {
            mesh_.regrid(layout);
            return true;
        });
    }

    double potential(size_t p, size_t i) const {
#ifdef OCTOII_CUDA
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
    double expansionWork() const { return expansionWork_; }
    Vector acceleration(size_t p, size_t i) const {
        // Offsets start at zero on each owner. A remote offset can alias
        // a perfectly valid local cell even when it fits in the buffer.
        if (p >= offsets_.size() || !mesh_.owns(p) || i >= size_t(mesh_.region(p).box.volume())) {
            throw std::out_of_range("Expected a local AMR gravity cell");
        }
#ifdef OCTOII_CUDA
        if (device_) return device_->acceleration(p, i);
#endif
        return localAcceleration(p, i);
    }

    bool resident() const {
#ifdef OCTOII_CUDA
        return bool(device_);
#else
        return false;
#endif
    }

    double advance(double time, double finalTime, TimeStepping stepping) {
        double const dt = advanceOne(time, finalTime, stepping);
        publish();
        return dt;
    }

    // A caller may keep all stages and endpoints on the device until
    // the next event requiring an observable host state.
    distributed::Result advanceBatch(double time, double end, int cycles, TimeStepping stepping,
        bool publishEnd = true) {
        distributed::Result result{time};
        result.initialPotential = binding_;
        expansionWork_ = 0.;
        try {
            while (result.time < end && result.cycles < cycles) {
                double const dt = advanceOne(result.time, end, stepping);
                result.time = Mesh::Grid::stepEndTime(result.time, dt, end);
                ++result.cycles;
                result.fineSteps += mesh_.lastFineSteps();
                result.updates += mesh_.lastCellUpdates();
                if constexpr (requires { mesh_.lastSourceHeat(); })
                    if (Mesh::reacting()) result.sourceHeat += mesh_.lastSourceHeat();
            }
        } catch (...) {
            publish();
            throw;
        }
        if (publishEnd) publish();
        result.finalPotential = binding_;
        result.expansionWork = expansionWork_;
        result.residual = residual_;
        result.poissonWidth = width_;
        return result;
    }

private:
    double advanceOne(double time, double finalTime, TimeStepping stepping) {
#ifdef OCTOII_CUDA
        if constexpr (Mesh::hasTracer) {
            if (device_) {
                double const dt = device_->advance(mesh_, time, finalTime, stepping);
                pendingGas_ = true;
                pendingParticles_ = mixed_;
                binding_ = device_->binding();
                residual_ = device_->residual();
                return dt;
            }
        }
#endif
        // Hydro uses a unit cube. Divide physical time by L, with velocities
        // unchanged. RAMSES-style time centering uses old and new gravity
        // on either side of a complete synchronized (possibly subcycled) step.
        double const remaining = finalTime - time;
        double const allowed = std::min(remaining, particleLimit_);
        double const limit = allowed / length_;
        bool const scaled = mesh_.scale().enabled();
        typename Mesh::Kick::Clocks clocks{};
        work_.resize(mesh_.size());
        typename Mesh::Kick const source{
            [&](size_t p, Fields &u, double half) {
                // Replace a rejected trial's work when hydro retries.
                kick(p, u, length_ * half, true);
            },
            length_ * maximum_, true, length_, scaled ? &clocks : nullptr};
        double const dt = scaled ? mesh_.advance(time, finalTime, stepping, source) :
                                   mesh_.advance(0., limit, stepping, source);
        double const physical = scaled ? dt : (dt == limit ? allowed : length_ * dt);
        if (!(time + physical > time)) {
            throw std::runtime_error("Euler-Poisson time step stalled");
        }
        // Only move particles once hydro has accepted the step, keeping
        // retries and all fine substeps on the old gravitational field.
        if (mixed_ || periodicResidual()) {
            if (poisson_)
                fieldWork_.save(*poisson_, width_, std::span<dark_matter::Particle const>{}, mixed_);
            else
                fieldWork_.save(*solver_, width_, bodies_);
        }
#ifdef OCTOII_CUDA
        if (ownerGpu_) {
            gravity_work::ownerPhase([&] {
                particleKick(0.5 * physical);
                return 0;
            });
            auto mid = std::move(phi_);
            solve(physical);
            gravity_work::ownerPhase([&] {
                particleKick(-0.5 * physical);
                heat_.resize(mesh_.size());
                forPatches(mesh_.size(), [&](size_t p) {
                    if (mesh_.owns(p))
                        kick(p, mesh_.state(p), 0.5 * physical, false, mid[p].data());
                });
                return 0;
            });
            mesh_.exchangeGravityPotential(mid);
            gravity_work::ownerSettle(mesh_, mid, heat_, work_);
            return physical;
        }
#endif
        // Poisson uses a^3 rho and returns phi_0 = a phi_phys. Over a
        // supercomoving drift the integrated force weight is integral dt/a.
        // Center the face and residual work with the same mean scale.
        auto const &interval = clocks.interval;
        double const impulse = scaled ? interval.conformal : physical;
        double const weight = scaled ? impulse / interval.supercomoving : 1.;
        double const old = binding_;
        particleKick(0.5 * physical);
        auto mid = std::move(phi_);
        solve(physical, {}, weight);
        if (scaled) {
            // Delta(E_s + a W) = heat_s + integral W da, W = <rho_s phi_0>/2.
            frameScale_ = interval.end.a;
            expansionWork_ += (weight - clocks.startScale) * old + (frameScale_ - weight) * binding_;
        }
        particleKick(-0.5 * physical);
        forPatches(mesh_.size(), [&](size_t p) {
            if (mesh_.owns(p)) {
                kick(p, mesh_.state(p), 0.5 * impulse, false);
                for (size_t i = 0; i < mid[p].size(); ++i) {
                    mid[p][i] = (0.5 * weight) * (mid[p][i] + phi_[p][i]);
                }
            }
        });
        mesh_.exchangeGravityPotential(mid);
        if constexpr (Mesh::isHelmholtz)
            mesh_.outflowPotential(mid);
        mesh_.visitMassFluxes([&](Cell l, Cell r, double dl, double dr) {
            // Both sides see the same mass transfer, scaled by their
            // own volumes. A fine mortar replaces the coarse flux.
            double const difference = mid[l.patch][l.index] - mid[r.patch][r.index];
            if constexpr (Mesh::isHelmholtz) {
                if (mesh_.spatialIndex().topology().physical[0]) {
                    // At a stellar surface a half share can charge the
                    // atmosphere more than its entire internal energy.
                    // Split the same integrated work by adjacent density,
                    // equivalent to moving Phi_face toward the tenuous side.
                    double const a = mesh_.state(l.patch)[3][0][l.index];
                    double const b = mesh_.state(r.patch)[3][0][r.index];
                    double const scale = difference / (a + b);
                    work_[l.patch][l.index] += dl * (scale * a);
                    work_[r.patch][r.index] += dr * (scale * b);
                    return;
                }
            }
            double const drop = 0.5 * difference;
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

#include "amr_gravity_dispatch.ipp"

}    // namespace amr

namespace problems {

void runAmrGravity(Run const &run);

}    // namespace problems
