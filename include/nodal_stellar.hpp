// Isolated 3D Euler-Poisson evolution on cubic LGL elements.
#pragma once

#include "nodal_stellar_state.hpp"

namespace nodal::stellar {

// The scalar control and SimdHydro share the same vacuum treatment,
// equilibrium reconstruction, gravitational work and conservative repairs.
template <class Mesh, class Kernel = void>
struct Evolution {
    Mesh &m;
    bool hllc, balanced, allFV;
    bool conserveMomentum = true, neighborHeat = false, conserveAngular = true;
    // Single-change controls for the standalone surface accuracy study.
    bool surfacePenalty = true, effectiveLift = true;
    bool simdSurface = !std::is_void_v<Kernel>;
    State const *reference = nullptr;
    V spin{};
    std::vector<unsigned char> modelSurface;
    V drift{};
    bool fitted = false;
    Gas moving;
    Impulse modelMomentum{};

    V arm(int i, double t) const {
        V x = m.geo[i].x;
        for (int d = 0; d < 3; ++d)
            x[d] -= t * drift[d];
        return x;
    }

    // Borrow the fixed profile for the lifetime of the evolution.
    void setReference(State const &&, V const &) = delete;
    void setReference(State const &model, V const &omega) {
        model.requireSize(m.n);
        reference = &model;
        spin = omega;
        fitted = false;
        drift = {};
        moving.clear();
        classify(model.u);
    }
    void classify(Gas const &gas) {
        modelSurface.resize(m.cells);
        for (int b = 0; b < m.cells; ++b) {
            double lo = std::numeric_limits<double>::max(), hi = 0;
            for (int i = b * N; i < (b + 1) * N; ++i) {
                lo = std::min(lo, gas[i][rho]);
                hi = std::max(hi, gas[i][rho]);
            }
            modelSurface[b] = lo <= .02 * hi;
        }
    }
    // The star starts centered on the origin. Rigid rotation vanishes there.
    // Average all eight coincident traces once. No prescribed boost or density
    // profile is needed, and a stationary model never seeds diffuse gas.
    void fitTranslation(State const &s) {
        fitted = true;
        Impulse momentum{};
        long double mass = 0;
        for (int corner = 0; corner < 8; ++corner) {
            int i = m.center;
            for (int a = 0; a < 3; ++a)
                if (corner & (1 << a))
                    i += 3 * stride[a] - N * m.step[a];
            auto const &u = s.u[i];
            mass += u[rho];
            for (int a = 0; a < 3; ++a)
                momentum[a] += u[a];
        }
        if (!mass || !reference->u[m.center][rho])
            return;
        for (int a = 0; a < 3; ++a)
            drift[a] = double(momentum[a] / mass);
        if (drift != V{})
            moving.resize(m.n);
    }

    // Reconstruct the rotating background at the stage center. Only the
    // Bernoulli level and the isentrope come from the recovered SCF model.
    // Use the live potential and gradient without a second Poisson solve.
    void track(State const &s) {
        if (!fitted)
            fitTranslation(s);
        if (moving.empty())
            return;
        auto const &c = reference->u[m.center];
        double const h0 = gammaGas * pressure(c) / (gm * c[rho]);
        double const level = h0 + reference->phi[m.center];
        double const ratio = c[tau] / c[rho];
        modelMomentum = {};
        for (int i = 0; i < m.n; ++i) {
            auto const v = cross(spin, arm(i, s.time));
            double const h = std::max(0., level - s.phi[i] + .5 * norm2(v));
            double const density = c[rho] * power32(h / h0);
            auto &u = moving[i];
            u[rho] = density;
            u[tau] = ratio * density;
            for (int d = 0; d < 3; ++d) {
                u[d] = density * v[d];
                if (density) {
                    if (std::abs(m.geo[i].x[d]) >= (m.M * m.h) / 2)
                        throw std::domain_error("moving model touches the box boundary");
                    modelMomentum[d] += m.geo[i].w * u[d];
                }
            }
            u[E] = density * (h / gammaGas + .5 * norm2(v));
        }
        classify(moving);
    }
    Transport transport = Transport::directed;
    std::vector<Surface> surface;
    EnergyPolicy policy = EnergyPolicy::positive;
    std::array<double, 4> invWidth;
    std::vector<Patch> patches;
    Values predicted;
    Stats stats;
#ifdef ASTROTIGER_STELLAR_LIMITER_AUDIT
    // Diagnostic builds only. Receive the same internal face and signed
    // correction in both kernels, before the independent positivity check.
    std::function<double(Patch const &, int, int, int, int, double, double)> densityAudit;
#endif
#ifdef ASTROTIGER_NODAL_TIMING
    // Count the work of rejected steps too. The physical statistics roll back.
    std::chrono::steady_clock::duration fieldTime{};
    std::size_t fieldSolves = 0;
#endif
    Evolution(Mesh &mesh, bool contact, bool wb, bool fv)
      : m(mesh)
      , hllc(contact)
      , balanced(wb)
      , allFV(fv)
      , predicted(m.n) {
        if (getOptions().hydro.dualEnergy.pressureSwitch != 0)
            throw std::invalid_argument(
                "Stellar equilibrium requires hydro.dualEnergy.pressureSwitch = 0");
        for (int j = 0; j < 4; j++)
            invWidth[j] = 2 / (m.h * Line::weights[j]);
        patches.reserve(m.cells / 10);
    }

#include "nodal_stellar_predictor.inc"

    // Exchange gas only between wet neighbors in the FV surface elements.
    // Use the same face potential as in the hydrostatic flux. The donor
    // pays for a potential rise and the recipient keeps any released heat.
    double allowance(State const &s, State const &out, int i, int k) const {
        auto const &u = out.u[i];
        auto const &v = out.u[k];
        if (!u[rho] || !v[rho])
            return 0;
        double const heat = internalEnergy(u);
        double const rise = std::max(0., s.phi[k] - s.phi[i]);
        // At most one outgoing link per axis. Reserve 10% of the donor
        // even if all three directions exhaust their allowances.
        return 0.3 * std::min(m.geo[i].w * u[rho], m.geo[k].w * v[rho]) *
            (heat / (heat + u[rho] * rise));
    }
    void collect(State const &s, State const &out, int base, V const &miss, TransportBudget &sum) {
        surface.push_back(Surface{.local = miss, .base = base});
        collect(s, out, surface.back(), sum);
    }
    void scalarCapacity(State const &s, State const &out, Surface &q) const {
        int const base = q.base;
        HLLC::forEachLine([&](int a, int start, int step) {
            for (int j = 0; j < 3; ++j) {
                int const i = base + start + step * j, k = i + step;
                double const gap = m.geo[k].x[a] - m.geo[i].x[a];
                q.right[a] += gap * allowance(s, out, i, k);
                q.left[a] += gap * allowance(s, out, k, i);
            }
        });
    }
    void collect(State const &s, State const &out, Surface &q, TransportBudget &sum) {
        V const miss = q.local;
        if constexpr (!std::is_void_v<Kernel>) {
            if (simdSurface && Kernel::width > 1)
                Kernel::capacity(*this, s, out, q);
            else
                scalarCapacity(s, out, q);
        } else {
            scalarCapacity(s, out, q);
        }
        for (int a = 0; a < 3; ++a) {
            // Limit local preferences in very dilute cells. The pooled
            // remainder still has access to the full admissible interval.
            constexpr double preference = 0.04;
            q.local[a] = transport == Transport::pooled ?
                0. :
                std::clamp(miss[a], -preference * q.left[a], preference * q.right[a]);
            if (transport == Transport::directed) {
                sum.wantRight[a] += std::max(q.local[a], 0.);
                sum.wantLeft[a] += std::max(-q.local[a], 0.);
            }
            sum.missing[a] += miss[a] - q.local[a];
            sum.right[a] += q.right[a] - q.local[a];
            sum.left[a] += q.left[a] + q.local[a];
            sum.fv[a] += miss[a];
        }
    }
    void scalarTransfer(State const &s, State const &out, int base, V const &factor,
        std::array<U, N> &change) {
        auto &audit = stats.flux;
        HLLC::forEachLine([&](int a, int start, int step) {
            if (!factor[a])
                return;
            for (int j = 0; j < 3; ++j) {
                int i = base + start + j * step, k = i + step;
                if (factor[a] < 0)
                    std::swap(i, k);
                auto const &u = out.u[i];
                double const amount = std::abs(factor[a]) * allowance(s, out, i, k);
                if (!amount)
                    continue;
                U const packet = (amount / u[rho]) * u;
                U cost = packet, credit = packet;
                double const rise = s.phi[k] - s.phi[i];
                cost[E] += amount * std::max(0., rise);
                credit[E] += amount * std::max(0., -rise);
                change[i - base] -= (1 / m.geo[i].w) * cost;
                change[k - base] += (1 / m.geo[k].w) * credit;
                audit.sent[a] += 0.6L * amount * (m.geo[k].x[a] - m.geo[i].x[a]);
                audit.exchanged += 0.6L * amount;
            }
        });
    }
    void transportMass(State const &s, State &out, TransportBudget const &sum) {
        V share{}, preferred{};
        // The directed scheme uses only edges aligned with the net
        // transport defect. It cannot create canceling currents in an
        // expanding or stationary star whose net defect vanishes.
        auto &audit = stats.flux;
        for (int a = 0; a < 3; ++a) {
            long double rem = sum.missing[a];
            long double room = rem > 0 ? sum.right[a] : sum.left[a];
            if (transport == Transport::directed) {
                long double const net = sum.fv[a] + sum.dg[a];
                long double const wanted = net > 0 ? sum.wantRight[a] : sum.wantLeft[a];
                long double const used = std::min(wanted, std::abs(net));
                preferred[a] = wanted ? std::copysign(double(used / wanted), double(net)) : 0.;
                rem = std::copysign(std::abs(net) - used, net);
                // sum.right and sum.left already account for all signed
                // preferences. Remove the opposite sign from the budget.
                room = net > 0 ? sum.right[a] - sum.wantLeft[a] : sum.left[a] - sum.wantRight[a];
            }
            if (std::abs(rem) > room)
                throw std::domain_error("insufficient FV moment capacity");
            share[a] = rem ? double(rem / room) : 0;
            audit.peakShare = std::max(audit.peakShare, std::abs(share[a]));
            audit.remaining[a] += 0.6L * rem;
            audit.before[a] += 0.6L * sum.fv[a];
            audit.dg[a] += 0.6L * sum.dg[a];
        }
        for (auto const &q : surface) {
            int const base = q.base;
            std::array<U, N> change{};
            V factor{};
            for (int a = 0; a < 3; ++a) {
                double const b = share[a];
                double const first = transport != Transport::directed ? q.local[a] :
                    preferred[a] * q.local[a] > 0 ? std::abs(preferred[a]) * q.local[a] :
                                                    0.;
                double const target = first + b * (b > 0 ? q.right[a] - first : q.left[a] + first);
                double const available = target > 0 ? q.right[a] : q.left[a];
                factor[a] = available ? std::clamp(target / available, -1., 1.) : 0.;
            }
            if constexpr (!std::is_void_v<Kernel>) {
                if (simdSurface && Kernel::width > 1)
                    Kernel::transfer(*this, s, out, base, factor, change);
                else
                    scalarTransfer(s, out, base, factor, change);
            } else {
                scalarTransfer(s, out, base, factor, change);
            }
            for (int j = 0; j < N; ++j) {
                auto &u = out.u[base + j];
                u += change[j];
                check(u, "FV moment transfer");
                if (u[rho])
                    audit.minHeat = std::min(audit.minHeat, internalEnergy(u));
            }
        }
    }
    // Write e = E/rho. Cauchy-Schwarz gives (sum |v_d| + 3c)^2
    // <= (6 + 9 gamma (gamma-1)) e = 16 e for this gas. Use the
    // narrowest LGL subcell in each direction and the Euler stage dt.
    double specificEnergyLimit(double dt) const {
        double const lambda = dt * invWidth[0];
        constexpr double courant = .9;
        return (courant * courant) / (16 * lambda * lambda);
    }

    struct Reservoir {
        long double room = 0, deposit = 0, mass = 0, extra = 0;
    };
    std::vector<Reservoir> reservoirs;
    // Every element reserves its own capacity first. Transfer any remainder
    // once to adjacent elements, never forwarding heat from a neighbor.
    void settleHeat(double reserve) {
        for (int b = 0; b < m.cells; ++b) {
            auto &r = reservoirs[b];
            if (r.deposit <= r.room)
                continue;
            long double const need = r.deposit - r.room;
            std::array<int, 6> targets;
            int count = 0;
            long double available = 0, neighborMass = 0;
            for (int d = 0; d < 3; ++d)
                for (int sign : {-1, 1}) {
                    int const k = m.neighbor(b, d, sign);
                    if (k >= 0 && reservoirs[k].mass > 0) {
                        targets[count++] = k;
                        neighborMass += reservoirs[k].mass;
                        available += std::max(0.L, reservoirs[k].room - reservoirs[k].deposit);
                    }
                }
            // Use only headroom left after every element has paid itself.
            // If the first tier fills, split the rest by wet mass over the
            // source and its faces. This spends a separate, strictly bounded
            // reserve, shared by all requests touching each recipient.
            long double const tx = std::min(need, available);
            long double const fraction = tx ? tx / available : 0;
            long double const rest = need - tx;
            long double const extra = rest / (r.mass + neighborMass);
            if (rest > 0) {
                ++stats.saturated;
                stats.residualHeat += rest;
                r.extra += extra;
                if (r.extra > reserve)
                    throw std::domain_error("Courant capacity");
            }
            for (int j = 0; j < count; ++j) {
                auto &v = reservoirs[targets[j]];
                if (v.room > v.deposit)
                    v.deposit = std::min(v.room, v.deposit + fraction * (v.room - v.deposit));
                v.extra += extra;
                if (v.extra > reserve)
                    throw std::domain_error("Courant capacity");
            }
            r.deposit = r.room;
            stats.faceEnergy += tx + extra * neighborMass;
            if (count)
                ++stats.faceReturns;
        }
    }

    void project(State const &s, State &out, Impulse defect, Impulse torque = {}, double dt = 0.) {
        bool const limit = dt > 0 && !moving.empty() && policy == EnergyPolicy::positive;
        double const ceiling = limit ? specificEnergyLimit(dt) : 0.;
        // Leave 10% of the specific-energy ceiling for saturated patches.
        double const bound = .9 * ceiling;
        if (limit) {
            reservoirs.resize(m.cells);
            std::fill(reservoirs.begin(), reservoirs.end(), Reservoir{});
        }
        RotationFit fit;
        auto &audit = stats.momentum;
        long double capacity = 0;
        // The density limiter has finished using this workspace.
        auto &slack = predicted;
        for (int i = 0; i < m.n; ++i) {
            auto &u = out.u[i];
            auto const &v = s.u[i];
            if (!u[rho] && !v[rho])
                continue;
            long double const w = m.geo[i].w;
            if (limit && u[rho]) {
                reservoirs[i / N].mass += w * u[rho];
                double const cap = bound * u[rho];
                if (u[E] > cap) {
                    // At fixed density scaling (m,E) by f < 1 scales
                    // kinetic energy by f^2. The resulting heat is positive.
                    ++stats.limitedSpeeds;
                    stats.peakLimitedSpecific = std::max(stats.peakLimitedSpecific, u[E] / u[rho]);
                    reservoirs[i / N].deposit += w * (static_cast<long double>(u[E]) - cap);
                    double const f = cap / u[E];
                    for (int d = 0; d < 3; ++d)
                        u[d] *= f;
                    u[E] = cap;
                } else
                    reservoirs[i / N].room += w * (static_cast<long double>(cap) - u[E]);
            }
            Impulse change{};
            for (int d = 0; d < 3; ++d) {
                change[d] = w * (static_cast<long double>(u[d]) - v[d]);
                defect[d] += change[d];
            }
            if (conserveAngular)
                addMoment(torque, m.geo[i].x, change);
            if (!u[rho])
                continue;
            // A ball of radius 0.9 I / sqrt(2 E / rho) around m is contained
            // in |m'|^2 <= 2 rho (E - 0.1 I). Cold nodes get less impulse.
            double const internal = internalEnergy(u);
            slack[i] = 0.9 * internal * std::sqrt(0.5 * u[rho] / u[E]);
            capacity += w * slack[i];
            if (conserveAngular)
                fit.add(m.geo[i].x, w * slack[i]);
        }
        if (limit) {
            for (auto const &r : reservoirs)
                stats.returnedEnergy += r.deposit;
            settleHeat(ceiling - bound);
        }
        long double const size = magnitude(defect);
        if (!(size <= capacity && std::isfinite(capacity)))
            throw std::domain_error("insufficient momentum capacity");
        audit.peakDefect = std::max(audit.peakDefect, size);
        if (conserveAngular)
            audit.peakTorque = std::max(audit.peakTorque, magnitude(torque));
        if (capacity == 0) {
            if (limit)
                for (auto const &r : reservoirs)
                    if (r.deposit || r.extra)
                        throw std::domain_error("Courant capacity");
            if (conserveAngular && magnitude(torque) != 0)
                throw std::domain_error("no angular capacity");
            return;
        }
        audit.peakUsage = std::max(audit.peakUsage, size / capacity);
        V direction{}, center{}, spin{};
        if (conserveAngular) {
            auto const omega = fit.fit(capacity, defect, torque, center);
            for (int d = 0; d < 3; ++d)
                spin[d] = double(omega[d]);
        }
        for (int d = 0; d < 3; ++d)
            direction[d] = double(-defect[d] / capacity);
        double heatFraction = 0, extra = 0;
        long double residual = 0;
        for (int i = 0; i < m.n; ++i) {
            if (limit && i % N == 0) {
                stats.roundingEnergy += std::abs(residual);
                auto const &r = reservoirs[i / N];
                residual = r.deposit + r.extra * r.mass;
                heatFraction = r.deposit ? double(r.deposit / r.room) : 0.;
                extra = double(r.extra);
            }
            auto &u = out.u[i];
            if (!u[rho])
                continue;
            // The impulse budget used the pre-deposit thermal reserve.
            if (heatFraction || extra) {
                double const old = u[E], cap = bound * u[rho];
                u[E] = std::min(cap, old + heatFraction * (cap - old)) + extra * u[rho];
                if (extra && u[E] > ceiling * u[rho])
                    throw std::domain_error("Courant capacity");
                residual -= m.geo[i].w * (static_cast<long double>(u[E]) - old);
            }
            V correction = direction;
            if (conserveAngular) {
                V arm{};
                for (int d = 0; d < 3; ++d)
                    arm[d] = m.geo[i].x[d] - center[d];
                auto const turn = cross(spin, arm);
                for (int d = 0; d < 3; ++d)
                    correction[d] += turn[d];
                double const fraction = std::sqrt(norm2(correction));
                if (!(fraction <= 1.))
                    throw std::domain_error("insufficient rotational heat reserve");
                audit.peakUsage = std::max(audit.peakUsage, static_cast<long double>(fraction));
            }
            for (int d = 0; d < 3; ++d)
                u[d] += slack[i] * correction[d];
            double const heat = internalEnergy(u);
            if (!(heat > 0))
                throw std::domain_error("momentum projection");
            if (extra) {
                stats.maxReserveSpecific = std::max(stats.maxReserveSpecific, u[E] / u[rho]);
                double const speed = dt * invWidth[0] *
                    ((std::abs(u[0]) + std::abs(u[1]) + std::abs(u[2])) / u[rho] +
                        3 * std::sqrt(gammaGas * gm * heat / u[rho]));
                stats.maxReserveCourant = std::max(stats.maxReserveCourant, speed);
            }
            audit.minThermal = std::min(audit.minThermal, heat);
            audit.minFraction = std::min(audit.minFraction, heat / u[E]);
        }
        stats.roundingEnergy += std::abs(residual);
    }
    // Midpoint mass work leaves half the antisymmetric pairing of the two
    // fields in gas + binding energy. It vanishes for reciprocal gravity.
    // For the multipole solve, share just this defect in proportion to
    // resolved heat. Preserve vacuum, momentum and the entropy tracer.
    void balanceBinding(State const &s, State &out) {
        long double correction = 0, heat = 0;
        for (int i = 0; i < m.n; ++i) {
            long double const r = s.u[i][rho], p = s.phi[i], w = m.geo[i].w;
            correction += w * ((out.u[i][rho] - r) * p - r * (out.phi[i] - p));
            if (out.u[i][rho] > 0)
                heat += w * internalEnergy(out.u[i]);
        }
        if (correction == 0)
            return;
        if (!(heat > 0))
            throw InsufficientHeat(HeatPhase::work);
        double const fraction = double(0.5L * correction / heat);
        if (!(fraction > -1))
            throw InsufficientHeat(HeatPhase::work);
        stats.peakBindingCorrection =
            std::max(stats.peakBindingCorrection, std::abs(correction) / 2);
        for (auto &u : out.u) {
            if (u[rho] > 0) {
                u[E] += fraction * internalEnergy(u);
                check(u, "Hermite binding work");
            }
        }
    }

    void fe(State const &s, State &out, double dt) {
        s.requireSize(m.n);
        out.requireSize(m.n);
        if (&out == &s || &out == reference)
            throw std::invalid_argument("Euler stage requires a distinct output state");
        STELLAR_REGION(hydro_other);
        if (!reference)
            return stage(s, out, dt);
        track(s);
        auto const saved = stats;
        try {
            stage(s, out, dt);
        } catch (InvalidPredictor const &) {
            // A rotating residual can drain a node which is still wet
            // in the model. Restart from the unchanged stage input.
            // Withdraw the subtraction on the whole mesh so every face
            // has a single flux, with a consistent gravitational work term.
            stats = saved;
            ++stats.fallbacks;
            auto const *model = reference;
            reference = nullptr;
            try {
                stage(s, out, dt);
            } catch (...) {
                reference = model;
                throw;
            }
            reference = model;
        }
    }
    void stage(State const &s, State &out, double dt) {
        ++stats.stages;
        out.time = s.time + dt;
        patches.clear();
        surface.clear();
        pending.clear();
        TransportBudget sum;
        // The offset rotating profile on this grid can have nonzero net
        // momentum. The centroid must follow the full physical momentum.
        if (reference && !moving.empty())
            for (int d = 0; d < 3; ++d)
                sum.dg[d] = dt * modelMomentum[d];
        out.u = s.u;
        out.escapedMass = s.escapedMass;
        out.escapedEnergy = s.escapedEnergy;
        Impulse boundary{}, torque{};
        // The destination potential is scratch until field(out). Resolve heat
        // debts before measuring FV donor capacity or limiting DG fluxes.
        HeatExchange predictorHeat(neighborHeat ? &out.phi : nullptr);
        for (int b = 0; b < m.cells; ++b)
            predictor(s, out, b, dt, boundary, torque, sum, predictorHeat);
        if constexpr (!std::is_void_v<Kernel>) {
            STELLAR_REGION(dg_predict);
            Kernel::predict(*this, s, out, dt, sum, predictorHeat);
            STELLAR_REGION(hydro_other);
            // Neighbors can draw on the same heat reserve. Restore the
            // scalar donor order after batching the DG requests separately.
            auto &requests = predictorHeat.pending;
            std::sort(requests.begin(), requests.end(),
                [](auto const &x, auto const &y) { return x.base < y.base; });
        }
        predictorHeat.settle(m, out.u, stats.transport, HeatPhase::predictor);
        settleRemainders(s, out, sum);
        STELLAR_REGION(fv_capacity);
        {
#ifdef ASTROTIGER_SURFACE_TIMING
            stellar_profile::SurfaceTimer capacityTimer;
#endif
            for (auto &q : surface)
                collect(s, out, q, sum);
        }
        if constexpr (!std::is_void_v<Kernel>) {
            STELLAR_REGION(dg_correct);
            Kernel::correct(*this, s, out, dt, sum);
        } else {
            for (auto const &p : patches)
                correct(s, out, p, dt, sum);
        }
        if (transport != Transport::original) {
            for (int a = 0; a < 3; ++a)
                sum.missing[a] += sum.dg[a];
            STELLAR_REGION(fv_transport);
#ifdef ASTROTIGER_SURFACE_TIMING
            stellar_profile::SurfaceTimer transportTimer;
#endif
            transportMass(s, out, sum);
        }
#ifdef ASTROTIGER_NODAL_TIMING
        auto const fieldStart = std::chrono::steady_clock::now();
#endif
        STELLAR_REGION(deposit);
        m.field(out);
#ifdef ASTROTIGER_NODAL_TIMING
        fieldTime += std::chrono::steady_clock::now() - fieldStart;
        ++fieldSolves;
#endif
        STELLAR_REGION(gas_work);
        // The density limiter is done. Reuse its scratch space for the reserves.
        HeatExchange exchange(neighborHeat ? &predicted : nullptr);
        for (int base = 0; base < m.n; base += N) {
            WorkBudget budget;
            auto const apply = [&](int j, double c) {
                auto &u = out.u[base + j];
                if (policy != EnergyPolicy::original)
                    budget.propose(u, j, c, stats.work);
                else {
                    u[E] += c;
                    check(u, "gravity work");
                }
            };
            if constexpr (!std::is_void_v<Kernel>) {
                Kernel::work(s, out, base, apply);
            } else {
                for (int j = 0; j < N; ++j) {
                    int const i = base + j;
                    apply(j, -0.5 * (out.u[i][rho] - s.u[i][rho]) * (out.phi[i] - s.phi[i]));
                }
            }
            if (policy != EnergyPolicy::original)
                budget.finish(m, out.u, base, stats.work, HeatPhase::work, &exchange);
        }
        exchange.settle(m, out.u, stats.work, HeatPhase::work);
        if constexpr (requires { m.gravity.reciprocal(); }) {
            if (!m.gravity.reciprocal())
                balanceBinding(s, out);
        }
        for (int d = 0; d < 3; ++d) {
            out.escaped[d] = s.escaped[d] + boundary[d];
            out.escapedL[d] = s.escapedL[d] + torque[d];
        }
        STELLAR_REGION(projection);
        if (conserveMomentum)
            project(s, out, boundary, torque, dt);
    }
    void mix(State const &a, State const &b, double t, State &out) {
        STELLAR_REGION(rk_mix);
        out.time = a.time + t * (b.time - a.time);
        out.escapedMass = a.escapedMass + t * (b.escapedMass - a.escapedMass);
        out.escapedEnergy = a.escapedEnergy + t * (b.escapedEnergy - a.escapedEnergy);
        HeatExchange exchange(neighborHeat ? &predicted : nullptr);
        for (int d = 0; d < 3; ++d) {
            out.escaped[d] = a.escaped[d] + t * (b.escaped[d] - a.escaped[d]);
            out.escapedL[d] = a.escapedL[d] + t * (b.escapedL[d] - a.escapedL[d]);
        }
        for (int base = 0; base < m.n; base += N) {
            WorkBudget budget;
            auto const apply = [&](int j, double c) {
                auto &u = out.u[base + j];
                if (policy != EnergyPolicy::original)
                    budget.propose(u, j, c, stats.mixing);
                else {
                    u[E] += c;
                    check(u, "RK mix");
                }
            };
            if constexpr (!std::is_void_v<Kernel>) {
                Kernel::mixFields(a, b, t, out, base, apply);
            } else {
                for (int j = 0; j < N; ++j) {
                    int const i = base + j;
                    // out may alias b at the fifth Euler stage.
                    U const du = b.u[i] - a.u[i];
                    double const dp = b.phi[i] - a.phi[i];
                    out.u[i] = a.u[i] + t * du;
                    apply(j, 0.5 * t * (1 - t) * du[rho] * dp);
                    out.phi[i] = a.phi[i] + t * dp;
                    for (int d = 0; d < 3; ++d)
                        out.g[i][d] = a.g[i][d] + t * (b.g[i][d] - a.g[i][d]);
                }
            }
            if (policy != EnergyPolicy::original)
                budget.finish(m, out.u, base, stats.mixing, HeatPhase::mixing, &exchange);
        }
        exchange.settle(m, out.u, stats.mixing, HeatPhase::mixing);
    }
    void advance(State &s, double dt, State &a, State &b, State &anchor, int level = 0) {
        if (level == 0) {
            if (!(dt > 0 && std::isfinite(dt)))
                throw std::invalid_argument("Expected a finite positive time step");
            anchor.requireSize(m.n);
            b.requireSize(m.n);
            if (&s == &a || &s == &b || &s == &anchor || &a == &b || &a == &anchor ||
                &b == &anchor || reference == &s || reference == &a || reference == &b ||
                reference == &anchor)
                throw std::invalid_argument("SSPRK states and equilibrium must be distinct");
        }
        Stats const saved = stats;
        try {
            fe(s, a, dt / 6);
            for (int j = 2; j <= 10; ++j) {
                fe(a, b, dt / 6);
                std::swap(a, b);
                if (j == 5) {
                    mix(s, a, 0.9, anchor);
                    mix(s, a, 0.4, a);
                }
            }
            mix(anchor, a, 0.6, b);
            std::swap(s, b);
        } catch (std::domain_error const &error) {
            if (level >= 8)
                throw;
            stats = saved;
            ++stats.retries;
            if (auto const *e = dynamic_cast<InsufficientHeat const *>(&error)) {
                ++stats.shortfalls;
                auto &audit = e->phase == HeatPhase::mixing ? stats.mixing :
                    e->phase == HeatPhase::work             ? stats.work :
                                                              stats.transport;
                ++audit.rejected;
            }
            advance(s, 0.5 * dt, a, b, anchor, level + 1);
            advance(s, 0.5 * dt, a, b, anchor, level + 1);
        }
    }
};

}    // namespace nodal::stellar
