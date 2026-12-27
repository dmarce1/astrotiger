    // Members of nodal::stellar::Evolution. Keep the scalar predictor and
    // correction together with the common SIMD surface and limiting hooks.
    // A single local hydrostatic profile and cap per fully gas-filled element.
    void background(FieldView const &s, int base, std::array<U, N> &e) const {
        int a = base;
        for (int i = base + 1; i < base + N; i++)
            if (s.phi[i] > s.phi[a])
                a = i;
        U const &u = s.u[a];
        double const p = pressure(u), h = gammaGas * p / (gm * u[rho]),
                     t = U::entropyTracer(p / gm);
        double scale = 1;
        for (int j = 0; j < N; ++j) {
            int const i = base + j;
            double const z = 1 + (s.phi[a] - s.phi[i]) / h, y = power32(z);
            e[j][rho] = u[rho] * y;
            e[j][E] = (p / gm) * y * z;
            e[j][tau] = t * y;
            auto const &v = s.u[i];
            double const b = v[rho] * e[j][E], d = e[j][rho] * v[E];
            double const disc = (b - d) * (b - d) + 2 * e[j][rho] * e[j][E] * norm2(v);
            double const cap =
                2 * v[rho] * v.energyResidual(1 / v[rho]) / (b + d + std::sqrt(disc));
            scale = std::min({scale, cap, v[tau] / e[j][tau]});
        }
        for (auto &v : e)
            v *= scale;
    }
    // Allow for the smallest single RK weight (0.1) and rounding in the
    // mix with vacuum. Subnormal mixtures still use the scaled Riemann solve.
    static constexpr double mixDensity = (10 / std::numeric_limits<double>::max()) *
        (1 + 8 * std::numeric_limits<double>::epsilon());
    // Roll an inadmissible FV node back locally. The node with the largest
    // quadrature mass in the same element takes its signed increment. Move
    // E + Phi_old rho and include the displacement in the first-moment ledger.
    // Heat, force and torque are settled later against the actual update.
    void redistribute(State const &s, State &out, int base, int i, V &miss) {
        auto &bad = out.u[i];
        U const delta = bad - s.u[i];
        int best = -1;
        double mass = 0;
        for (int k = base; k < base + N; ++k) {
            auto const &v = out.u[k];
            double const weight = m.geo[k].w * v[rho];
            if (k != i && weight > mass && v[tau] > 0) {
                mass = weight;
                best = k;
            }
        }
        if (best >= 0) {
            U packet = (m.geo[i].w / m.geo[best].w) * delta;
            packet[E] += packet[rho] * (s.phi[i] - s.phi[best]);
            auto &v = out.u[best];
            // Test the actual rounded sums. Any heat debt is settled below.
            if (v[rho] + packet[rho] >= mixDensity && v[tau] + packet[tau] > 0) {
                v += packet;
                bad = s.u[i];
                double const amount = m.geo[i].w * delta[rho];
                for (int d = 0; d < 3; ++d)
                    miss[d] -= amount * (m.geo[best].x[d] - m.geo[i].x[d]);
                ++stats.redistributions;
                stats.redistributed += std::abs(amount);
                return;
            }
        }
        // An energy-only deficit can use the conservative heat budget.
        if (bad[rho] >= mixDensity && bad[tau] > 0 && std::isfinite(pressure(bad)))
            return;
        // Without a local receiver, move the entire signed predictor and
        // empty this node. Wait for all adjacent predictors before merging.
        pending.push_back({i, bad});
        bad = {};
    }
    struct Remainder {
        int i;
        U packet;
    };
    std::vector<Remainder> pending;
    // All local thermal budgets have settled. Only accept a complete
    // transfer if its recipient remains admissible. No new heat credit.
    void settleRemainders(State const &s, State &out, TransportBudget &sum) {
        for (auto const &[i, packet] : pending) {
            int best = -1;
            double mass = 0;
            U merged{};
            for (int d = 0; d < 3; ++d)
                for (int sign : {-1, 1}) {
                    int const b = m.neighbor(i / N, d, sign);
                    if (b < 0)
                        continue;
                    for (int k = N * b; k < N * (b + 1); ++k) {
                        double const weight = m.geo[k].w * out.u[k][rho];
                        if (weight <= mass)
                            continue;
                        U p = (m.geo[i].w / m.geo[k].w) * packet;
                        p[E] += p[rho] * (s.phi[i] - s.phi[k]);
                        p += out.u[k];
                        if (p[rho] >= mixDensity && p[tau] > 0 && pressure(p) > 0) {
                            best = k;
                            mass = weight;
                            merged = p;
                        }
                    }
                }
            if (best < 0)
                throw InvalidPredictor{};
            check(merged, "FV neighbor transfer");
            out.u[best] = merged;
            predicted[best] = merged[rho];
            double const amount = m.geo[i].w * packet[rho];
            for (int d = 0; d < 3; ++d) {
                double const diff = amount * (m.geo[best].x[d] - m.geo[i].x[d]);
                sum.missing[d] -= diff;
                sum.fv[d] -= diff;
            }
            ++stats.redistributions;
            stats.redistributed += std::abs(amount);
            ++stats.neighborTransfers;
            double const heat = internalEnergy(merged);
            stats.transport.minThermal = std::min(stats.transport.minThermal, heat);
            stats.transport.minFraction = std::min(stats.transport.minFraction, heat / merged[E]);
        }
    }
    FieldView gravityLive(State const &s) const {
        return {s.u, s.phi, s.g};
    }
    FieldView gravityModel(State const &s) const {
        auto const &source = reference && moving.empty() ? *reference : s;
        return {moving.empty() ? source.u : moving, source.phi, source.g};
    }
    bool gravityTransport() const {
        return transport != Transport::original;
    }

    // Packed DG elements always have neighbors. The penalty on two
    // surface elements is confined to the FV predictor.
    static U gravityFace(FieldView const &field, int l, int r, int axis) {
        return riemann(field.u[l], field.u[r], axis, true);
    }

    void finishPredictor(State &out, int base, HeatExchange &exchange) {
        WorkBudget budget;
        for (int i = base; i < base + N; ++i) {
            if (policy == EnergyPolicy::positive)
                budget.propose(out.u[i], i - base, 0, stats.transport, true);
            else
                check(out.u[i], "predictor");
            predicted[i] = out.u[i][rho];
        }
        if (policy == EnergyPolicy::positive)
            budget.finish(m, out.u, base, stats.transport, HeatPhase::predictor, &exchange);
    }

    // In dry and near-surface elements use FV with hydrostatic pressure
    // corrections on each side. The live state chooses the treatment every stage.
    void predictor(State const &s, State &out, int b, double dt, Impulse &boundary, Impulse &torque,
        TransportBudget &sum, HeatExchange &exchange) {
        int const base = N * b;
        STELLAR_REGION(classify);
        double lo = std::numeric_limits<double>::max(), hi = 0;
        for (int i = base; i < base + N; ++i) {
            lo = std::min(lo, s.u[i][rho]);
            hi = std::max(hi, s.u[i][rho]);
        }
        auto const model = gravityModel(s);
        auto const live = gravityLive(s);
        bool const dg = !allFV && lo > .02 * hi && !(reference && modelSurface[b]);
        if constexpr (!std::is_void_v<Kernel>) {
            // The scalar path records escape through any open exterior
            // face. Compact all other DG elements in lexicographic order.
            if (dg && b >= m.step[0] && b < m.cells - m.step[0] &&
                b / m.M % m.M != 0 && b / m.M % m.M != m.M - 1 &&
                b % m.M != 0 && b % m.M != m.M - 1) {
                ++stats.interior;
                auto &patch = patches.emplace_back();
                patch.base = base;
                patch.packed = true;
                return;
            }
        }
#ifdef ASTROTIGER_NODAL_PROFILE
        stellar_profile::emptyCell = hi == 0;
#endif
#ifdef ASTROTIGER_SURFACE_TIMING
        stellar_profile::SurfaceTimer surfaceTimer;
#endif
        STELLAR_REGION(fv_lines);
        V miss{};
        if constexpr (!std::is_void_v<Kernel>) {
            if (!dg && simdSurface && Kernel::width > 1) {
                if (hi)
                    ++stats.surface;
                bool const active =
                    Kernel::predictSurface(*this, s, out, b, dt, hi, miss, boundary, torque);
                // A dry element with no incoming trace has no work or heat to
                // exchange. Clear both scratch fields even on a reused stage.
                if (!active && std::all_of(s.u.begin() + base, s.u.begin() + base + N,
                                   [](U const &u) { return u == U{}; })) {
                    std::fill_n(predicted.begin() + base, N, 0.);
                    if (exchange.reserve)
                        std::fill_n(exchange.reserve->begin() + base, N, 0.);
                    return;
                }
                finishCell(s, out, base, false, hi, miss, sum, exchange);
                return;
            }
        }
        if (transport != Transport::original && (hi || reference))
            for (int i = base; i < base + N; ++i)
                for (int a = 0; a < 3; ++a)
                    miss[a] += dt * m.geo[i].w * (s.u[i][a] - (reference ? model.u[i][a] : 0.));
        if (dg) {
            ++stats.interior;
            patches.emplace_back().base = base;
        } else if (hi)
            ++stats.surface;
        std::array<U, N> equilibrium{}, rotating{};
        if (dg && balanced) {
            background(live, base, equilibrium);
            if (reference)
                background(model, base, rotating);
        }
        int edge = 0;
        auto const &livePhi = s.phi;
        HLLC::forEachLine([&](int a, int start, int step) {
            int const first = base + start, end = first + 3 * step;
            int const minus = m.neighbor(b, a, -1), plus = m.neighbor(b, a, 1);
            U const outside{};
            std::array<U, 4> refRate{};
            std::array<double, 3> refMass{}, refOut{};
            bool nonzero = false;
            // For a known rotating equilibrium subtract the reference
            // conservative flux (including Phi F_rho) before limiting.
            // Both scatter operations must use the LIVE nodal potential.
            auto line = [&](FieldView const &state, std::array<U, N> const &e, bool subtract) {
                auto const referenceP = [&](int i) {
                    if (!balanced)
                        return 0.;
                    return dg ? gm * e[i - base][E] : pressure(state.u[i]);
                };
                int const prev = N * minus + start + 3 * step, following = N * plus + start;
                U const &l = minus < 0 ? outside : state.u[prev];
                U const &r = plus < 0 ? outside : state.u[following];
                if (!dg && !l[rho] && !r[rho] &&
                    ((!reference && !hi) ||
                        !(state.u[first][rho] || state.u[first + step][rho] ||
                            state.u[end - step][rho] || state.u[end][rho])) &&
                    (subtract || !reference || !nonzero))
                    return;
                if (subtract)
                    nonzero = true;
                // A nearly tangential stream can still amplify trace jumps at
                // the free surface. Use the full model speed on FV/FV faces.
                // The two model traces at coincident LGL nodes can differ
                // by a last bit. Subtract each from its own gas trace first.
                // Both adjacent elements use the same oriented face flux.
                auto face = [&](U const &v, U const &w, int cell, int left, int right) {
                    STELLAR_REGION(fv_outer);
                    U f = riemann(v, w, a, true);
                    if (!subtract && reference && surfacePenalty && cell >= 0 && modelSurface[b] &&
                        modelSurface[cell]) {
                        auto const &q = model.u[left];
                        if (q[rho]) {
                            double const speed = std::sqrt(norm2(q)) / q[rho] +
                                std::sqrt(gammaGas * pressure(q) / q[rho]);
                            f += (.5 * speed) * ((v - q) - (w - model.u[right]));
                        }
                    }
                    STELLAR_REGION(fv_lines);
                    return f;
                };
                U left = face(l, state.u[first], minus, prev, first);
                // Count the actual open-boundary flux before subtracting hydrostatic
                // pressure. The normal sets the sign of all three components.
                if (!subtract && minus < 0) {
                    double const area = m.geo[first].w * invWidth[0];
                    Impulse impulse{};
                    for (int d = 0; d < 3; ++d) {
                        impulse[d] = -dt * area * left[d];
                        boundary[d] += impulse[d];
                    }
                    addMoment(torque, m.geo[first].x, impulse);
                    out.escape(left, state.phi[first], -dt * area);
                }
                left[a] -= referenceP(first);
                left[E] += state.phi[minus < 0 ? first : prev] * left[rho];
                std::array<U, 4> flux{}, pot{}, gflux{};
                std::array<U, 3> high{}, ph{};
                if (dg) {
                    for (int j = 0; j < 4; ++j) {
                        int const i = first + step * j;
                        flux[j] = state.u[i].flux(a);
                        flux[j][a] -= referenceP(i);
                        gflux[j] = flux[j];
                        gflux[j][E] += state.phi[i] * state.u[i][a];
                        pot[j][0] = state.phi[i];
                    }
                    high = nodal::detail::dgFluxes<3, 4>(gflux);
                    ph = nodal::detail::dgFluxes<3, 4>(pot);
                }
                double const bulk = subtract || dg ? 0. : drift[a];
                std::array<double, 3> target{};
                if (bulk)
                    target = advectiveDensity(state.u, first, step);
                for (int j = 0; j < 4; ++j) {
                    int const i = first + j * step, k = i + step;
                    U right, next;
                    if (j == 3) {
                        right = face(state.u[end], r, plus, end, following);
                        if (!subtract && plus < 0) {
                            double const area = m.geo[end].w * invWidth[3];
                            Impulse impulse{};
                            for (int d = 0; d < 3; ++d) {
                                impulse[d] = +dt * area * right[d];
                                boundary[d] += impulse[d];
                            }
                            addMoment(torque, m.geo[end].x, impulse);
                            out.escape(right, state.phi[end], dt * area);
                        }
                        right[a] -= referenceP(end);
                        right[E] += state.phi[end] * right[rho];
                    } else if (dg) {
                        auto const &u = state.u[i], &v = state.u[k], &eu = e[i - base],
                                   &ev = e[k - base];
                        if (hllc) {
                            auto const shock = normalShock(live.u[i], live.u[k], a);
                            right = hllcFlux(u, v, a, shock);
                            if (balanced && eu[rho] > 0 && ev[rho] > 0)
                                right -= hllcFlux(eu, ev, a, shock);
                        } else {
                            double const speed = std::max(waves(u, a), waves(v, a));
                            right = 0.5 * (flux[j] + flux[j + 1] - speed * ((v - ev) - (u - eu)));
                        }
                        right[E] += ph[j][0] * right[rho];
                        auto &anti = patches.back().anti[edge + j];
                        U const correction = high[j] - right;
                        anti = reference && !subtract ? correction - anti : correction;
                        next = right;
                    } else {
                        STELLAR_REGION(fv_lift);
                        double const phi = std::max(state.phi[i], state.phi[k]);
                        U const u = balanced ? lift(state.u[i], phi - state.phi[i]) : state.u[i];
                        U const v = balanced ? lift(state.u[k], phi - state.phi[k]) : state.u[k];
                        // At a model wet/dry edge lift the Riemann states
                        // through the effective potential. At equilibrium
                        // h_wet - (Psi_dry - Psi_wet) = C - Psi_dry <= 0.
                        // The physical pressure source and energy flux still
                        // use the original gravitational potential.
                        bool const edgeLift = reference && effectiveLift &&
                            bool(model.u[i][rho]) != bool(model.u[k][rho]);
                        double const rise = edgeLift || bulk ? (state.phi[k] - state.phi[i]) -
                                .5 *
                                    (norm2(cross(spin, arm(k, s.time))) -
                                        norm2(cross(spin, arm(i, s.time)))) :
                                                               0.;
                        auto const l = edgeLift ? lift(state.u[i], rise) : u;
                        auto const r = edgeLift ? lift(state.u[k], -rise) : v;
                        STELLAR_REGION(fv_riemann);
                        std::optional<Face::NormalShock> shock;
                        if (reference && hllc)
                            shock = normalShock(live.u[i], live.u[k], a);
                        if (bulk) {
                            // Solve relative to the moving core, transform back,
                            // then restore swept gas once. The combined mass flux
                            // below enters both work and the first moment.
                            auto const f = riemann(
                                shiftNormal(l, a, -bulk), shiftNormal(r, a, -bulk), a, hllc, shock);
                            right = shiftNormal(f, a, bulk) +
                                driftPacket(state.u[i], state.u[k], target[j], j, bulk, rise);
                        } else
                            right = riemann(l, r, a, hllc, shock);
                        STELLAR_REGION(fv_balance);
                        if (subtract && (!state.u[i][rho] || !state.u[k][rho])) {
                            refOut[j] = right[rho];
                            right = U{};
                        } else if (!subtract && refOut[j] != 0)
                            limitOutflow(right, refOut[j]);
                        // Diffuse the specific perturbation at internal FV
                        // interfaces. The harmonic density gives equal and
                        // opposite fluxes and vanishes at the vacuum edge.
                        // Include this mass flux in both work and transport.
                        if (!subtract && reference) {
                            auto const &l0 = model.u[i], &r0 = model.u[k];
                            if (l0[rho] && r0[rho]) {
                                double const speed = std::max(waves(l0, a), waves(r0, a));
                                double const factor = 2 * speed / (l0[rho] + r0[rho]);
                                right += factor *
                                    (r0[rho] * (state.u[i] - l0) - l0[rho] * (state.u[k] - r0));
                            }
                        }
                        right[E] += phi * right[rho];
                        next = right;
                        if (balanced) {
                            right[a] -= pressure(u);
                            next[a] -= pressure(v);
                        }
                    }
                    STELLAR_REGION(fv_rates);
                    // Duplicated endpoint traces have zero separation. Only
                    // internal subcell fluxes contribute to the volume moment.
                    if (transport != Transport::original && j < 3) {
                        if (subtract)
                            refMass[j] = right[rho];
                        else
                            miss[a] -= dt * m.geo[i].w * invWidth[j] *
                                (m.geo[k].x[a] - m.geo[i].x[a]) * (right[rho] - refMass[j]);
                    }
                    U rate = invWidth[j] * scatter(left - right, livePhi[i]);
                    if (dg || !balanced)
                        rate[a] += (state.u[i][rho] - e[i - base][rho]) * state.g[i][a];
                    if (subtract)
                        refRate[j] = rate;
                    else
                        out.u[i] += dt * (reference ? rate - refRate[j] : rate);
                    left = next;
                }
                STELLAR_REGION(fv_lines);
            };
            if (reference)
                line(model, rotating, true);
            line(live, equilibrium, false);
            if (dg)
                edge += 3;
        });
        finishCell(s, out, base, dg, hi, miss, sum, exchange);
    }
    void finishCell(State const &s, State &out, int base, bool dg, double hi, V &miss,
        TransportBudget &sum, HeatExchange &exchange) {
        STELLAR_REGION(fv_finish);
        if (!dg && !moving.empty() && policy == EnergyPolicy::positive) {
            for (int i = base; i < base + N; ++i) {
                auto const &u = out.u[i];
                if (!(u[rho] >= mixDensity && u[tau] > 0 && pressure(u) > 0) && u != U{})
                    redistribute(s, out, base, i, miss);
            }
        }
        finishPredictor(out, base, exchange);
        if (transport != Transport::original && (hi || reference || !moving.empty())) {
            if (dg)
                for (int a = 0; a < 3; ++a)
                    sum.dg[a] += miss[a];
            else if (hi)
                surface.push_back(Surface{.local = miss, .base = base});
            else
                for (int a = 0; a < 3; ++a) {
                    sum.missing[a] += miss[a];
                    sum.fv[a] += miss[a];
                }
        }
    }
    // All directions share one set of signed face budgets and one element factor.
    void correct(State const &s, State &out, Patch const &patch, double dt, TransportBudget &sum) {
        std::array<nodal::detail::DensityBudget<double>, N> budget{};
        std::array<U, N> delta{};
        int const base = patch.base;
        int edge = 0;
        HLLC::forEachLine([&](int, int start, int step) {
            bool const local = nodal::detail::troubled<4>(
                [&](int j) -> U const & { return s.u[base + start + step * j]; });
            stats.active += local;
            for (int j = 0; j < 3; ++j) {
                int const i = start + step * j;
                double const f = dt * patch.anti[edge++][rho];
                budget[i].add(-f * invWidth[j], local);
                budget[i + step].add(f * invWidth[j + 1], local);
            }
        });
        for (int j = 0; j < N; ++j) {
            auto &q = budget[j];
            if (!q.troubled) {
                q.plus = q.minus = 1;
                continue;
            }
            int const i = base + j;
            double lo = predicted[i], hi = lo;
            for (int a = 0; a < 3; ++a)
                for (int sign : {-1, 1}) {
                    int k = i + sign * stride[a];
                    if (j / stride[a] % 4 == (sign > 0 ? 3 : 0)) {
                        int const b = m.neighbor(base / N, a, sign);
                        if (b < 0)
                            continue;
                        k = b * N + j - 3 * sign * stride[a];
                    }
                    lo = std::min(lo, predicted[k]);
                    hi = std::max(hi, predicted[k]);
                }
            q.limit(predicted[i], lo, hi);
        }
        edge = 0;
        HLLC::forEachLine([&](int, int start, int step) {
            for (int j = 0; j < 3; ++j) {
                int const i = start + step * j, k = i + step;
                auto const &a = budget[i], &b = budget[k];
                auto const &f = patch.anti[edge++];
                double theta = f[rho] > 0 ? std::min(a.minus, b.plus) :
                    f[rho] < 0                  ? std::min(a.plus, b.minus) :
                                                  1.;
#ifdef ASTROTIGER_STELLAR_LIMITER_AUDIT
                if (theta < 1 && densityAudit)
                    theta = densityAudit(patch, edge - 1, i, step, j, dt, theta);
#endif
                stats.limited += theta < 1;
                delta[i] -= (dt * theta * invWidth[j]) * scatter(f, s.phi[base + i]);
                delta[k] += (dt * theta * invWidth[j + 1]) * scatter(f, s.phi[base + k]);
            }
        });
        double lambda = 1;
        for (int j = 0; j < N; ++j)
            lambda = nodal::detail::positivityFactor<3, double>(out.u[base + j], delta[j], lambda);
        stats.cuts += lambda < 1;
        if (transport != Transport::original)
            for (int j = 0; j < N; ++j)
                for (int a = 0; a < 3; ++a)
                    sum.dg[a] -= lambda * m.geo[base + j].w * m.geo[base + j].x[a] * delta[j][rho];
        for (int j = 0; j < N; ++j)
            out.u[base + j] += lambda * delta[j];
    }
