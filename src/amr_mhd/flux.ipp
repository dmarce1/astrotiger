// Volume quadrature, interface fluxes and edge contributions.
// Included inside namespace amr by amr_mhd.cpp.

// Project the physical induction flux onto interior potential moments.
// Each edge receives minus one physical flux per incident cell. The
// two incident numerical fluxes are added below, before averaging.
template <int D, int N>
template <bool ader>
void MHD<D, N>::volume(Cell c, bool edgeOnly, int tick) {
    int const span = ader && !ct_ ? ticks(c.patch) : 1;
    double const s0 = ader ? fraction(c.patch, tick, span, 0) : 0;
    double const s1 = ader ? fraction(c.patch, tick, span, 1) : 0;
    // FV needs only the GLM damping source or the CT electric field.
    // The predictor still evolves the full local polynomial.
    if (weno_ && !ct_) {
        double psi = u_[c.patch][State::kPsi][0][c.index];
        if constexpr (ader)
            psi += 0.5 * (increment(c, State::kPsi, 0, s0) + increment(c, State::kPsi, 0, s1));
        rhs_[c.patch][State::kPsi][0][c.index] -= span * State::kDamping * ch_ / h(c.patch) * psi;
        return;
    }
    auto const values = nodes(c, s0);
    Nodes other;
    if constexpr (ader) {
        other = nodes(c, s1);
    }
    auto &r = rhs_[c.patch];
    double const dx = h(c.patch);
    double const scale = (2 * span) / dx;
    using Table = DgModeTable<double, D, N, Degree::total>;
    using Rule = dg_detail::QuadratureMatrices<N, Q, lobatto>;
    for (int i = 0; i < D; ++i) {
        // All directions read the same two immutable node arrays.
#ifdef NDEBUG
        bool const checkNodes = i == 0;
#else
        constexpr bool checkNodes = true;
#endif
        Nodes flux;
        if (edgeOnly) {
            // An idle neighbor contributes only the physical induction
            // flux at shared edges. Avoid its fluid residual and EOS.
            cell_simd::forEachPack<double, ipow(Q, D)>([&]<typename V>(size_t q) {
                auto const load = [&](int f) { return cell_simd::load<V>(&values[f][q]); };
                auto const rho = load(3);
                if (checkNodes && !std::experimental::all_of(rho > 0))
                    throw BadState{};
                V const invRho = 1 / rho;
                for (int j = i + 1; j < D; ++j)
                    cell_simd::store(&flux[5 + j][q],
                        load(5 + j) * (load(i) * invRho) - load(j) * (load(5 + i) * invRho));
            });
        } else {
            cell_simd::forEachPack<double, ipow(Q, D)>([&]<typename V>(size_t q) {
                auto const u = simd_detail::loadNode<Node<V>>(values, q);
                if constexpr (ader) {
                    auto const v = simd_detail::loadNode<Node<V>>(other, q);
                    if (checkNodes && (!u.sanityCheck() || !v.sanityCheck())) {
                        throw BadState{};
                    }
                    auto average = u.flux(i, ch_);
                    auto const right = v.flux(i, ch_);
                    for (int f = 0; f < F; ++f) {
                        average[f] = 0.5 * (average[f] + right[f]);
                    }
                    simd_detail::storeNode(flux, q, average);
                } else {
                    simd_detail::storeNode(flux, q, u.flux(i, ch_));
                }
            });
        }
        if constexpr (!ader) {
            if (diffusivity_)
                ohmicVolume(c, i, values, flux, edgeOnly);
        }
        if (!edgeOnly) {
            for (int f = 0; !weno_ && f < F; ++f)
                if (!staggered(f)) {
                    auto const v = dgAnalyzeDerivative<double, D, N, lobatto>(i, flux[f]);
                    for (int m = 0; m < int(v.size()); ++m)
                        r[f][Table::pairs[i][m].high][c.index] += scale * v[m];
                }
        }
        if (!ct_)
            continue;
        for (int j = i + 1; j < D; ++j) {
            auto &e = emf_[c.patch][c.index];
            auto const &x = flux[5 + j];
            int const sk = D == 3 ? stride<D, N>(3 - i - j) : 0;
            int const tk = D == 3 ? stride<D, Q>(3 - i - j) : 0;
            if (!edgeOnly) {
                auto const v = dgAnalyze<double, D, N, lobatto, Degree::tensor>(x);
                for (int a = 1; a < N; ++a)
                    for (int b = 1; b < N; ++b) {
                        int const start = (a - 1) * stride<D, N>(i) + (b - 1) * stride<D, N>(j);
                        for (int k = 0; k < Basis::depth; ++k)
                            e[Basis::index(i, j, a, b, k)] = v[start + k * sk];
                    }
            }
            for (int a : {0, N})
                for (int b : {0, N}) {
                    int const start = a * stride<D, Q>(i) + b * stride<D, Q>(j);
                    if constexpr (D == 2)
                        e[Basis::index(i, j, a, b)] = -x[start];
                    else
                        for (int k = 0; k < N; ++k)
                            for (int q = 0; q < Q; ++q)
                                e[Basis::index(i, j, a, b, k)] -=
                                    double(Rule::analysis[k][q]) * x[start + q * tk];
                }
        }
    }
    if (!ct_) {
        double const damping = span * State::kDamping * ch_ / dx;
        for (int m = 0; m < M; ++m) {
            double psi = u_[c.patch][State::kPsi][m][c.index];
            if constexpr (ader) {
                if (m < linear) {
                    psi += 0.5 * (increment(c, State::kPsi, m, s0) + increment(c, State::kPsi, m, s1));
                }
            }
            r[State::kPsi][m][c.index] -= damping * psi;
        }
    }
}

namespace {
    // Rows 0..N-1 integrate against the full face's normalized Legendre
    // tests. Keep the dyadic rules static. The other child rules are
    // tabulated in ChildMap with their tangential 1/r Jacobian.
    template <int N>
    constexpr auto faceRules = [] {
        constexpr int Q = N + 1;
        using Rule = dg_detail::Rule<Q, lobatto>;
        std::array<std::array<std::array<double, Q>, N>, 3> rules{};
        for (int part = 0; part < 3; ++part)
            for (int k = 0; k < N; ++k)
                for (int q = 0; q < Q; ++q) {
                    auto const x = Rule::nodes[q];
                    auto const y = part == 0 ? x : (x + 2 * part - 3) / 2;
                    rules[part][k][q] = double(
                        (k + 0.5L) * Rule::weights[q] * dg_detail::legendre(k, y) / (part ? 2 : 1));
                }
        return rules;
    }();
}    // namespace

template <int D, int N>
template <bool ader>
void MHD<D, N>::interface(Interface const &f, Register *reg, double weight,
    bool leftActive, bool rightActive, int tick, FacePlan *plan, size_t slot) {
    int const span = ader && !ct_ ? std::min(ticks(f.left.patch), ticks(f.right.patch)) : 1;
    if constexpr (ader) {
        if (span > 1 && tick % span) {
            return;
        }
    }
    // The provisional coarse solve is refluxed away. Count only the
    // quadrature that advanced the finer side, including a shared start.
    double *mass = nullptr;
    if (mass_ && (region(f.left.patch).level >= region(f.right.patch).level ? leftActive : rightActive))
        mass = plan ? &mass_->mortar[&f - plan_.interfaces.data()] :
                      &mass_->interior[f.left.patch][slot];
    size_t const owner = plan && plan->token ? faceOwner(*plan, f) : 0;
    if (owner) {
        applyFlux<true>(f, receiveFlux(*plan, owner, f.axis), reg, weight, leftActive, rightActive, span, mass);
    } else {
        applyFlux<false>(f, faceFlux<ader>(f, span, tick), reg, weight, leftActive, rightActive, span, mass);
    }
}

template <int D, int N>
template <bool ader>
auto MHD<D, N>::faceFlux(Interface const &f, int span, int tick) const -> Face {
    int const i = f.axis;
    int const delta = region(f.right.patch).level - region(f.left.patch).level;
    auto const solve = [&](int point) {
        double const tl = ader ? fraction(f.left.patch, tick, span, point) : 0;
        double const tr = ader ? fraction(f.right.patch, tick, span, point) : 0;
        auto l = trace(f.left, i, 1, delta > 0 ? f.half : -1, tl);
        auto const r = trace(f.right, i, -1, delta < 0 ? f.half : -1, tr);
        auto const riemann = [&](auto left, auto right, size_t) {
            if (!left.sanityCheck() || !right.sanityCheck()) {
                throw BadState{};
            }
            if (ct_) {
                if constexpr (ader) {
                    // Independent cell predictions can disagree on B_n.
                    // Supply one normal field without changing gas pressure.
                    auto const bn = 0.5 * (left[5 + i] + right[5 + i]);
                    auto const reconcile = [&](auto &u) {
                        auto const b = u[5 + i];
                        u[4] += 0.5 * (bn - b) * (bn + b);
                        u[5 + i] = bn;
                    };
                    reconcile(left);
                    reconcile(right);
                } else {
#ifndef NDEBUG
                    using std::abs;
                    using std::max;
                    using V = typename decltype(right)::value_type;
                    assert(std::experimental::all_of(abs(left[5 + i] - right[5 + i]) <=
                        1.e-10 * max(V(1), abs(left[5 + i]))));
#endif
                    right[5 + i] = left[5 + i];
                }
            }
            return solveRiemannProblem(left, right, i, ch_);
        };
        if constexpr (!ader) {
            if (diffusivity_) {
                Face flux;
                simd_detail::faceFlux<Node>(flux, l, r, riemann);
                ohmicFace(f, l, r, flux);
                return flux;
            }
        }
        simd_detail::faceFlux<Node>(l, l, r, riemann);
        return l;
    };
    auto flux = solve(0);
    if constexpr (ader) {
        auto const next = solve(1);
        for (int n = 0; n < F; ++n) {
            for (size_t q = 0; q < flux[n].size(); ++q) {
                flux[n][q] = 0.5 * (flux[n][q] + next[n][q]);
            }
        }
    }
    return flux;
}

template <int D, int N>
template <bool projected>
void MHD<D, N>::applyFlux(Interface const &f, Face const &flux, Register *reg, double weight,
    bool leftActive, bool rightActive, int span, double *mass) {
    int const i = f.axis;
    int const delta = region(f.right.patch).level - region(f.left.patch).level;
    // The same mortar solve supplies both conservative lifts. The
    // normalization is constant across the fields on each side.
    double const leftScale = leftActive ? -2 * span / h(f.left.patch) : 0.;
    double const rightScale = rightActive ? 2 * span / h(f.right.patch) : 0.;
    if (leftActive || rightActive)
        for (int n = 0; n < F; ++n)
            if (!staggered(n)) {
                auto const modal = [&] {
                    if constexpr (projected) {
                        std::array<double, kModeSize<D - 1, N>> coefficients;
                        std::copy_n(flux[n].begin(), coefficients.size(), coefficients.begin());
                        return coefficients;
                    } else {
                        return dgAnalyze<double, D - 1, N, lobatto>(flux[n]);
                    }
                }();
                if (n == 3 && mass) {
                    int const level = region(delta > 0 ? f.right.patch : f.left.patch).level;
                    *mass += mass_->interval(level) * (span * modal[0]);
                }
                if (weno_) {
                    // One face integral, scaled by the receiving cell's
                    // volume. A mortar covers 1/r^(D-1) of a coarse face.
                    double const amount = span * modal[0];
                    double const area = 1. / refinementPower(D - 1);
                    if (reg)
                        (*reg)[n][0] += weight * modal[0];
                    if (leftActive)
                        rhs_[f.left.patch][n][0][f.left.index] -=
                            amount * (delta > 0 ? area : 1.) / h(f.left.patch);
                    if (rightActive)
                        rhs_[f.right.patch][n][0][f.right.index] +=
                            amount * (delta < 0 ? area : 1.) / h(f.right.patch);
                    continue;
                }
                if (reg)
                    for (size_t m = 0; m < modal.size(); ++m)
                        (*reg)[n][m] += weight * modal[m];
                auto const apply = [&](Cell c, int sign, bool coarse) {
                    auto const a = coarse ? restrictChild<D - 1, N>(modal, f.half) : modal;
                    auto const lift = dgLift<double, D, N>(dg::toFace(i, sign), a);
                    double const scale = sign > 0 ? leftScale : rightScale;
                    for (int m = 0; m < M; ++m)
                        rhs_[c.patch][n][m][c.index] += scale * lift[m];
                };
                if (leftActive)
                    apply(f.left, 1, delta > 0);
                if (rightActive)
                    apply(f.right, -1, delta < 0);
            }
    if (!ct_)
        return;
    for (int j = 0; j < D; ++j)
        if (j != i) {
            auto const &x = flux[5 + j];
            // k is the direction along the edge in 3D.
            int const sj = D == 3 && j < 3 - i - j ? Q : 1;
            int const sk = sj == 1 ? Q : 1;
            auto const add = [&](Cell c, int side, bool coarse) {
                auto &e = emf_[c.patch][c.index];
                auto const rule = [&](int part) -> auto const & {
                    if (part < 0 || childMaps_.empty())
                        return faceRules<N>[part + 1];
                    return childMaps_[part].weights;
                };
                int const part = coarse ? facePart(i, j, f.half) : -1;
                auto const &w = rule(part);
                int const segment = D == 3 && coarse ? facePart(i, 3 - i - j, f.half) : -1;
                auto const &along = rule(segment);
                for (int k = 0; k < Basis::depth; ++k) {
                    std::array<double, Q> line{};
                    if constexpr (D == 2)
                        line = x;
                    else {
                        for (int a = 0; a < Q; ++a)
                            for (int b = 0; b < Q; ++b)
                                line[a] += along[k][b] * x[a * sj + b * sk];
                    }
                    auto const put = [&](int m, double value) {
                        if (i < j)
                            e[Basis::index(i, j, side, m, k)] += value;
                        else
                            e[Basis::index(j, i, m, side, k)] -= value;
                    };
                    // Only a subface touching an exterior endpoint contributes
                    // to its electric edge. Interior hanging edges are slaves.
                    if (!coarse || part == 0)
                        put(0, line[0]);
                    if (!coarse || part + 1 == refinementRatio())
                        put(N, line[N]);
                    for (int m = 1; m < N; ++m) {
                        double sum = 0;
                        for (int q = 0; q < Q; ++q)
                            sum += w[m - 1][q] * line[q];
                        put(m, sum);
                    }
                }
            };
            add(f.left, N, delta > 0);
            add(f.right, 0, delta < 0);
        }
}
