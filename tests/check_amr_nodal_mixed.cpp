// Two HPX owners, fixed 2:1 interface. No distributed driver or regridding.
// Both owners project to fine mortars and restrict the same HLLC flux.
// Only the subcell Riemann solver varies between LLF and HLLC.
// See Friedrich et al. (CDS-TR 2019-4) for the limitations
// of standard mortars. This checks conservation, not entropy stability.
// The internal correction and fallback are the production Q3 kernels
// (subcell limiting framework of Rueda-Ramirez et al., arXiv:2202.00576).
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <fstream>
#include <limits>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>
#include <hpx/serialization/array.hpp>
#include <hpx/serialization/string.hpp>

#include "amr_distribution.hpp"
#include "amr_transfer.hpp"
#include "nodal_bounds.hpp"
#include "sod_shock_tube.hpp"

namespace {
namespace dist = amr::distributed;
using Plan = amr::ExchangePlanD<3>;
constexpr int n = 4, elements = 36, faceNodes = n * n, nodes = faceNodes * n;
using Gas = nodal::detail::State<3>;
using Cell = std::array<Gas, nodes>;
using Cells = std::vector<Cell>;
using Line = nodal::detail::Line<n>;
using Face = std::array<Gas, faceNodes>;
using ScalarFace = std::array<double, faceNodes>;
template <RiemannSolver s>
using Fct = nodal::detail::FluxCorrection<3, n, nodal::DensityBounds::cubic, s>;
using Surface = Fct<RiemannSolver::hllc>;
using Masks = std::array<bool, 3>;
using Bounds = nodal::detail::InitialBounds;
constexpr double inf = std::numeric_limits<double>::infinity();
constexpr double tolerance = 64 * std::numeric_limits<double>::epsilon();

// Each patch holds one Q3 element. The four unit cubes left of x=1
// touch the 32 half-width cubes on the right. Child bits run x,y,z.
Plan::Layout layout() {
    Plan::Layout patches;
    auto const add = [&](int level, amr::PointD<3> x) {
        patches.push_back({level, amr::Region<3>(1).shift(x)});
    };
    for (int p = 0; p < 4; ++p)
        add(0, {0, p % 2, p / 2});
    for (int p = 0; p < 4; ++p)
        for (int c = 0; c < 8; ++c)
            add(1, amr::childPoint(amr::PointD<3>{1, p % 2, p / 2}, c));
    return patches;
}

Plan planFor(Plan::Layout const& patches) {
    auto index = amr::validateLayout(patches, 2, amr::Topology<3>{{true, true, true}});
    return Plan(patches, 2, std::move(index), false);
}

double width(int p) {
    return p < 4 ? 1. : .5;
}
double node(int i) {
    return .5 * (1 + Line::nodes[i]);
}
double x(int p, int i) {
    return p < 4 ? node(i) : 1 + .5 * ((p - 4) % 2 + node(i));
}
double y(int p, int j) {
    return p < 4 ? p % 2 + node(j) : ((p - 4) / 8) % 2 + .5 * (((p - 4) / 2) % 2 + node(j));
}
double z(int p, int k) {
    return p < 4 ? p / 2 + node(k) : (p - 4) / 16 + .5 * (((p - 4) / 4) % 2 + node(k));
}

// A translating isobaric contact. Distinct quadrants and nonzero first
// moment make a swapped mortar visible even in a conservative update.
Gas smooth(double x0, double y0, double z0, double t) {
    Gas u{};
    double const dy = y0 - 1, dz = z0 - 1;
    double const rho = 1 + .1 * (x0 - .5 * t) + .08 * dy + .02 * dy * dy + .04 * dz + .03 * dy * dz;
    u.setDensity(rho);
    u.setMomentum(0, .5 * rho);
    u.setEnergy(Gas::kInverseGammaMinusOne + .125 * rho);
    u.setTau(Gas::entropyTracer(Gas::kInverseGammaMinusOne));
    return u;
}

template <bool toCoarse>
ScalarFace transfer(ScalarFace a, int half) {
    // The low child bit selects y, the high bit z. Each restriction
    // already includes its 1/2 Jacobian.
    for (int bit : {0, 1})
        for (int k = 0; k < n; ++k) {
            int const start = bit ? k * n : k, stride = bit ? 1 : n;
            Line::Volume v;
            for (int j = 0; j < n; ++j)
                v[j] = a[start + stride * j];
            auto const modes = Line::toLegendre(v);
            int const side = (half >> bit) & 1;
            auto const b = Line::fromLegendre(
                toCoarse ? amr::restrictChild<1, n>(modes, side) : amr::prolong<1, n>(modes, side));
            for (int j = 0; j < n; ++j)
                a[start + stride * j] = b[j];
        }
    return a;
}

template <bool toCoarse>
Face transfer(Face const& a, int half) {
    Face out;
    for (int f = 0; f < Gas::kFields; ++f) {
        ScalarFace v;
        for (int j = 0; j < faceNodes; ++j)
            v[j] = a[j][f];
        auto const b = transfer<toCoarse>(v, half);
        for (int j = 0; j < faceNodes; ++j)
            out[j][f] = b[j];
    }
    return out;
}

int pitch(int d) {
    return d == 0 ? n * n : d == 1 ? n : 1;
}
int tangential(int d, int i) {
    int const s = pitch(d);
    return i / (n * s) * s + i % s;
}
int index(int d, int side, int i) {
    int const s = pitch(d);
    return (i / s * n + (side < 0 ? 0 : n - 1)) * s + i % s;
}

Face trace(Cell const& u, int axis, int side) {
    Face out;
    for (int j = 0; j < faceNodes; ++j)
        out[j] = u[index(axis, side, j)];
    return out;
}

// Independent Q3 Lobatto integrals on a unit square or cube.
template <size_t N>
Gas mean(std::array<Gas, N> const& u) {
    constexpr std::array<double, 4> w{1. / 12, 5. / 12, 5. / 12, 1. / 12};
    Gas sum{};
    for (size_t i = 0; i < N; ++i) {
        double const weight = w[i % n] * w[i / n % n] * (N == nodes ? w[i / (n * n)] : 1.);
        sum += weight * u[i];
    }
    return sum;
}

double error(Gas const& a, Gas const& b) {
    double worst = 0;
    for (int f = 0; f < Gas::kFields; ++f) {
        double const diff = std::abs(a[f] - b[f]);
        if (!std::isfinite(diff))
            return inf;
        worst = std::max(worst, diff);
    }
    return worst;
}

struct Report {
    Gas::BaseType balance{};
    double mortar = 0, moment = 0, projection = 0, cell = 0, correction = 0, retained = 0, mass = 0;
    double rho = inf, pressure = inf, tau = inf, shortfall = 0, l1rho = 0, l1p = 0;
    size_t site = 0, accepted = 0, subfaces = 0, packets = 0, bytes = 0, compared = 0;
    size_t limited = 0, cuts = 0, repairs = 0, failures = 0;
    bool valid = true, rollback = false, bitwise = true;

    template <class Archive>
    void serialize(Archive& ar, unsigned) {
        ar & balance & mortar & moment & projection & cell & correction & retained & mass;
        ar & rho & pressure & tau & shortfall & l1rho & l1p;
        ar & site & accepted & subfaces & packets & bytes & compared;
        ar & limited & cuts & repairs & failures & valid & rollback & bitwise;
    }
};

struct Mean {
    double p, v, a;
};
Mean sensor(Cell const& u) {
    auto const m = mean(u);
    double const irho = 1 / m.getDensity(), p = m.getPressure(irho);
    return {p, m[0] * irho, std::sqrt(Gas::kGamma * p * irho)};
}
struct Ghost {
    Face state;
    Mean avg;
    ScalarFace low;
};
struct Edges {
    std::array<Face, 6> flux{};
    std::array<ScalarFace, 6> neighbor{};
    Masks shocks{};
};

// Keep the boundary sums in mesh order across ownership changes.
using Budget = std::array<Gas, 2>;
struct State {
    Cells u;
    Budget outflow{};
    double time = 0;
};

bool same(Gas const& a, Gas const& b) {
    for (int f = 0; f < Gas::kFields; ++f)
        if (!std::isfinite(a[f]) ||
            std::bit_cast<std::uint64_t>(a[f]) != std::bit_cast<std::uint64_t>(b[f]))
            return false;
    return true;
}

struct Mesh {
    Plan::Layout patches = layout();
    Plan plan = planFor(patches);
    std::optional<dist::Partition<3>> part;
    int begin = 0, end = elements;
    bool sod;
    Bounds bounds;
    State saved;
    std::vector<Ghost> ghosts;
    Gas initial{};

    Mesh(bool shock, int coarse)
      : sod(shock) {
        if (coarse >= 0) {
            std::vector<size_t> owners(elements, 1 - coarse);
            std::fill_n(owners.begin(), 4, coarse);
            part.emplace(patches, plan, std::move(owners));
            if (part->owns(0))
                end = 4;
            else
                begin = 4;
            ghosts.resize(begin ? 4 : 16);
        }
        saved.u.resize(end - begin);
        double maxP = 0;
        for (int p = begin; p < end; ++p) {
            auto& q = saved.u[p - begin];
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j)
                    for (int k = 0; k < n; ++k)
                        q[(i * n + j) * n + k] = sod ?
                            initSodShockTube<double, 3>({p < 4 ? 0. : .5, 0., 0.}) :
                            smooth(x(p, i), y(p, j), z(p, k), 0.);
            initial += (width(p) * width(p) * width(p)) * mean(q);
            maxP = std::max(maxP, bounds.observe(q));
        }
        if (part) {
            auto& b = bounds.lower;
            auto const limits = dist::maximum({-b.rho, -b.p, -b.tau, maxP});
            b = {-limits[0], -limits[1], -limits[2]};
            maxP = limits[3];
        }
        bounds.finish(maxP);
    }
    bool owns(int p) const {
        return p >= begin && p < end;
    }
    Ghost& ghost(int p) {
        return ghosts.at(p < 4 ? p : (p - 4) / 2);
    }

    // Each exported trace is shared by all of its receiving subfaces.
    // A second packet carries just the sixteen FV densities per donor.
    template <bool predictor>
    void exchange(Cells const& u) {
        if (!part)
            return;
        part->halos<dist::HaloStencil::interfaces>(0, patches,
            predictor ? faceNodes : faceNodes * Gas::kFields + 3, 0,
            [&](amr::Cell c, bool, auto put) {
                int const p = c.patch;
                Ghost out;
                auto& g = owns(p) ? out : ghost(p);
                if constexpr (predictor) {
                    if (owns(p))
                        for (int j = 0; j < faceNodes; ++j)
                            g.low[j] = u[p - begin][index(0, p < 4 ? 1 : -1, j)].getDensity();
                    for (double& v : g.low)
                        put(v);
                } else {
                    if (owns(p)) {
                        g.state = trace(u[p - begin], 0, p < 4 ? 1 : -1);
                        g.avg = sensor(u[p - begin]);
                    }
                    for (auto& v : g.state)
                        for (double& f : v)
                            put(f);
                    put(g.avg.p);
                    put(g.avg.v);
                    put(g.avg.a);
                }
            });
    }

    // Both profiles have uniform transverse pressure and no physical
    // y or z shock. The x jump controls transverse HLLC damping.
    void surfaces(Cells const& u, std::vector<Edges>& edges, double t, Budget& out, Report& r) {
        auto const avg = [&](int p) { return owns(p) ? sensor(u[p - begin]) : ghost(p).avg; };
        for (auto const& face : plan.interfaces) {
            if (face.axis != 0)
                continue;
            int const l = face.left.patch, h = face.right.patch;
            auto const a = avg(l), b = avg(h);
            if (strongPressureJump(a.p, b.p, std::numbers::sqrt2 / 2) &&
                strongCompression(a.v, b.v, a.a, b.a)) {
                for (int p : {l, h})
                    if (owns(p))
                        edges[p - begin].shocks = {false, true, true};
            }
        }
        for (auto const& face : plan.interfaces) {
            int const l = face.left.patch, h = face.right.patch, d = face.axis, k = face.half;
            auto const get = [&](int p, int side) {
                return owns(p) ? trace(u[p - begin], d, side) : ghost(p).state;
            };
            auto left = get(l, 1);
            auto const right = get(h, -1);
            if (k >= 0) {
                r.valid &= d == 0 && l < 4 && h == 4 + 8 * l + 2 * k;
                left = transfer<false>(left, k);
                if (!sod && t == 0.)
                    for (int j = 0; j < faceNodes; ++j)
                        r.projection = std::max(
                            r.projection, error(left[j], smooth(1, y(h, j / n), z(h, j % n), 0.)));
            }
            Masks mask{};
            if (d != 0)
                mask[d] = edges[l - begin].shocks[d] || edges[h - begin].shocks[d];
            Face flux;
            for (int i = 0; i < faceNodes; ++i)
                flux[i] = Surface::lowFlux(left[i], right[i], d, mask);
            if (owns(h))
                edges[h - begin].flux[2 * d] = flux;
            if (k < 0) {
                edges[l - begin].flux[2 * d + 1] = flux;
                continue;
            }
            ++r.subfaces;
            auto const coarse = transfer<true>(flux, k);
            auto const integral = mean(flux);
            r.mass = std::max(r.mass, std::abs(integral.getDensity()));
            r.mortar = std::max(r.mortar, error(mean(coarse), .25 * integral));
            for (int bit : {0, 1}) {
                Face a, b;
                for (int j = 0; j < faceNodes; ++j) {
                    double const xi = node(bit ? j % n : j / n);
                    a[j] = xi * coarse[j];
                    b[j] = (.5 * (((k >> bit) & 1) + xi)) * flux[j];
                }
                r.moment = std::max(r.moment, error(mean(a), .25 * mean(b)));
            }
            if (owns(l))
                for (int j = 0; j < faceNodes; ++j)
                    edges[l - begin].flux[1][j] += coarse[j];
        }
        for (int p = begin; p < end; ++p)
            plan.forEachPhysicalFace(patches, p, [&](amr::Cell, int d, int sign) {
                auto& f = edges[p - begin].flux[dg::toFace(d, sign)];
                auto const edge = trace(u[p - begin], d, sign);
                for (int j = 0; j < faceNodes; ++j)
                    f[j] = (!sod && d == 0 && sign < 0 ? smooth(0, y(p, j / n), z(p, j % n), t) :
                                                         edge[j])
                               .flux(d);
                out[p >= 4] += (sign * width(p) * width(p)) * mean(f);
            });
    }

    void neighbors(Cells const& low, std::vector<Edges>& edges) {
        for (auto const& face : plan.interfaces) {
            int const l = face.left.patch, h = face.right.patch, d = face.axis, k = face.half;
            auto const get = [&](int p, int side) {
                if (!owns(p))
                    return ghost(p).low;
                ScalarFace a;
                for (int i = 0; i < faceNodes; ++i)
                    a[i] = low[p - begin][index(d, side, i)].getDensity();
                return a;
            };
            if (owns(h)) {
                auto const a = get(l, 1);
                edges[h - begin].neighbor[2 * d] = k < 0 ? a : transfer<false>(a, k);
            }
            if (owns(l)) {
                auto& a = edges[l - begin].neighbor[2 * d + 1];
                auto const b = get(h, -1);
                if (k < 0)
                    a = b;
                else {
                    auto const c = transfer<true>(b, k);
                    for (int j = 0; j < faceNodes; ++j)
                        a[j] += c[j];
                }
            }
        }
        for (int p = begin; p < end; ++p)
            plan.forEachPhysicalFace(patches, p, [&](amr::Cell, int d, int sign) {
                auto& a = edges[p - begin].neighbor[dg::toFace(d, sign)];
                for (int i = 0; i < faceNodes; ++i)
                    a[i] = low[p - begin][index(d, sign, i)].getDensity();
            });
    }

    template <RiemannSolver solver>
    void forward(State& trial, double dt, double time, Report& r) {
        using Method = Fct<solver>;
        auto& u = trial.u;
        std::vector<Edges> edges(u.size());
        Cells low(u.size());
        Budget outward{};
        exchange<false>(u);
        surfaces(u, edges, time, outward, r);
        for (int s : {0, 1})
            trial.outflow[s] += dt * outward[s];
        for (int p = begin; p < end; ++p) {
            int const a = p - begin;
            auto const& e = edges[a];
            Method::forEachLine([&](int axis, int start, int stride) {
                int const j = tangential(axis, start);
                Gas left = e.flux[2 * axis][j];
                for (int k = 0; k < n; ++k) {
                    int const i = start + k * stride;
                    Gas const right = k == n - 1 ?
                        e.flux[2 * axis + 1][j] :
                        Method::lowFlux(u[a][i], u[a][i + stride], axis, e.shocks);
                    low[a][i] += (2 / (width(p) * Line::weights[k])) * (left - right);
                    left = right;
                }
            });
            for (int i = 0; i < nodes; ++i)
                low[a][i] = u[a][i] + dt * low[a][i];
        }
        exchange<true>(low);
        neighbors(low, edges);
        nodal::Statistics stats;
        for (int p = begin; p < end; ++p) {
            int const a = p - begin;
            auto& q = u[a];
            auto const& fv = low[a];
            auto const& e = edges[a];
            for (auto const& v : fv)
                nodal::detail::checkPredictor(v, 1);
            auto const adjacent = [&](int i, double rho) {
                double lo = rho, hi = rho;
                for (int d : {0, 1, 2}) {
                    int const stride = pitch(d), j = tangential(d, i), k = (i / stride) % n;
                    double const l = k ? fv[i - stride].getDensity() : e.neighbor[2 * d][j];
                    double const h =
                        k < n - 1 ? fv[i + stride].getDensity() : e.neighbor[2 * d + 1][j];
                    lo = std::min({lo, l, h});
                    hi = std::max({hi, l, h});
                }
                return std::pair{lo, hi};
            };
            std::array<double, n> scale;
            for (int j = 0; j < n; ++j)
                scale[j] = 2 * dt / (width(p) * Line::weights[j]);
            Cell delta{};
            double const theta = Method::apply([&](int i) -> Gas const& { return q[i]; },
                [&](int i) -> Gas const& { return fv[i]; }, adjacent, scale, delta, stats, 0.,
                nullptr, e.shocks);
            nodal::detail::boundedUpdate<n>(bounds, fv, delta, theta, stats);
            auto const net = mean(e.flux[0]) - mean(e.flux[1]) + mean(e.flux[2]) - mean(e.flux[3]) +
                mean(e.flux[4]) - mean(e.flux[5]);
            r.cell = std::max(r.cell, error(mean(delta) - mean(q), (dt / width(p)) * net));
            r.correction = std::max(r.correction, error(mean(fv), mean(delta)));
            for (int i = 0; i < nodes; ++i)
                r.retained =
                    std::max(r.retained, std::abs(delta[i].getDensity() - fv[i].getDensity()));
            q = delta;
        }
        r.limited += stats.limited;
        r.cuts += stats.boundCuts;
        r.repairs += stats.boundRepairs;
        r.failures += stats.boundFailures;
        r.shortfall = std::max(r.shortfall, stats.maxBoundShortfall);
        r.valid &= stats.interfaces == Surface::kInternalFaces * u.size();
    }

    void finish(Report& r) const {
        Gas balance = (saved.outflow[0] + saved.outflow[1]) - initial;
        SodSolver const exact(1, 0, 1, .125, 0, .1, Gas::kGamma);
        for (int p = begin; p < end; ++p) {
            auto const& q = saved.u[p - begin];
            double const volume = width(p) * width(p) * width(p);
            balance += volume * mean(q);
            for (int i = 0; i < n; ++i) {
                auto const [rho, v, pressure] = exact(x(p, i) - 1, saved.time);
                for (int j = 0; j < n; ++j)
                    for (int k = 0; k < n; ++k) {
                        auto const ref = smooth(x(p, i), y(p, j), z(p, k), saved.time);
                        auto const& u = q[(i * n + j) * n + k];
                        double const w =
                            volume * Line::weights[i] * Line::weights[j] * Line::weights[k] / 64;
                        r.l1rho += w * std::abs(u.getDensity() - (sod ? rho : ref.getDensity()));
                        r.l1p +=
                            w * std::abs(u.getPressure() - (sod ? pressure : ref.getPressure()));
                    }
            }
        }
        r.balance = balance;
        r.bytes = part ? part->bytes : 0;
        r.packets = part ? part->packets : 0;
    }
};

// Use the production SSPRK(10,4) coefficients for both the nodal states
// and the signed time integral of every exterior flux.
void blend(State& u, State& anchor, int stage) {
    auto apply = [&](Gas& v, Gas& a) {
        if (stage == 5) {
            auto const diff = v - a;
            v = a + .4 * diff;
            a += .9 * diff;
        } else
            v = a + .6 * (v - a);
    };
    if (stage == 5 || stage == 10) {
        for (size_t p = 0; p < u.u.size(); ++p)
            for (int i = 0; i < nodes; ++i)
                apply(u.u[p][i], anchor.u[p][i]);
        for (int s : {0, 1})
            apply(u.outflow[s], anchor.outflow[s]);
    }
}

bool admissible(State const& trial, Bounds const& bounds, Report& r) {
    auto const& b = bounds.lower;
    bool ok = true;
    for (auto const& cell : trial.u)
        for (auto const& v : cell) {
            double const rho = v.getDensity(), tau = v.getTau();
            if (!(rho > 0 && tau > 0))
                return false;
            double const p = Gas::kGammaMinusOne * v.energyResidual(1. / rho);
            ok &= std::isfinite(rho) && std::isfinite(p) && std::isfinite(tau) && p > 0 &&
                rho >= b.rho - tolerance && p >= b.p - tolerance && tau >= b.tau - tolerance;
            r.rho = std::min(r.rho, rho);
            r.pressure = std::min(r.pressure, p);
            r.tau = std::min(r.tau, tau);
        }
    return ok;
}

bool compare(State const& local, State const& serial, int offset) {
    if (local.time != serial.time || (offset == 0 && !same(local.outflow[0], serial.outflow[0])) ||
        ((local.u.size() == serial.u.size() || offset + local.u.size() == elements) &&
            !same(local.outflow[1], serial.outflow[1])))
        return false;
    for (size_t p = 0; p < local.u.size(); ++p)
        for (int i = 0; i < nodes; ++i)
            if (!same(local.u[p][i], serial.u[p + offset][i]))
                return false;
    return true;
}

template <RiemannSolver solver>
bool attempt(Mesh& mesh, Mesh& oracle, double dt, bool inject, Report& report,
    Mesh* uninterrupted = nullptr) {
    // A rejected attempt never enters the reference trajectory. Stage
    // storage, boundary budgets and limiter accounting commit together.
    State trial = mesh.saved, anchor = mesh.saved, serial = oracle.saved, refAnchor = oracle.saved;
    Report row = report, reference, control;
    State live, liveAnchor;
    if (uninterrupted)
        live = liveAnchor = uninterrupted->saved;
    double const step = dt / 6;
    for (int stage = 1; stage <= 10; ++stage) {
        double const time = trial.time + (stage <= 5 ? stage - 1 : stage - 4) * step;
        bool ok = true;
        try {
            mesh.forward<solver>(trial, step, time, row);
            ok = admissible(trial, mesh.bounds, row);
            blend(trial, anchor, stage);
            if (!inject) {
                oracle.forward<solver>(serial, step, time, reference);
                blend(serial, refAnchor, stage);
                row.bitwise &= compare(trial, serial, mesh.begin);
                if (uninterrupted) {
                    uninterrupted->forward<solver>(live, step, time, control);
                    blend(live, liveAnchor, stage);
                    row.bitwise &= compare(trial, live, 0) && control.valid;
                }
                row.compared += trial.u.size() * nodes * Gas::kFields;
            }
        } catch (std::exception const& e) {
            std::fprintf(stderr, "Q3 stage %d: %s\n", stage, e.what());
            ok = false;
        }
        // Poison only a fine-side trace, after the second halo exchange
        // and after stage five has modified both RK registers.
        bool const poison = inject && stage == 6 && mesh.end == elements;
        if (inject && stage == 6)
            ok &= !compare(trial, mesh.saved, 0) && admissible(trial, mesh.bounds, row);
        if (poison)
            trial.u[4 - mesh.begin].front().setTau(-1.);
        bool const valid = admissible(trial, mesh.bounds, row);
        auto const vote = dist::maximum(
            {ok && row.valid && row.bitwise ? 0. : 1., !valid && mesh.end == 4 ? 1. : 0.,
                !valid && mesh.end == elements ? 1. : 0., poison ? 1. : 0.});
        if (vote[0] || vote[1] || vote[2]) {
            if (inject && stage == 6 && !vote[0] && !vote[1] && vote[2] && vote[3])
                return true;
            std::fprintf(stderr,
                "Q3 stage=%d site=%zu rho=%.17g p=%.17g tau=%.17g short=%.5g "
                "vote=%.0f%.0f%.0f%.0f\n",
                stage, dist::rank(), row.rho, row.pressure, row.tau, row.shortfall, vote[0],
                vote[1], vote[2], vote[3]);
            return false;
        }
    }
    if (inject)
        return false;
    trial.time += dt;
    serial.time += dt;
    if (uninterrupted) {
        live.time += dt;
        uninterrupted->saved = std::move(live);
    }
    mesh.saved = std::move(trial);
    oracle.saved = std::move(serial);
    ++row.accepted;
    report = row;
    return true;
}

// Fixed driver schedule. Resume the schedule at the saved accepted index.
// Stage registers and limiter scratch expire at each commit.
constexpr std::array<double, 5> schedule{1. / 32, 1. / 64, 1. / 64, 1. / 32, 1. / 32};
template <RiemannSolver solver>
bool prefix(Mesh& mesh, Mesh& oracle, Report& r) {
    r.site = dist::rank();
    r.valid = mesh.bounds.lower.rho == oracle.bounds.lower.rho &&
        mesh.bounds.lower.p == oracle.bounds.lower.p &&
        mesh.bounds.lower.tau == oracle.bounds.lower.tau;
    if (!attempt<solver>(mesh, oracle, schedule[0], false, r))
        return false;
    auto const before = mesh.saved.outflow;
    auto const accepted = r.accepted, cuts = r.cuts, limited = r.limited;
    r.rollback = attempt<solver>(mesh, oracle, schedule[0], true, r) &&
        compare(mesh.saved, oracle.saved, mesh.begin) && same(mesh.saved.outflow[0], before[0]) &&
        same(mesh.saved.outflow[1], before[1]) && mesh.saved.time == schedule[0] &&
        r.accepted == accepted && r.cuts == cuts && r.limited == limited;
    if (dist::maximum({r.rollback ? 0. : 1., 0., 0., 0.})[0])
        return false;
    return attempt<solver>(mesh, oracle, schedule[1], false, r);
}

template <RiemannSolver solver>
bool suffix(Mesh& mesh, Mesh& oracle, Report& r, Mesh* uninterrupted = nullptr) {
    while (r.accepted < schedule.size())
        if (!attempt<solver>(mesh, oracle, schedule[r.accepted], false, r, uninterrupted))
            return false;
    return mesh.saved.time == .125;
}

template <RiemannSolver solver>
Report integrate(bool shock, int coarse) {
    Mesh mesh(shock, coarse), oracle(shock, -1);
    Report r;
    r.valid = prefix<solver>(mesh, oracle, r) && suffix<solver>(mesh, oracle, r);
    mesh.finish(r);
    return r;
}

Report run(bool shock, int owner, bool hllc) {
    return hllc ? integrate<RiemannSolver::hllc>(shock, owner) :
                  integrate<RiemannSolver::llf>(shock, owner);
}

bool verify(bool shock, bool hllc, int owner, Report const& a, Report const& b) {
    double const balance = error(Gas(a.balance) + Gas(b.balance), Gas{});
    auto const check = [](Report const& r, size_t donors) {
        constexpr size_t attempts = 50 + 6;
        return r.valid && r.bitwise && r.rollback && r.accepted == 5 && r.subfaces == 800 &&
            r.bytes == donors * attempts * (faceNodes * (Gas::kFields + 1) + 3) * sizeof(double) &&
            r.packets == 2 * attempts && r.mortar < 1.e-13 && r.moment < 1.e-13 &&
            r.projection < 1.e-13 && r.cell < 1.e-13 && r.correction < 1.e-13 &&
            r.retained > 1.e-10 && r.mass > .01 && r.failures == 0 && r.shortfall == 0;
    };
    // This fixed grid tests error against the analytic solution, not a
    // convergence rate. HLLC resolves the polynomial contact to roundoff.
    double const densityError = a.l1rho + b.l1rho, pressureError = a.l1p + b.l1p;
    double const rho = std::min(a.rho, b.rho), pressure = std::min(a.pressure, b.pressure);
    double const tau = std::min(a.tau, b.tau);
    bool const ok = check(a, 4) && check(b, 16) && a.site == size_t(owner) &&
        b.site == size_t(1 - owner) &&
        a.compared + b.compared == 50 * elements * nodes * Gas::kFields && balance < 1.e-13 &&
        (shock ? a.limited + b.limited > 0 && a.cuts + b.cuts + a.repairs + b.repairs > 0 &&
                    densityError < .025 && pressureError < .035 && rho >= .125 && pressure >= .1 &&
                    tau >= Gas::entropyTracer(.1 * Gas::kInverseGammaMinusOne) :
                 densityError < (hllc ? 1.e-12 : 1.e-5) && pressureError < 1.e-12);
    std::printf(
        "mixed solver=%s problem=%s coarse=%zu fine=%zu steps=%zu rejected=%d "
        "bytes=%zu+%zu packets=%zu+%zu subfaces=%zu mortar=%.5g moment=%.5g projection=%.5g "
        "balance=%.5g cell=%.5g correction=%.5g retained=%.5g mass_flux=%.5g "
        "limited=%zu cuts=%zu repairs=%zu failures=%zu shortfall=%.5g "
        "min_rho=%.17g min_p=%.17g min_tau=%.17g L1_rho=%.10g L1_p=%.10g "
        "values=%zu bitwise=%d valid=%d\n",
        hllc ? "HLLC" : "LLF", shock ? "sod" : "smooth", a.site, b.site, a.accepted,
        int(a.rollback && b.rollback), a.bytes, b.bytes, a.packets, b.packets, a.subfaces,
        std::max(a.mortar, b.mortar), std::max(a.moment, b.moment),
        std::max(a.projection, b.projection), balance, std::max(a.cell, b.cell),
        std::max(a.correction, b.correction), std::min(a.retained, b.retained),
        std::min(a.mass, b.mass), a.limited + b.limited, a.cuts + b.cuts, a.repairs + b.repairs,
        a.failures + b.failures, std::max(a.shortfall, b.shortfall), rho, pressure, tau,
        densityError, pressureError, a.compared + b.compared, int(a.bitwise && b.bitwise), int(ok));
    return ok;
}

#include "check_amr_nodal_mixed_restart.inc"
}    // namespace

HPX_PLAIN_ACTION(restart, check_nodal_restart_action);
HPX_PLAIN_ACTION(run, check_nodal_mixed_action);

int main(int argc, char** argv) {
    namespace po = hpx::program_options;
    hpx::init_params params;
    po::options_description options("Mixed Q3 cold restart");
    options.add_options()("save", po::value<std::string>(), "checkpoint directory")(
        "recover", po::value<std::string>(), "restart directory")(
        "sites", po::value<int>()->default_value(2), "required locality count");
    params.desc_cmdline = options;
    return hpx::init(
        [](po::variables_map& vm) {
            auto const peers = hpx::find_remote_localities();
            bool const reading = vm.count("recover");
            bool const cold = reading || vm.count("save");
            int const sites = vm["sites"].as<int>();
            bool ok = (sites == 2 || (sites == 1 && cold)) && dist::sites() == size_t(sites) &&
                peers.size() + 1 == size_t(sites) && dist::rank() == 0 &&
                amr::refinementRatio() == 2 && !(reading && vm.count("save"));
            if (ok && cold) {
                auto const path = vm[reading ? "recover" : "save"].as<std::string>();
                for (int i = 0; i < (sites == 1 && !reading ? 4 : 8); ++i) {
                    Report a, b;
                    if (sites == 2) {
                        auto remote =
                            hpx::async<check_nodal_restart_action>(peers.front(), i, path, reading);
                        a = restart(i, path, reading);
                        b = remote.get();
                    } else
                        a = restart(i, path, reading);
                    ok &= audit(i, reading, a, b);
                }
            } else if (ok) {
                for (bool hllc : {false, true})
                    for (bool shock : {false, true})
                        for (int owner : {0, 1}) {
                            auto remote = hpx::async<check_nodal_mixed_action>(
                                peers.front(), shock, owner, hllc);
                            auto const a = run(shock, owner, hllc);
                            auto const b = remote.get();
                            ok &= verify(shock, hllc, owner, owner ? b : a, owner ? a : b);
                        }
            }
            hpx::finalize();
            return ok ? 0 : 1;
        },
        argc, argv, params);
}
