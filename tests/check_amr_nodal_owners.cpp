// Synchronized two-owner nodal test. Two unit cells on the left, two
// refined parents on the right. Only traces cross x=1. All other patch
// boundaries are local or transmissive. No public problem registration.
//
// Related checks: conservative subcell transfer on adaptive meshes
// (Zanotti et al., arXiv:1412.0081) and LGL subcell flux limiting
// (Rueda-Ramirez et al., arXiv:2202.00576). This tests balance and
// admissibility on a fixed layout, without an entropy-stability claim.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <limits>
#include <optional>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>
#include <hpx/serialization/array.hpp>

#include "amr_distribution.hpp"
#include "amr_transfer.hpp"
#include "nodal_hydro.hpp"

namespace {

namespace dist = amr::distributed;
using Plan = amr::ExchangePlanD<2>;
constexpr int n = 3;
// Sixteen synchronized forward Euler steps to t=1/8. The initial
// piecewise-constant Sod data need several steps to exercise both
// rejection and acceptance of density antidiffusion on the fine half.
constexpr int stages = 16;
constexpr double dt = 1. / 128;
using Gas = EulerState<double, 2>;
using Line = nodal::detail::Line<n>;
using DG = DgNodal<double, 2, n, Quadrature::gaussLobatto>;
using Fct = nodal::detail::FluxCorrection<2, n>;
using Contact =
    nodal::detail::FluxCorrection<2, n, nodal::DensityBounds::sensor, RiemannSolver::hllc>;

Gas flux(Gas const& left, Gas const& right, int axis, bool hllc) {
    return hllc ? Contact::lowFlux(left, right, axis) : Fct::lowFlux(left, right, axis);
}

// Independent Sod mass flux at rest. Roe-based outer speeds reduce to
// -a_L and a_Roe for these data. No normal compression at t=0.
double initialFlux(bool hllc) {
    double const a = std::sqrt(5. / 3);
    if (!hllc)
        return .5 * a * (1 - .125);
    double const root = std::sqrt(.125);
    double const roe = a * std::sqrt((1 + .8 * root) / (1 + root));
    double const contact = .9 / (a + .125 * roe);
    return a * contact / (a + contact);
}
using Face = std::array<Gas, n>;
using Cell = std::array<Gas, n * n>;
using Fluxes = std::array<Face, 4>;

struct Report {
    Gas::BaseType balance{};
    double projection = 0, correction = 0, accepted = 0, mortar = 0;
    double cellError = 0;
    int firstChange = 0;
    double density = std::numeric_limits<double>::infinity();
    double pressure = density, tau = density;
    size_t site = 0, bytes = 0, packets = 0, subfaces = 0, limited = 0;
    double lowDensity = density, lowPressure = density;
    size_t cuts = 0;
    bool valid = true, bitwise = true;

    void check(double& error, double a, double b) {
        valid &= std::isfinite(a) && std::isfinite(b);
        error = std::max(error, std::abs(a - b));
    }

    template <typename Archive>
    void serialize(Archive& ar, unsigned) {
        ar & balance & projection & correction & accepted & mortar & density & pressure & tau;
        ar & cellError & firstChange & lowDensity & lowPressure & cuts;
        ar & site & bytes & packets & subfaces & limited & valid & bitwise;
    }
};

// Analytic density wave with transverse curvature and a mixed term. The
// constant pressure and velocity make every conserved field representable.
// At the Sod break use two distinct one-sided values even at shared nodes.
Gas initial(bool shock, bool right, double x, double y) {
    if (shock)
        return initSodShockTube<double, 2>({right ? .5 : 0., y});
    double const rho = 1 + (x + y * (y + x)) / 512;
    double const internal = Gas::kInverseGammaMinusOne;
    Gas u;
    u.setDensity(rho);
    u.setMomentum(0, rho / 8);
    u.setMomentum(1, rho / 16);
    u.setEnergy(internal + (5. / 512) * rho);
    u.setTau(Gas::entropyTracer(internal));
    return u;
}

Cell sample(bool shock, bool right, double x, double y, double h) {
    Cell u;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            u[n * i + j] = initial(shock, right, x + .5 * h * i, y + .5 * h * j);
    return u;
}

// Use the existing 1D Legendre transfer in each tensor direction. The
// restriction already contains the Jacobian, including on the mortar.
template <bool toParent>
Face transfer(Face const& input, int half) {
    Face result;
    for (int f = 0; f < Gas::kFields; ++f) {
        Line::Volume line;
        for (int i = 0; i < n; ++i)
            line[i] = input[i][f];
        auto const modes = Line::toLegendre(line);
        auto const shifted =
            toParent ? amr::restrictChild<1, n>(modes, half) : amr::prolong<1, n>(modes, half);
        auto const out = Line::fromLegendre(shifted);
        for (int i = 0; i < n; ++i)
            result[i][f] = out[i];
    }
    return result;
}

template <bool toParent>
Cell project(Cell state, int child) {
    Fct::forEachLine([&](int axis, int start, int step) {
        Face line;
        for (int i = 0; i < n; ++i)
            line[i] = state[start + i * step];
        auto const out = transfer<toParent>(line, (child >> axis) & 1);
        for (int i = 0; i < n; ++i)
            state[start + i * step] = out[i];
    });
    return state;
}

// Independent Simpson integration on a unit face or element.
Gas mean(Face const& v) {
    return (1. / 6) * (v[0] + 4. * v[1] + v[2]);
}

Gas mean(Cell const& u) {
    Face rows;
    for (int i = 0; i < n; ++i)
        rows[i] = mean(Face{u[n * i], u[n * i + 1], u[n * i + 2]});
    return mean(rows);
}

void subcells(Cell& u, bool shock, double x, double y, Report& r) {
    auto const exact = sample(shock, true, x, y, .5);
    // Integrate each individual subcell independently so permuting two
    // children or averages cannot pass a round trip with the inverse map.
    Cell expected;
    constexpr double width = .5 / n;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            expected[n * i + j] = mean(sample(shock, true, x + width * i, y + width * j, width));
    auto const integral = mean(u);
    for (int f = 0; f < Gas::kFields; ++f) {
        DG::Volume nodes;
        for (int i = 0; i < n * n; ++i)
            nodes[i] = u[i][f];
        auto const averages = DG::toSubcell(nodes);
        double sum = 0;
        for (double a : averages)
            sum += a;
        r.check(r.projection, sum / (n * n), integral[f]);
        auto const recovered = DG::fromSubcell(averages);
        for (int i = 0; i < n * n; ++i) {
            r.check(r.projection, nodes[i], exact[i][f]);
            r.check(r.projection, averages[i], expected[i][f]);
            r.check(r.projection, recovered[i], nodes[i]);
            u[i][f] = recovered[i];
        }
    }
}

// Limit the already conservative correction, never individual states.
// Use lower bounds admitted by both the old element and its FV predictor
// (Guermond, Popov & Tomas, arXiv:1807.02563). Density and tracer are
// linear. Ideal-gas pressure is concave, so its chord is a safe lower
// bound and the same scalar can be used on every internal face.
double lowerBoundFactor(Cell const& u, Cell const& low, Cell const& delta, double factor) {
    auto const pressure = [](Gas const& v) {
        return Gas::kGammaMinusOne * v.energyResidual(1 / v.getDensity());
    };
    double pMin = pressure(u.front()), pMax = pMin;
    double rhoMin = u.front().getDensity(), tauMin = u.front().getTau();
    for (auto const* state : {&u, &low}) {
        for (auto const& v : *state) {
            double const p = pressure(v);
            pMin = std::min(pMin, p);
            pMax = std::max(pMax, p);
            rhoMin = std::min(rhoMin, v.getDensity());
            tauMin = std::min(tauMin, v.getTau());
        }
    }
    // Isobaric advection can legitimately move a density extremum out of
    // an element. Leave contacts within roundoff to the density sensor.
    if (pMax - pMin <= 128 * std::numeric_limits<double>::epsilon() * pMax)
        return factor;
    double cap = 1.;
    auto const limit = [&](double base, double value, double lower) {
        if (value < lower)
            cap = std::min(cap, (base - lower) / (base - value));
    };
    for (int i = 0; i < n * n; ++i) {
        Gas const candidate = low[i] + factor * delta[i];
        limit(low[i].getDensity(), candidate.getDensity(), rhoMin);
        limit(low[i].getTau(), candidate.getTau(), tauMin);
        limit(pressure(low[i]), pressure(candidate), pMin);
    }
    return factor * cap;
}

void update(Cell& u, Fluxes const& faces, double h, Report& r, bool hllc, bool bounded) {
    std::array<double, n> scale;
    for (int i = 0; i < n; ++i)
        scale[i] = 2 * dt / (h * Line::weights[i]);
    Cell low = u;
    Fct::forEachLine([&](int axis, int start, int step) {
        int const line = axis == 0 ? start : start / n;
        Gas left = faces[2 * axis][line];
        for (int k = 0; k < n; ++k) {
            int const i = start + k * step;
            Gas const right =
                k + 1 == n ? faces[2 * axis + 1][line] : flux(u[i], u[i + step], axis, hllc);
            low[i] += scale[k] * (left - right);
            left = right;
        }
    });
    // This isolated test deliberately bounds by element-local neighbors
    // of the frozen predictor. The only inter-element flux is the common
    // face flux above. No correction requires an additional density halo.
    auto const bounds = [&](int i, double rho) {
        double lo = rho, hi = rho;
        for (int step : {1, n}) {
            int const k = (i / step) % n;
            for (int s : {-1, 1}) {
                if (k + s < 0 || k + s >= n)
                    continue;
                double const neighbor = low[i + s * step].getDensity();
                lo = std::min(lo, neighbor);
                hi = std::max(hi, neighbor);
            }
        }
        return std::pair{lo, hi};
    };
    for (auto const& v : low) {
        r.lowDensity = std::min(r.lowDensity, v.getDensity());
        r.lowPressure = std::min(r.lowPressure, nodal::detail::checkPredictor(v, 1));
    }
    Cell change{};
    nodal::Statistics stats;
    auto const input = [&](int i) -> Gas const& { return u[i]; };
    auto const predicted = [&](int i) -> Gas const& { return low[i]; };
    double const factor = hllc ?
        Contact::apply(input, predicted, bounds, scale, change, stats, 0.) :
        Fct::apply(input, predicted, bounds, scale, change, stats, 0.);
    r.limited += stats.limited;
    r.valid &= stats.interfaces == Fct::kInternalFaces && factor >= 0 && factor <= 1;
    double const applied = bounded ? lowerBoundFactor(u, low, change, factor) : factor;
    r.cuts += applied < factor;
    for (int i = 0; i < n * n; ++i) {
        u[i] = low[i] + applied * change[i];
        double const p = nodal::detail::checkPredictor(u[i], 1);
        r.pressure = std::min(r.pressure, p);
        r.density = std::min(r.density, u[i].getDensity());
        r.tau = std::min(r.tau, u[i].getTau());
        r.accepted = std::max(r.accepted, std::abs(u[i].getDensity() - low[i].getDensity()));
    }
    auto const before = mean(low), after = mean(u);
    for (int f = 0; f < Gas::kFields; ++f)
        r.check(r.correction, before[f], after[f]);
}

Plan::Layout layout() {
    Plan::Layout patches;
    auto const add = [&](int level, amr::Point x) {
        patches.push_back({level, amr::Region<2>(1).shift(x)});
    };
    for (int y : {0, 1})
        add(0, {0, y});
    for (int y : {0, 1})
        for (int c = 0; c < 4; ++c)
            add(1, amr::childPoint(amr::Point{1, y}, c));
    return patches;
}

Plan makePlan(Plan::Layout const& patches) {
    auto index = amr::validateLayout(patches, 2, amr::Topology<2>{{true, true}});
    return Plan(patches, 2, std::move(index), false);
}

Face trace(Cell const& u, int axis, int sign) {
    Face out;
    int const start = sign < 0 ? 0 : (n - 1) * (axis == 0 ? n : 1);
    for (int i = 0; i < n; ++i)
        out[i] = u[start + (axis == 0 ? 1 : n) * i];
    return out;
}

// The serial oracle has no partition or ghosts. The split run stores
// only owned volumes and one face per distinct remote interface donor.
struct Mesh {
    Plan::Layout patches = layout();
    Plan plan = makePlan(patches);
    std::optional<dist::Partition<2>> part;
    int begin = 0, end = 10;
    std::vector<Cell> cells;
    std::vector<Face> halo;
    Report report;
    bool shock, hllc;
    bool bounded;

    Mesh(bool sod, int coarseOwner, bool contact, bool method)
      : shock(sod)
      , hllc(contact)
      , bounded(method) {
        if (coarseOwner >= 0) {
            std::vector<size_t> owners(10, 1 - coarseOwner);
            owners[0] = owners[1] = coarseOwner;
            part.emplace(patches, plan, std::move(owners));
            if (part->owns(0))
                end = 2;
            else
                begin = 2;
            halo.resize(begin ? 2 : 4);
        }
        cells.resize(end - begin);
        for (int y : {0, 1}) {
            if (!begin)
                cells[y] = sample(shock, false, 0, y, 1.);
            if (end == 2)
                continue;
            auto const parent = sample(shock, true, 1, y, 1.);
            for (int c = 0; c < 4; ++c) {
                auto& child = cells[2 + y * 4 + c - begin];
                child = project<false>(parent, c);
                subcells(child, shock, 1 + .5 * (c % 2), y + .5 * (c / 2), report);
            }
        }
        restrictParents(true);
    }

    void restrictParents(bool checkNodes) {
        if (end == 2)
            return;
        for (int y : {0, 1}) {
            Cell parent{};
            Gas average;
            for (int c = 0; c < 4; ++c) {
                auto const& child = cells[2 + 4 * y + c - begin];
                parent += project<true>(child, c);
                average += .25 * mean(child);
            }
            auto const actual = mean(parent);
            for (int f = 0; f < Gas::kFields; ++f)
                report.check(report.projection, actual[f], average[f]);
            if (checkNodes) {
                auto const exact = sample(shock, true, 1, y, 1.);
                for (int i = 0; i < n * n; ++i)
                    for (int f = 0; f < Gas::kFields; ++f)
                        report.check(report.projection, parent[i][f], exact[i][f]);
            }
        }
    }

    bool owns(int p) const {
        return p >= begin && p < end;
    }

    Face& ghost(int p) {
        // Fine donors touching x=1 have even x-fastest child indices.
        return halo.at(p < 2 ? p : (p - 2) / 2);
    }

    void exchange() {
        if (!part)
            return;
        part->halos<dist::HaloStencil::interfaces>(
            0, patches, n * Gas::kFields, 0, [&](amr::Cell c, bool mixed, auto transferValue) {
                int const p = c.patch;
                report.valid &= mixed && c.index == 0 && (p < 2 || p % 2 == 0);
                auto exchangeFace = [&](Face& face) {
                    for (auto& v : face)
                        for (auto& x : v)
                            transferValue(x);
                };
                if (owns(p)) {
                    auto face = trace(cells[p - begin], 0, p < 2 ? 1 : -1);
                    exchangeFace(face);
                } else {
                    exchangeFace(ghost(p));
                }
            });
        report.bytes = part->bytes;
        report.packets = part->packets;
    }

    void step(int stage) {
        std::vector<Fluxes> faces(cells.size());
        auto const get = [&](int p, int axis, int sign) {
            return owns(p) ? trace(cells[p - begin], axis, sign) : ghost(p);
        };
        for (auto const& face : plan.interfaces) {
            int const l = face.left.patch, r = face.right.patch, d = face.axis;
            auto left = get(l, d, 1);
            auto const right = get(r, d, -1);
            if (face.half >= 0) {
                report.valid &= d == 0 && l < 2 && r == 2 + 4 * l + 2 * face.half;
                ++report.subfaces;
                left = transfer<false>(left, face.half);
            }
            Face flux;
            for (int i = 0; i < n; ++i)
                flux[i] = ::flux(left[i], right[i], d, hllc);
            if (owns(r))
                faces[r - begin][2 * d] = flux;
            if (face.half < 0) {
                faces[l - begin][2 * d + 1] = flux;
                continue;
            }
            if (shock && stage == 0) {
                double const exact = initialFlux(hllc);
                report.check(report.mortar, mean(flux).getDensity(), exact);
            }
            if (owns(l)) {
                auto const coarse = transfer<true>(flux, face.half);
                auto const a = mean(coarse), b = mean(flux);
                for (int f = 0; f < Gas::kFields; ++f)
                    report.check(report.mortar, a[f], .5 * b[f]);
                faces[l - begin][2 * d + 1] += coarse;
            }
        }
        for (int p = begin; p < end; ++p) {
            double const h = p < 2 ? 1 : .5;
            auto& u = cells[p - begin];
            auto& out = faces[p - begin];
            plan.forEachPhysicalFace(patches, p, [&](amr::Cell, int axis, int sign) {
                auto const edge = trace(u, axis, sign);
                auto& flux = out[dg::toFace(axis, sign)];
                for (int i = 0; i < n; ++i)
                    flux[i] = edge[i].flux(axis);
                report.balance += Gas::BaseType((dt * h * sign) * mean(flux));
            });
            auto const before = mean(u);
            update(u, out, h, report, hllc, bounded);
            auto const after = mean(u);
            report.balance += Gas::BaseType((h * h) * (after - before));
            Gas const net = mean(out[0]) - mean(out[1]) + mean(out[2]) - mean(out[3]);
            for (int f = 0; f < Gas::kFields; ++f)
                report.check(report.cellError, after[f] - before[f], (dt / h) * net[f]);
        }
        if (!report.firstChange && report.accepted > 1.e-12)
            report.firstChange = stage + 1;
        restrictParents(false);
    }
};

Report run(bool shock, int coarseOwner, bool hllc, bool bounded) {
    Mesh distributed(shock, coarseOwner, hllc, bounded);
    Mesh serial(shock, -1, hllc, bounded);
    auto& r = distributed.report;
    r.site = dist::rank();
    for (int stage = 0; stage < stages; ++stage) {
        distributed.exchange();
        // Leave the exchange before checking the step. A failed local
        // predictor must not strand its peer in the next generation.
        try {
            distributed.step(stage);
            serial.step(stage);
            for (int p = distributed.begin; p < distributed.end; ++p) {
                for (int i = 0; i < n * n; ++i)
                    for (int f = 0; f < Gas::kFields; ++f) {
                        double const a = distributed.cells[p - distributed.begin][i][f];
                        double const b = serial.cells[p][i][f];
                        r.bitwise &= std::isfinite(a) &&
                            std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b);
                    }
            }
            r.valid &= serial.report.valid && r.bitwise;
        } catch (std::exception const& e) {
            std::fprintf(stderr, "site=%zu stage=%d %s\n", r.site, stage, e.what());
            r.valid = false;
        }
        if (dist::maximum({r.valid ? 0. : 1., 0., 0., 0.})[0] != 0) {
            r.valid = false;
            break;
        }
    }
    return r;
}

bool verify(
    bool shock, int owner, bool hllc, bool bounded, Report const& coarse, Report const& fine) {
    // Partition counts packed trace data only, excluding HPX envelopes,
    // control reductions and the return of the diagnostic record.
    constexpr size_t bytes = stages * n * Gas::kFields * sizeof(double);
    double error = 0;
    for (int f = 0; f < Gas::kFields; ++f) {
        double const residual = coarse.balance[f] + fine.balance[f];
        if (!std::isfinite(residual))
            return false;
        error = std::max(error, std::abs(residual));
    }
    auto const check = [](Report const& r) {
        return r.valid && r.packets == stages && r.subfaces == 4 * stages &&
            r.projection < 1.e-13 && r.mortar < 1.e-13 && r.correction < 1.e-13 &&
            r.cellError < 1.e-13 && r.density > 0 && r.pressure > 0 && r.tau > 0;
    };
    auto const minDensity = std::min(coarse.density, fine.density);
    auto const minPressure = std::min(coarse.pressure, fine.pressure);
    // These are validation thresholds, never inputs to the limiter.
    constexpr double roundoff = 64 * std::numeric_limits<double>::epsilon();
    double const tauRight = Gas::entropyTracer(.1 * Gas::kInverseGammaMinusOne);
    bool const boundsOk = !bounded || !shock ||
        (minDensity >= .125 - roundoff && minPressure >= .1 - roundoff &&
            std::min(coarse.tau, fine.tau) >= tauRight - roundoff && fine.cuts > 0);
    bool const ok = boundsOk && check(coarse) && check(fine) && coarse.site == size_t(owner) &&
        fine.site == size_t(1 - owner) && coarse.bytes == 2 * bytes && fine.bytes == 4 * bytes &&
        error < 1.e-13 && fine.accepted > 1.e-12 &&
        (shock ? coarse.limited > 0 && fine.limited > 0 &&
                    Gas(coarse.balance).getDensity() < -1.e-3 :
                 !fine.limited && !coarse.limited && !fine.cuts && !coarse.cuts);
    std::printf("solver=%s bounded=%d problem=%s coarse=%zu fine=%zu bytes=%zu+%zu packets=%zu+%zu "
                "subfaces=%zu+%zu "
                "projection=%.4g mortar=%.4g correction=%.4g balance=%.4g limited=%zu+%zu "
                "cell_error=%.4g first_change=%d fine_change=%.8g "
                "cuts=%zu+%zu low_rho=%.17g low_p=%.17g min_rho=%.17g min_p=%.17g min_tau=%.17g "
                "bitwise=%d valid=%d\n",
        hllc ? "HLLC" : "LLF", bounded, shock ? "sod" : "smooth", coarse.site, fine.site,
        coarse.bytes, fine.bytes, coarse.packets, fine.packets, coarse.subfaces, fine.subfaces,
        fine.projection, std::max(coarse.mortar, fine.mortar),
        std::max(coarse.correction, fine.correction), error, coarse.limited, fine.limited,
        std::max(coarse.cellError, fine.cellError), fine.firstChange, fine.accepted, coarse.cuts,
        fine.cuts, std::min(coarse.lowDensity, fine.lowDensity),
        std::min(coarse.lowPressure, fine.lowPressure), minDensity, minPressure,
        std::min(coarse.tau, fine.tau), int(coarse.bitwise && fine.bitwise), int(ok));
    return ok;
}

}    // namespace

HPX_PLAIN_ACTION(run, check_nodal_owners_action);

int main(int argc, char** argv) {
    return hpx::init(
        [](int, char**) {
            auto const peers = hpx::find_remote_localities();
            bool ok = dist::sites() == 2 && peers.size() == 1 && dist::rank() == 0 &&
                amr::refinementRatio() == 2;
            if (!ok) {
                std::fprintf(stderr, "Requires exactly two HPX localities and dyadic refinement\n");
            } else {
                for (bool hllc : {false, true})
                    for (bool bounded : {false, true})
                        for (bool shock : {false, true}) {
                            for (int owner : {0, 1}) {
                                auto pending = hpx::async<check_nodal_owners_action>(
                                    peers.front(), shock, owner, hllc, bounded);
                                auto const a = run(shock, owner, hllc, bounded);
                                auto const b = pending.get();
                                ok &= verify(
                                    shock, owner, hllc, bounded, owner ? b : a, owner ? a : b);
                            }
                        }
            }
            hpx::finalize();
            return ok ? 0 : 1;
        },
        argc, argv);
}
