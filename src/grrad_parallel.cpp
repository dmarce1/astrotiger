#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "grrad_parallel.hpp"
#include "grrad_spectrum.hpp"
#include "grrad_stencil.hpp"
#include "grrad_validated.hpp"
#include "valencia_coupled.hpp"
#ifdef GRRAD_CUDA
#include "grrad_cuda_exchange.hpp"
#include "grrad_cuda_packets.hpp"
#include "grrad_cuda_stage.hpp"
#endif

namespace grrad {
namespace {

using detail::Grid;

struct Evaluation {
    std::vector<double> source, flux, blue, red;
    std::vector<detail::Projection> projection;
    std::vector<detail::EdgeWeights> edge;

    void resize(Grid const &g, bool resident = false) {
        if (!resident) {
            auto const n = g.width() * g.points;
            source.resize(n);
            flux.resize(n * 3);
            if (g.bands > 1) {
                blue.resize(n);
                red.resize(n);
            }
        }
        if (g.bands > 1) {
            projection.resize(g.points);
            edge.resize(g.bands - 1);
        }
    }

    std::vector<double> traces(Grid const &g, std::span<double const> u) const {
        auto const w = g.width(), count = 2 * g.plane();
        std::vector<double> halo(2 * count * w);
        for (std::size_t i = 0; i < count; ++i) {
            auto const point = g.tracePoint(i);
            double *dest = halo.data() + 2 * i * w;
            std::copy_n(u.data() + point * w, w, dest);
            if (!flux.empty()) {
                for (std::size_t b = 0; b < g.bands; ++b) {
                    std::copy_n(flux.data() + 3 * (point * w + b * g.fields), g.fields,
                        dest + w + b * g.fields);
                }
            }
        }
        return halo;
    }

    void run(Parallel const &p, Grid const &g, std::span<double const> u,
        std::span<double> result) const {
        std::vector<double> halo;
        if (g.split) halo = p.faces(traces(g, u));
        detail::Fields const data{u.data(), flux.data(), source.data(), halo.data(),
            blue.data(), red.data(), projection.data(), edge.data()};
#ifdef GRRAD_CUDA
        if (p.device()) {
            detail::launchStencil(g, data, result.data());
            return;
        }
#endif
        for (std::size_t i = 0; i < u.size(); ++i) {
            result[i] = data.rate(g, i);
        }
    }
};

void evaluateCPU(auto const &evaluate, Grid const &g, std::span<fo_ccz4::State const> geometry,
    std::span<Material const> matter, std::span<double const> u, Evaluation &e,
    std::span<State> gain, std::span<Moments> stress, bool fixedOpacity) {
    std::ranges::fill(gain, State{});
    std::ranges::fill(stress, Moments{});
    detail::forEachPoint(g.points, geometry, matter, [&](std::size_t i, Frame const &f, Material const &mat) {
        for (std::size_t b = 0; b < g.bands; ++b) {
            auto const o = i * g.width() + b * g.fields;
            auto const part = [&](auto &a) {
                return a.empty() ? std::span<double>{} : std::span(a).subspan(o, g.fields);
            };
            State exchange{};
            auto const m = evaluate(f, u.subspan(o, g.fields), part(e.source),
                std::span(e.flux).subspan(o * 3, 3 * g.fields), mat, &exchange, part(e.blue), part(e.red));
            if (!gain.empty()) {
                for (int k = 0; k < 4; ++k) gain[i][k] += exchange[k];
            }
            if (!stress.empty()) {
                auto &s = stress[i];
                s.energy += m.energy;
                for (int d = 0; d < 3; ++d) {
                    s.flux[d] += m.flux[d];
                    for (int j = 0; j < 3; ++j) s.pressure[d][j] += m.pressure[d][j];
                }
            }
        }
    }, fixedOpacity);
}

} // namespace

double Parallel::stage(Transport &tr, Shape orders, Vec const &dx, double dt, bool nodal,
    std::span<fo_ccz4::State const> geometry, std::span<double const> u, std::span<double> out,
    std::span<Material const> matter, std::span<radiation::FrequencyGroup const> groups,
    std::span<State> gain, std::span<Moments> stress, fo_ccz4::Parameters const *gravity,
    Vec &speed, bool fixedOpacity) const {
    Grid g{};
    Evaluation e;
#ifdef GRRAD_CUDA
    gpu::ResidentStage resident;
    std::vector<double> halo;
#endif
    double spectral = 0;
    Vote v{};
    auto const globalVote = checked([&] {
        Vec spacing = dx;
        if (!nodal) {
            for (int d = 0; d < 3; ++d) if (global[d] == 1) spacing[d] = 1;
        }
        Nodal const mesh(tr, local, orders, spacing);
        g.fields = tr.fields();
        g.bands = std::max<std::size_t>(1, groups.size());
        g.points = mesh.size();
        g.nodes = mesh.nodes;
        g.split = ranks > 1;
        g.pn = tr.pn();
        g.dt = dt;
        g.nodal = nodal;
        auto const n = g.points;
        if (u.size() != out.size() || u.data() == out.data() || u.size() % n ||
            (u.size() / n) % g.bands || u.size() / n / g.bands != g.fields ||
            u.size() > std::numeric_limits<std::size_t>::max() / 3 ||
            (geometry.size() != n && geometry.size() != 1) ||
            (matter.size() > 1 && matter.size() != n) ||
            (!gain.empty() && gain.size() != n) || (!stress.empty() && stress.size() != n) ||
            !(dt >= 0 && std::isfinite(dt))) {
            throw std::invalid_argument("Invalid local GR radiation stage storage or timestep");
        }
        for (int d = 0; d < 3; ++d) {
            g.cells[d] = local[d];
            g.order[d] = orders[d];
            g.stride[d] = mesh.stride[d];
            g.step[d] = mesh.step[d];
            auto const &r = mesh.rules[d];
            for (std::size_t j = 0; j < orders[d]; ++j) {
                g.lift[d][j] = 0.5 / (spacing[d] * r.w[j]);
                for (std::size_t k = 0; k < orders[d]; ++k) {
                    g.derivative[d][j][k] = r.d[j][k] / spacing[d];
                }
            }
        }
        if (!groups.empty()) {
            spectral = spectralFactor(groups);
            for (auto const &m : matter) {
                if (m.absorption || m.scattering) {
                    throw std::invalid_argument("Apply frequency-dependent interactions separately");
                }
            }
        }
        auto const a = tr.speeds(geometry, matter, !nodal && g.bands > 1 ? &v[3] : nullptr);
        std::copy(a.begin(), a.end(), v.begin());
        if (gravity) {
            for (auto const &metric : geometry) {
                for (int d = 0; d < 3; ++d) {
                    if (global[d] > 1) v[d] = std::max(v[d], fo_ccz4::maxSpeed(metric, d, *gravity));
                }
            }
        }
        e.resize(g, device());
        if (g.bands > 1) {
            for (std::size_t b = 0; b < g.bands - 1; ++b) {
                double const x = groups[b].upper;
                e.edge[b] = {x / (x - (b ? groups[b - 1].upper : 0)),
                    b + 2 == g.bands ? 1 : x / (groups[b + 1].upper - x)};
            }
            detail::forEachFrame(n, geometry, [&](std::size_t i, Frame const &frame) {
                e.projection[i].volume = frame.volume;
                for (int j = 0; j < 3; ++j) {
                    Vec unit{};
                    unit[j] = 1;
                    auto const column = frame.lower(unit);
                    for (int k = 0; k < 3; ++k) e.projection[i].lower[k][j] = column[k];
                }
            });
        }
#ifdef GRRAD_CUDA
        if (device()) {
            gpu::evaluateStage(resident, tr, g.bands, geometry, u, matter, gain, stress, fixedOpacity);
            // Finish all fallible packing before the vote that precedes faces().
            if (g.split) {
                halo = e.traces(g, u);
                resident.copyFaces(g, halo.data());
            }
            return;
        }
#endif
        auto const evaluate = [&tr](auto &&...args) { return tr.evaluateValidated(args...); };
        evaluateCPU(evaluate, g, geometry, matter, u, e, gain, stress, fixedOpacity);
    }, v);
    double inv = 0;
    for (int d = 0; d < 3; ++d) {
        g.speed[d] = speed[d] = globalVote[d];
        if (global[d] > 1 || orders[d] > 1) inv += orders[d] * orders[d] * speed[d] / dx[d];
    }
    if (!nodal && !(dt * (inv + spectral * globalVote[3]) <= 1 + 8 * std::numeric_limits<double>::epsilon())) {
        throw std::domain_error("GR radiation transport CFL exceeds one");
    }
    checked([&] {
#ifdef GRRAD_CUDA
        if (device()) {
            if (g.split) halo = faces(std::move(halo));
            resident.apply(g, u.data(), halo.data(), e.projection.data(), e.edge.data(), out.data());
            return;
        }
#endif
        e.run(*this, g, u, out);
    });
    return inv == 0 ? std::numeric_limits<double>::infinity() : 1 / inv;
}

void Parallel::advance(Transport &tr, Vec const &dx, double dt,
    std::span<fo_ccz4::State const> geometry, std::span<double const> u, std::span<double> next,
    std::span<Material const> matter, std::span<radiation::FrequencyGroup const> groups,
    std::span<State> gasGain, std::span<Moments> stress) const {
    Vec speed{};
    stage(tr, {1, 1, 1}, dx, dt, false, geometry, u, next, matter, groups, gasGain, stress,
        nullptr, speed);
}

double Parallel::rhs(Transport &tr, Shape orders, Vec const &dx,
    std::span<fo_ccz4::State const> geometry, std::span<double const> u, std::span<double> rate,
    std::span<Material const> matter, std::span<radiation::FrequencyGroup const> groups,
    std::span<State> gasGain, std::span<Moments> stress) const {
    Vec speed{};
    return stage(tr, orders, dx, 0, true, geometry, u, rate, matter, groups, gasGain, stress,
        nullptr, speed);
}

void Parallel::advanceCoupled(Transport &tr, Vec const &dx, double dt, std::span<Cell const> current,
    std::span<double const> u, std::span<Cell> next, std::span<double> updated,
    Opacity const &opacity, bool fixed, fo_ccz4::Parameters const &gravity,
    std::span<radiation::FrequencyGroup const> groups) const {
    coupled(tr, dx, dt, current, u, next, updated, opacity, fixed, gravity, groups);
}

void Parallel::advanceCoupled(Transport &tr, Vec const &dx, double dt, std::span<Cell const> current,
    std::span<double const> u, std::span<Cell> next, std::span<double> updated,
    PairCurrent const &pairs, bool fixed, fo_ccz4::Parameters const &gravity,
    std::span<radiation::FrequencyGroup const> groups) const {
    coupled(tr, dx, dt, current, u, next, updated, pairs, fixed, gravity, groups);
}

template <class Model>
void Parallel::coupled(Transport &tr, Vec const &dx, double dt, std::span<Cell const> current,
    std::span<double const> u, std::span<Cell> next, std::span<double> updated,
    Model const &model, bool fixed, fo_ccz4::Parameters const &gravity,
    std::span<radiation::FrequencyGroup const> groups) const {
    constexpr bool pairs = std::is_same_v<Model, PairCurrent>;
    constexpr std::size_t fields = 5 + pairs;
    auto const &opacity = detail::grayOpacity(model);
    // Pair transport also needs the final gray M1 admissibility vote.
    bool const grayM1 = groups.empty() && !tr.pn() && tr.degree() == 1;
    bool const exchangeActive = opacity.absorption || opacity.scattering;
    std::vector<fo_ccz4::State> geometry;
    std::vector<Material> matter;
    std::vector<State> gain(pairs ? 0 : count);
    std::vector<Moments> stress(fixed ? 0 : count);
    Evaluation gas;
    Grid g{};
    std::vector<double> conserved(fields * count), trial(conserved.size());
    checked([&] {
        if (current.size() != count || next.size() != count || current.data() == next.data() ||
            tr.degree() == 0 || (exchangeActive && !groups.empty())) {
            throw std::invalid_argument("Invalid coupled GR radiation mesh or closure");
        }
        if constexpr (pairs) {
            if (device()) {
                throw std::invalid_argument("Coupled GR pair evolution requires CPU transport");
            }
            model.validate(count, u, updated);
        }
        if (!fixed) gravity.validate();
        if (exchangeActive) {
            detail::validateOpacity(opacity.absorption, opacity.scattering);
        }
        geometry.reserve(count);
        if (exchangeActive && !grayM1) matter.reserve(count);
        g.fields = fields;
        g.bands = g.nodes = 1;
        g.points = count;
        g.split = ranks > 1;
        g.dt = dt;
        for (int d = 0; d < 3; ++d) {
            g.cells[d] = local[d];
            g.order[d] = g.stride[d] = 1;
            g.step[d] = d ? local[d - 1] * g.step[d - 1] : 1;
            if (global[d] > 1) {
                if (!(dx[d] > 0)) throw std::invalid_argument("Invalid GR cell width");
                g.lift[d][0] = 0.5 / dx[d];
            }
        }
        gas.resize(g);
        for (std::size_t i = 0; i < count; ++i) {
            auto const &cell = current[i];
            geometry.push_back(cell.geometry);
            auto const point = detail::gasPoint(model, cell.geometry, cell.gas, i);
            if (exchangeActive && !grayM1) {
                // Stage checks the remaining thermal inputs on both CPU and GPU.
                matter.push_back(detail::thermalMaterial(opacity, Frame(cell.geometry), point.primitive));
            }
            auto const source = valencia::sources(cell.geometry, point);
            std::copy(source.begin(), source.end(), gas.source.begin() + fields * i);
            std::copy(cell.gas.begin(), cell.gas.end(), conserved.begin() + fields * i);
            if constexpr (pairs) {
                // Zero geometric source. Send Q and its x flux in the existing gas trace.
                conserved[fields * i + 5] = model.current[i];
            }
            for (int d = 0; d < 3; ++d) {
                if (global[d] > 1) {
                    auto const f = point.flux(cell.geometry, cell.gas, d);
                    auto const offset = fields * (3 * i + d);
                    std::copy(f.begin(), f.end(), gas.flux.begin() + offset);
                    if constexpr (pairs) {
                        gas.flux[offset + 5] = model.flux(i, point, cell.geometry, d);
                    }
                }
            }
        }
    });
    Vec speed{};
    stage(tr, {1, 1, 1}, dx, dt, false, geometry, u, updated, matter, groups, gain, stress,
        fixed ? nullptr : &gravity, speed, true);
    std::copy(speed.begin(), speed.end(), g.speed);
    for (std::size_t i = 0; i < gain.size(); ++i) {
        gas.source[fields * i + valencia::tau] += gain[i][0];
        for (int k = 0; k < 3; ++k) gas.source[fields * i + k] += gain[i][k + 1];
    }
    checked([&] { gas.run(*this, g, conserved, trial); });

    std::vector<double> halo;
    auto const nvar = geometry[0].size();
    if (!fixed && g.split) {
        halo.resize(2 * g.plane() * nvar);
        for (std::size_t j = 0; j < halo.size() / nvar; ++j) {
            auto const i = j % g.plane() * local[0] + j / g.plane() * (local[0] - 1);
            std::copy_n(geometry[i].data(), nvar, halo.data() + j * nvar);
        }
        halo = faces(std::move(halo));
    }
    checked([&] {
        for (std::size_t i = 0; i < count; ++i) {
            auto const &metric = geometry[i];
            auto &cell = next[i];
            cell.geometry = metric;
            std::copy_n(trial.data() + fields * i, 5, cell.gas.begin());
            if constexpr (pairs) {
                model.next[i] = trial[fields * i + 5];
            }
            if (!fixed) {
                auto const point = detail::gasPoint(model, metric, current[i].gas, i);
                auto rate = fo_ccz4::rhs(metric, {}, gravity);
                valencia::addMatter(rate, point, gravity);
                addMatter(rate, metric, Frame(metric), stress[i], gravity);
                for (std::size_t k = 0; k < nvar; ++k) cell.geometry[k] += dt * rate[k];
                for (int d = 0; d < 3; ++d) {
                    if (global[d] == 1) continue;
                    auto const neighbor = [&](bool plus) {
                        if (d == 0 && g.split && i % local[0] == (plus ? local[0] - 1 : 0)) {
                            fo_ccz4::State external{};
                            auto const j = i / local[0] + (plus ? g.plane() : 0);
                            std::copy_n(halo.data() + j * nvar, nvar, external.data());
                            return external;
                        }
                        return geometry[g.neighbor(i, d, plus)];
                    };
                    auto const l = fo_ccz4::fluctuations(neighbor(false), metric, d, gravity);
                    auto const r = fo_ccz4::fluctuations(metric, neighbor(true), d, gravity);
                    for (std::size_t k = 0; k < nvar; ++k) {
                        cell.geometry[k] -= dt / dx[d] * (l.right[k] + r.left[k]);
                    }
                }
                fo_ccz4::project(cell.geometry);
            }
        }
        if (grayM1 && exchangeActive) {
#ifdef GRRAD_CUDA
            if (device()) {
                gpu::exchange(next, updated, opacity, dt);
            } else
#endif
            {
                for (std::size_t i = 0; i < count; ++i) {
                    State rad{};
                    std::copy_n(updated.data() + 4 * i, 4, rad.begin());
                    detail::exchangeValidated(next[i].geometry, rad, next[i].gas, opacity, dt);
                    std::copy_n(rad.begin(), 4, updated.data() + 4 * i);
                }
            }
        }
        for (std::size_t i = 0; i < count; ++i) {
            auto const &cell = next[i];
            if (grayM1 && !exchangeActive) {
                State rad{};
                std::copy_n(updated.data() + 4 * i, 4, rad.begin());
                Frame(cell.geometry).m1(rad);
            }
            detail::gasPoint(model, cell.geometry, cell.gas, i, true);
        }
    });
}

HybridStep Parallel::hybrid(std::span<Packet const> packets, double J, HybridLayer const &layer,
    PacketMetric const &metric, double time, double dt, std::mt19937_64 &rng,
    std::size_t emitter, PacketDeposit const &deposit) const {
    Vote vote{};
    HybridStep result;
    auto const totals = checked([&] {
        if (emitter >= ranks || !(J >= 0 && std::isfinite(J))) {
            throw std::invalid_argument("Invalid hybrid reservoir or owner");
        }
        // Exactly one leakage and thermal source. The other ranks transport
        // only their census and add just the admissions to the shared pool.
        auto own = layer;
        if (me != emitter) own.emittingWidth = 0;
        double const reservoir = me == emitter ? J : 0;
        auto advance = &advanceHybrid;
#ifdef GRRAD_CUDA
        if (device()) advance = &gpu::advanceHybrid;
#endif
        result = advance(packets, reservoir, own, metric, time, dt, rng, deposit);
        vote[4] = result.J;
    }, vote);
    result.J = totals[4];
    return result;
}

} // namespace grrad
