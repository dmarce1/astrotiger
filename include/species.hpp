// Passive partial densities on the leaf cells of a hydro mesh.
#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <limits>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "ader.hpp"
#include "box.hpp"
#include "simd.hpp"
#include "species_transport.hpp"

namespace species {

// Resolve even stripes narrower than a cell. Use integer coordinates in
// units of 1/(width*count) so a face on a stripe boundary stays unmixed.
inline void bands(int x, int width, std::span<double> fractions) {
    auto const count = static_cast<long long>(fractions.size());
    auto const lo = x * count;
    auto const hi = lo + count;
    for (auto s = lo / width; s * width < hi; ++s) {
        auto const overlap = std::min(hi, (s + 1) * width) - std::max(lo, s * width);
        fractions[s] = double(overlap) / count;
    }
}

// Blend toward the last positive state only as far as needed. All
// components use the same weight, so a constant fraction stays constant.
struct Blend {
    double high = 0., low = 0., weight = 1.;
    void include(double value, double reference) {
        high += value;
        low += reference;
        if (value < 0)
            weight = std::min(weight, reference / (reference - value));
    }
    double fraction(double value, double reference) const {
        double const denominator = std::lerp(low, high, weight);
        return high > 0 && denominator > 0 ?
            std::max(0., std::lerp(reference, value, weight)) / denominator :
            reference / low;
    }
};

// A field has the same spatial basis as gas density. Keep means contiguous for
// output and for the positivity correction. Extra planes are species-major.
struct Field {
    std::vector<double> density, higher;
    size_t cells = 0;

    void resize(int n, size_t volume, int modes) {
        if (n < 0 || modes < 1 || (n && volume > density.max_size() / n / modes))
            throw std::length_error("Invalid hydro.species storage size");
        cells = volume;
        density.resize(n * volume);
        higher.resize(n * volume * (modes - 1));
    }

    template <typename V, size_t M>
    std::array<V, M> load(int s, size_t i) const {
        std::array<V, M> v;
        v[0] = cell_simd::load<V>(&density[s * cells + i]);
        for (size_t m = 1; m < M; ++m)
            v[m] = cell_simd::load<V>(&higher[(s * (M - 1) + m - 1) * cells + i]);
        return v;
    }

    template <typename V, size_t M>
    void store(int s, size_t i, std::array<V, M> const& v) {
        cell_simd::store(&density[s * cells + i], v[0]);
        for (size_t m = 1; m < M; ++m)
            cell_simd::store(&higher[(s * (M - 1) + m - 1) * cells + i], v[m]);
    }

    template <typename V, size_t M>
    void add(int s, size_t i, std::array<V, M> const& v, double scale) {
        auto out = load<V, M>(s, i);
        for (size_t m = 0; m < M; ++m)
            out[m] += scale * v[m];
        store(s, i, out);
    }

    // A gas limiter can change any nonconstant coefficient. Project that
    // change in the cell's mean proportions, then contract deviations from
    // a uniform mixture by ONE factor so all modes still sum to gas density.
    template <int D, int P, Degree G>
    void limit(int n, auto const& gas, Field const* anchor = nullptr) {
        limitCells<D, P, G>(n, gas, 0, cells, anchor);
    }

    template <int D, int P, Degree G>
    void limitCells(int n, auto const &gas, size_t first, size_t end, Field const *anchor = nullptr) {
        constexpr int M = kModeSize<D, P, G>;
        for (size_t i = first; i < end; ++i) {
            auto const rho = cell_simd::load<double>(gas, i);
            if (n == 1) {
                store(0, i, rho);
                continue;
            }
            auto residual = rho;
            Blend mean;
            for (int s = 0; s < n; ++s) {
                auto q = load<double, M>(s, i);
                if (anchor) {
                    mean.include(q[0], anchor->density[s * cells + i]);
                } else if (q[0] >= 0 && q[0] <= 64 * std::numeric_limits<double>::epsilon() * rho[0]) {
                    // A nearly absent component can set an arbitrary common
                    // theta from two roundoff-sized numbers. Repair only an
                    // inadmissible trace, keeping its mean exactly. Account
                    // for its new modes in the residual shared below.
                    if (std::ranges::any_of(q.begin() + 1, q.end(), [](double v) { return v != 0; }) &&
                        (q[0] == 0 || std::ranges::min(dgLegendre2Bernstein<double, D, P, G>(q)) < 0)) {
                        for (int m = 1; m < M; ++m)
                            q[m] = (q[0] / rho[0]) * rho[m];
                        store(s, i, q);
                    }
                }
                for (int m = 1; m < M; ++m)
                    residual[m] -= q[m];
            }
            // Intermediate RK predictors may overshoot before reflux. Only
            // the scratch states are normalized here. Endpoint means have
            // already been conservatively limited and balanced.
            double theta = 1;
            auto const reference = dgLegendre2Bernstein<double, D, P, G>(rho);
            for (int s = 0; s < n; ++s) {
                auto q = load<double, M>(s, i);
                if (anchor)
                    q[0] = rho[0] * mean.fraction(q[0], anchor->density[s * cells + i]);
                double const fraction = q[0] / rho[0];
                for (int m = 1; m < M; ++m)
                    q[m] += fraction * residual[m];
                store(s, i, q);
                auto const net = dgLegendre2Bernstein<double, D, P, G>(q);
                for (size_t j = 0; j < net.size(); ++j) {
                    if (net[j] < 0) {
                        double const base = fraction * std::max(0., reference[j]);
                        theta = std::min(theta, base / (base - net[j]));
                    }
                }
            }
            if (theta < 1) {
                for (int s = 0; s < n; ++s) {
                    auto q = load<double, M>(s, i);
                    double const fraction = q[0] / rho[0];
                    for (int m = 1; m < M; ++m)
                        q[m] = std::lerp(fraction * rho[m], q[m], theta);
                    store(s, i, q);
                }
            }
        }
    }
};

// The signed partial density increments are in fine-cell units. A coarse
// neighbor uses the fine/coarse volume ratio. A missing side is a boundary.
struct Transfer {
    double* values = nullptr;
    size_t stride = 0;
    double left = 1, right = 1;

    double& operator[](int s) const {
        return values[s * stride];
    }
};

struct Block : Field {
    // Local reacting RK3 has a separate rollback snapshot. Only a waiting
    // parent needs its first two derivatives through the final face solve.
    enum class Scratch : unsigned char { full, parent, leaf };

    int count = 0;
    std::vector<double> storage, transfers;
    double weight = 0;
    Field trial, previous;
    std::vector<Field> increments;
    int stage = 0;
    bool started = false, substep = false, limited = false, deviceStages = false;
    bool remote = false;
    Scratch scratch = Scratch::full;

    void resize(int n, size_t volume, int modes = 1) {
        Field::resize(n, volume, modes);
        count = n;
        if (!count)
            *this = {};
    }

    static void checkFractions(std::span<double> fractions) {
        double sum = 0;
        for (double x : fractions) {
            if (!(x >= 0 && x <= 1))
                throw std::invalid_argument("Species mass fraction outside [0, 1]");
            sum += x;
        }
        if (!(std::abs(sum - 1) <= 8. * fractions.size() * std::numeric_limits<double>::epsilon()))
            throw std::invalid_argument("Species mass fractions must sum to one");
        for (auto& x : fractions)
            x /= sum;
    }

    template <int D, int P, Degree G>
    void initialize(auto const& gas, auto const& initial, bool bandsOnly) {
        if (!count)
            return;
        constexpr auto rule = Quadrature::gaussLegendre;
        constexpr int Q = kNodeSize<D, P, rule>;
        std::vector<double> fractions(count);
        std::vector<std::array<double, Q>> nodes(bandsOnly ? 0 : count);
        for (size_t i = 0; i < cells; ++i) {
            auto const rho = cell_simd::load<double>(gas, i);
            if (bandsOnly) {
                std::ranges::fill(fractions, 0.);
                initial(i, std::array<double, D>{}, std::span(fractions));
                for (int s = 0; s < count; ++s) {
                    auto q = rho;
                    for (auto& v : q)
                        v *= fractions[s];
                    store(s, i, q);
                }
                continue;
            }
            auto const r = dgSynthesize<double, D, P, rule, G>(rho);
            for (int j = 0; j < Q; ++j) {
                std::ranges::fill(fractions, 0.);
                initial(i, getQuadraturePoint<double, D, P, rule>(j), std::span(fractions));
                checkFractions(fractions);
                for (int s = 0; s < count; ++s)
                    nodes[s][j] = r[j] * fractions[s];
            }
            for (int s = 0; s < count; ++s)
                store(s, i, dgAnalyze<double, D, P, rule, G>(nodes[s]));
        }
        limit<D, P, G>(count, gas);
    }

    Field const& initial() const {
        return substep ? previous : static_cast<Field const&>(*this);
    }

    void returnModes() {
        if (scratch != Scratch::full && substep) {
            higher.swap(previous.higher);
            substep = false;
        }
    }

    void start(int modes, int stages, int terms) {
        // After the first fine step only the original means remain live
        // for donor correction. Borrow the modes until commit or restore.
        if (started && !substep && scratch != Scratch::full)
            higher.swap(previous.higher);
        substep = started;
        if (started)
            std::swap(previous, trial);
        started = true;
        trial.resize(count, cells, modes);
        increments.resize(stages);
        if (scratch == Scratch::leaf) {
            assert(stages == 3);
            // Restore the stage-one slot on subsequent steps or retries.
            if (increments[1].density.empty())
                std::swap(increments[1], increments[2]);
            increments[2] = {};
            --stages;
        }
        for (int j = 0; j < stages; ++j)
            increments[j].resize(count, cells, terms);
    }

    void combine(int stages, auto weightAt) {
        if (scratch == Scratch::leaf && stages == 3) {
            double const a = weightAt(2);
            auto const finish = [a](auto &out, auto const &prefix, auto const &last) {
                for (size_t i = 0; i < out.size(); ++i)
                    out[i] = prefix[i] + a * last[i];
            };
            finish(trial.density, increments[0].density, increments[2].density);
            finish(trial.higher, increments[0].higher, increments[2].higher);
            return;
        }
        trial = initial();
        for (int j = 0; j < stages; ++j) {
            double const a = weightAt(j);
            if (!a)
                continue;
            auto const& k = increments[j];
            for (size_t i = 0; i < trial.density.size(); ++i)
                trial.density[i] += a * k.density[i];
            for (size_t i = 0; i < trial.higher.size(); ++i)
                trial.higher[i] += a * k.higher[i];
        }
    }

    template <int D, int P, Degree G, typename RK>
    void prepare(int index) {
        constexpr int M = kModeSize<D, P, G>;
        if (!index)
            start(M, RK::stageCount(), M);
        stage = index;
        if constexpr (RK::stageCount() == 3) {
            if (index == 2 && scratch == Scratch::leaf) {
                // Form both sums in the original Butcher order. The limiter
                // may change trial, so retain the endpoint prefix separately.
                auto const fold = [](auto &out, auto const &base, auto &k0, auto &k1) {
                    for (size_t i = 0; i < out.size(); ++i) {
                        out[i] = (base[i] + RK::a(2, 0) * k0[i]) + RK::a(2, 1) * k1[i];
                        k0[i] = (base[i] + RK::b(0) * k0[i]) + RK::b(1) * k1[i];
                        k1[i] = 0.;
                    }
                };
                fold(trial.density, initial().density, increments[0].density, increments[1].density);
                fold(trial.higher, initial().higher, increments[0].higher, increments[1].higher);
                std::swap(increments[1], increments[2]);
                return;
            }
        }
        combine(index, [index](int j) { return RK::a(index, j); });
        std::ranges::fill(increments[index].density, 0.);
        std::ranges::fill(increments[index].higher, 0.);
    }

    // The flux planes also serve gravitational work. Only a mixture
    // needs the two trailing planes for its donor fractions.
    double* total() {
        return storage.data() + (storage.size() - 2 * cells);
    }
    double* fraction() {
        return total() + cells;
    }
    double* flux(int dim) {
        return storage.data() + dim * cells;
    }

    // Physical lower faces need only one extra strip per direction.
    void begin(int dimensions, size_t surface = 0, size_t massCells = 0,
        Scratch plan = Scratch::full) {
        // A rejected step comes here before the rollback copy is restored.
        returnModes();
        if (plan != Scratch::full && scratch == Scratch::full) {
            std::vector<double>().swap(previous.higher);
            substep = false;
        }
        scratch = plan;
        if (count > 1 || massCells) {
            if (massCells)
                cells = massCells;
            if (cells > storage.max_size() / (2 * dimensions + 2)) {
                throw std::length_error("Invalid hydro mass flux size");
            }
            storage.assign((dimensions + (count > 1 ? 2 : 0)) * cells + dimensions * surface, 0.);
            if (count <= 1)
                return;
            size_t const faces = dimensions * (cells + surface);
            if (faces > transfers.max_size() / count)
                throw std::length_error("Invalid species face count");
            transfers.assign(faces * count, 0.);
            started = limited = deviceStages = false;
        }
    }

    template <typename V>
    void record(int dim, size_t i, V const& mass) {
        if (!storage.empty()) {
            auto* row = flux(dim) + i;
            cell_simd::store(row, cell_simd::load<V>(row) + weight * mass);
        }
    }

    Transfer transfer(int d, size_t i) {
        return {transfers.data() + d * cells + i, transfers.size() / count};
    }

    // Internal faces use the left cell's slot. Exterior patch slots stay
    // empty. Uniform blocks own their periodic seam or physical fluxes.
    template <bool corrections = false, int D>
    void faces(Box<D, int> const& box, bool uniform, auto const& physical, auto const& visit) {
        auto const strides = box.strides();
        for (int d = 0; d < D; ++d) {
            size_t const stride = strides[d];
            size_t const span = box.span(d) * stride;
            auto const* f = flux(d);
            auto const send = [&](size_t i, size_t j, double mass, int side = 0, size_t low = 0) {
                double const l = side < 0 ? 0. : mass;
                double const r = side > 0 ? 0. : mass;
                if constexpr (corrections) {
                    auto t = side < 0 ? transfer(D, low) : transfer(d, i);
                    if (side < 0)
                        t.left = 0;
                    if (side > 0)
                        t.right = 0;
                    visit(*this, i, l, *this, j, r, t);
                } else {
                    visit(*this, i, l, *this, j, r);
                }
            };
            for (size_t j = 0; j < cells; j += span) {
                for (size_t i = j; i < j + span - stride; ++i) {
                    send(i, i + stride, f[i]);
                }
                if (!uniform)
                    continue;
                for (size_t i = j; i < j + stride; ++i) {
                    size_t const last = i + span - stride;
                    if (physical(d)) {
                        // Extrapolate composition into the prescribed inflow.
                        size_t const low = d * (cells / box.span(d)) + j / box.span(d) + (i - j);
                        send(i, i, flux(D)[low], -1, low);
                        send(last, last, f[last], 1);
                    } else {
                        send(last, i, f[last]);
                    }
                }
            }
        }
    }
};

// Only the positivity fallback needs neighboring donor fractions and budgets.
// The common smooth path exchanges the modal data with the gas traces.
enum class Phase { trouble, donor, budget, balance };

struct Local {
    double operator()(Phase, double value) const {
        return value;
    }
};

template <class Coordinate = Local>
inline void advect(int count, auto const& blocks, auto const& faces, bool retainFluxes = false,
    Coordinate const& coordinate = {}, auto const&... validate) {
    if (count == 0)
        return;
    if (count == 1) {
        blocks([](Block& b, auto const& rho) {
            std::copy_n(std::begin(rho), b.cells, b.density.begin());
        });
        return;
    }
    // The unlimited DG update is already conservative. When a component
    // would become negative, compute the donor update and limit only the
    // antidiffusive transfer on faces that can exhaust a component.
    // An empty HPX owner must participate in the same decisions as its peers.
    bool dg = true, trouble = false;
    blocks([&](Block& b, auto const&) {
        dg = b.started;
        if (dg &&
            (b.limited || std::ranges::any_of(b.trial.density, [](double x) { return !(x >= 0); })))
            trouble = true;
    });
    trouble = coordinate(Phase::trouble, trouble) != 0;
    if (!dg || trouble)
        blocks([](Block& b, auto const&) { b.trial.density = b.density; });
    double remaining = !dg || trouble ? 1. : 0.;
    while (remaining > 0) {
        blocks([](Block& b, auto const&) {
            std::fill_n(b.fraction(), b.cells, 0.);
            std::copy_n(b.trial.density.data(), b.cells, b.total());
            for (int s = 1; s < b.count; ++s) {
                for (size_t i = 0; i < b.cells; ++i) {
                    b.total()[i] += b.trial.density[s * b.cells + i];
                }
            }
        });
        // A synchronized interval may contain many hydro steps on fine
        // patches. Subdivide the transfer if any donor would be exhausted.
        faces([](Block& l, size_t i, double fl, Block& r, size_t j, double fr, Transfer = {}) {
            if (fl > 0)
                l.fraction()[i] += fl;
            if (fr < 0)
                r.fraction()[j] -= fr;
        });
        double step = remaining;
        blocks([&](Block& b, auto const&) {
            for (size_t i = 0; i < b.cells; ++i) {
                double const rho = b.total()[i];
                if (!(rho > 0)) {
                    step = -1.;
                    continue;
                }
                double const out = b.fraction()[i];
                if (out * step > 0.99 * rho)
                    step = 0.99 * rho / out;
            }
        });
        step = coordinate(Phase::donor, step);
        if (step < 0)
            throw std::domain_error("Species donor has no mass");
        if (!(remaining - step < remaining)) {
            throw std::runtime_error("Species transport stalled");
        }
        for (int s = 0; s < count; ++s) {
            blocks([&](Block& b, auto const&) {
                for (size_t i = 0; i < b.cells; ++i) {
                    b.fraction()[i] = transport::fraction(
                        b.trial.density[s * b.cells + i], b.total()[i], step);
                }
            });
            faces(
                [&](Block& l, size_t i, double fl, Block& r, size_t j, double fr, Transfer t = {}) {
                    auto const fraction = [s](Block& b, size_t c) {
                        return b.remote ? b.density[s * b.cells + c] : b.fraction()[c];
                    };
                    double const x = fl > 0 ? fraction(l, i) : fraction(r, j);
                    auto const q = transport::donor(fl, fr, t.left, t.right, x);
                    l.trial.density[s * l.cells + i] -= q.left;
                    r.trial.density[s * r.cells + j] += q.right;
                    if (t.values)
                        t[s] -= std::abs(fl) > std::abs(fr) ? q.left : q.right;
                });
        }
        remaining -= step;
    }
    if (trouble) {
        // Zalesak's multidimensional flux correction with a shared face
        // factor across species. The corrections sum to zero at each face.
        // Reuse the discarded first stage for the outgoing budgets.
        blocks([](Block& b, auto const&) { std::ranges::fill(b.increments[0].density, 0.); });
        faces([&](Block& l, size_t i, double, Block& r, size_t j, double, Transfer t = {}) {
            double sum = 0;
            int largest = 0;
            for (int s = 0; s < count; ++s) {
                sum += t[s];
                if (std::abs(t[s]) > std::abs(t[largest]))
                    largest = s;
            }
            t[largest] -= sum;
            for (int s = 0; s < count; ++s) {
                l.increments[0].density[s * l.cells + i] += t.left * std::max(0., t[s]);
                r.increments[0].density[s * r.cells + j] -= t.right * std::min(0., t[s]);
            }
        });
        blocks([](Block& b, auto const&) {
            for (size_t k = 0; k < b.trial.density.size(); ++k) {
                auto& out = b.increments[0].density[k];
                out = transport::budget(b.trial.density[k], out);
            }
        });
        coordinate(Phase::budget, 0.);
        faces([&](Block& l, size_t i, double, Block& r, size_t j, double, Transfer t = {}) {
            double theta = 1;
            for (int s = 0; s < count; ++s) {
                if (t[s] > 0 && t.left)
                    theta = std::min(theta, l.increments[0].density[s * l.cells + i]);
                if (t[s] < 0 && t.right)
                    theta = std::min(theta, r.increments[0].density[s * r.cells + j]);
            }
            for (int s = 0; s < count; ++s) {
                double const q = transport::correction(t[s], theta, t.left, t.right);
                l.trial.density[s * l.cells + i] -= t.left * q;
                r.trial.density[s * r.cells + j] += t.right * q;
            }
        });
    }
    // Near-complete evacuation subtracts numbers much larger than the
    // remainder. Use a local bound on the operands for the roundoff check.
    blocks([](Block& b, auto const&) { std::fill_n(b.total(), b.cells, 0.); });
    faces([](Block& l, size_t i, double fl, Block& r, size_t j, double fr, Transfer = {}) {
        l.total()[i] = std::max(l.total()[i], std::abs(fl));
        r.total()[j] = std::max(r.total()[j], std::abs(fr));
    });
    bool invalid = false;
    blocks([&](Block& b, auto const& rho) {
        // The gas and species sums have different accumulation orders.
        // Assign only their rounding residual to the most abundant species
        // to keep trace abundances intact even after many timesteps.
        for (size_t i = 0; i < b.cells; ++i) {
            double total = b.trial.density[i];
            invalid |= !(total >= 0);
            size_t largest = i;
            for (size_t k = i + b.cells; k < b.trial.density.size(); k += b.cells) {
                invalid |= !(b.trial.density[k] >= 0);
                total += b.trial.density[k];
                if (b.trial.density[k] > b.trial.density[largest])
                    largest = k;
            }
            double const residual = rho[i] - total;
            if (!(std::abs(residual) <= (256. + 8. * b.count) *
                            std::numeric_limits<double>::epsilon() *
                            std::max({rho[i], total, b.total()[i]}) +
                        8. * b.count * std::numeric_limits<double>::denorm_min()) ||
                b.trial.density[largest] + residual < 0) {
                invalid = true;
                return;
            }
            b.trial.density[largest] += residual;
        }
    });
    if (coordinate(Phase::balance, invalid))
        throw std::runtime_error("Species transfer differs from the gas mass balance");
    // EOS admissibility must use the corrected endpoint before any patch commits.
    (validate(), ...);
    // Commit only after every block has passed the balance check. A rejected
    // hydro step then leaves the accepted composition intact.
    blocks([&](Block& b, auto const&) {
        b.returnModes();
        b.density.swap(b.trial.density);
        if (dg)
            b.higher.swap(b.trial.higher);
        b.started = false;
        if (!retainFluxes)
            b.storage.clear();
    });
}

// Project F_rho * X_s at the hydro quadrature nodes. The normalized
// upwind traces partition every signed nodal flux, including space-time
// mortars with both flow directions on the same face.
template <int D, int P, Degree G>
void splitFlux(
    int count, auto const& mass, auto const& trace, auto const& mean, auto const& consume) {
    constexpr int Q = kNodeSize<D, P, kSolverQuadrature>;
    auto const f = dgSynthesize<double, D, P, kSolverQuadrature, G>(mass);
    // Both normalization passes use the same donor at each node. A
    // one-sided face needs only one trace per species per pass.
    std::array<bool, Q> left;
    bool mixed = false;
    for (int j = 0; j < Q; ++j) {
        left[j] = f[j] > 0;
        mixed |= left[j] != left[0];
    }
    auto const upwind = [&](int s) {
        auto a = dgSynthesize<double, D, P, kSolverQuadrature, G>(trace(s, mixed || left[0]));
        if (mixed) {
            auto const r = dgSynthesize<double, D, P, kSolverQuadrature, G>(trace(s, false));
            for (int j = 0; j < Q; ++j)
                if (!left[j])
                    a[j] = r[j];
        }
        return a;
    };
    std::array<Blend, Q> sum{};
    auto const include = [&](int s, auto const &a) {
        for (int j = 0; j < Q; ++j)
            sum[j].include(a[j], mean(s, left[j]));
    };
    auto const project = [&](int s, auto &a) {
        for (int j = 0; j < Q; ++j)
            a[j] = f[j] * sum[j].fraction(a[j], mean(s, left[j]));
        consume(s, dgAnalyze<double, D, P, kSolverQuadrature, G>(a));
    };
    // The 3D aprox13 face fits in 13 x 16 doubles. Reuse these traces
    // across normalization and projection, including on a mixed mortar.
    if constexpr (D == 2 && P == 3 && G == Degree::total) {
        if (count == 13) {
            std::array<std::array<double, Q>, 13> donor;
            for (int s = 0; s < count; ++s) {
                donor[s] = upwind(s);
                include(s, donor[s]);
            }
            for (int s = 0; s < count; ++s)
                project(s, donor[s]);
            return;
        }
    }
    for (int s = 0; s < count; ++s)
        include(s, upwind(s));
    for (int s = 0; s < count; ++s) {
        auto a = upwind(s);
        project(s, a);
    }
}

}    // namespace species
