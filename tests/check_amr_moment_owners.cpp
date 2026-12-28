#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_moment_owners.hpp"
#include "hyper_subgrid.hpp"

namespace {

using Line = amr::moments::PulseLine;
using State = Line::State;
namespace dist = amr::distributed;
constexpr int n = Line::width, order = Line::kModeCount;
constexpr double chi = kGaussianOpacities.chi;
// The first omitted image is below a background ulp.
double const initialEnergy = 1.e-4 + 0.05 * std::sqrt(2 * std::numbers::pi);
static_assert(n % 4 == 0 && chi / n <= 1);

// A separate serial control. Map the central refined half to a uniform
// computational line of fine-width cells. The outer cells are twice as
// wide physically. Scale only their transport residual by the inverse
// Jacobian, before Scattering adds its local implicit increment. All HLL
// faces are optically thin here, so the flux itself needs no correction.
template <bool refined>
struct Reference : HyperSubgrid<double, 1, refined ? 3 * n / 2 : n, order,
                       ImexTransport<order>, RadiationState> {
    static constexpr int size = refined ? 3 * n / 2 : n;
    static constexpr double dx = refined ? 0.5 / n : 1. / n;
    using Base = HyperSubgrid<double, 1, size, order, ImexTransport<order>, RadiationState>;

    Reference() : Base(size * dx) {
        this->initialize([](auto const& x) {
            double y = x[0];
            if constexpr (refined) {
                if (y < 0.125) y *= 2;
                else if (y < 0.625) y += 0.125;
                else y = 1 - 2 * (0.75 - y);
            }
            return State({0., problems::GaussianPulse::energy(y)});
        });
    }

    auto& stageDerivativeWithScaling(double dt, int s, auto const& onScale, double depth) {
        auto& delta = Base::stageDerivativeWithScaling(dt, s, onScale, depth);
        if constexpr (refined) {
            for (auto& field : delta)
                for (auto& row : field)
                    for (int i = 0; i < n / 4; ++i) {
                        row[i] *= 0.5;
                        row[size - 1 - i] *= 0.5;
                    }
        }
        return delta;
    }

    static int index(int level, int cell) {
        if (!refined) return cell;
        if (level == 1) return cell - n / 4;
        return cell < n / 4 ? cell : cell + n / 2;
    }
};

Line::Layout layout(bool refined) {
    if (!refined) return {{0, {0, n / 2}}, {0, {n / 2, n}}};
    return {{0, {0, n / 4}}, {1, {n / 2, 3 * n / 2}}, {0, {3 * n / 4, n}}};
}

using Cell = std::array<Line::Modes, State::kFields>;

// In the slab Pxx/E=(3+4f^2)/(5+2 sqrt(4-3f^2)), f=F/E. Compare to
// this form independently of RadiationState::flux's boosted velocity.
double pressureError(State const& u) {
    double const f = u[0] / u[1];
    double const factor = (3 + 4 * f * f) / (5 + 2 * std::sqrt(4 - 3 * f * f));
    auto const flux = u.flux(0);
    if (!(flux[1] == u[0] && std::isfinite(flux[0]))) return 1.;
    return std::abs(flux[0] - factor * u[1]);
}

bool angular() {
    for (double f : {-1., -0.8, -0.2, 0., 0.2, 0.8, 1.}) {
        State const u({f, 1.}), v({0.35, 0.7});
        State const reflectedU({-f, 1.}), reflectedV({-0.35, 0.7});
        auto const a = solveRiemannProblem(u, v, 0);
        auto const b = solveRiemannProblem(reflectedV, reflectedU, 0);
        if (!(pressureError(u) < 2e-15 && std::abs(a[0] - b[0]) < 2e-15 &&
                std::abs(a[1] + b[1]) < 2e-15)) return false;
    }
    return true;
}

// The minima of these three quadratics test the full polynomial, without
// reusing the solver's Bernstein control test or its Lobatto samples.
bool cone(Cell const& u) {
    static_assert(order == 3);
    for (int sign : {-1, 0, 1}) {
        auto const mode = [&](int m) { return u[1][m] + sign * u[0][m]; };
        double const a = mode(0), b = mode(1), c = mode(2);
        double const x = c > 0 ? std::clamp(-b / (3 * c), -1., 1.) : (b > 0 ? -1. : 1.);
        double const y = a + b * x + 0.5 * c * (3 * x * x - 1);
        if (!std::isfinite(y) || !(sign ? y >= 0 : y > 0)) return false;
    }
    return true;
}

bool identical(Cell const& a, Cell const& b) {
    for (int f = 0; f < State::kFields; ++f)
        for (int m = 0; m < order; ++m)
            if (std::bit_cast<std::uint64_t>(a[f][m]) != std::bit_cast<std::uint64_t>(b[f][m]))
                return false;
    return true;
}

bool rejection() {
    Line line(layout(true));
    line.initialize();
    std::vector<Cell> saved;
    line.visit([&](int, int, double, Cell const& u) { saved.push_back(u); });
    bool badInitial = false, badStep = false;
    try {
        // Only the owner of the last patch sees the invalid samples.
        line.initialize([](double x) { return State({0., x > 0.875 ? -1. : 2.}); });
    } catch (std::invalid_argument const&) {
        badInitial = true;
    }
    try {
        line.step(dist::sites() == 1 ? 0. : line.maxStep() / (1 + dist::rank()));
    } catch (std::invalid_argument const&) {
        badStep = true;
    }
    bool ok = badInitial && badStep && !line.traffic().bytes;
    std::size_t i = 0;
    line.visit([&](int, int, double, Cell const& u) { ok &= identical(u, saved.at(i++)); });
    line.step(line.maxStep());
    return ok && i == saved.size();
}

struct Result {
    std::size_t steps = 0;
    double reference = 0, parity = 0, energy = 0, angular = 0, netFlux = 0;
    std::size_t violations = 0, changed = 0, checked = 0;

    template <bool refined>
    void sample(Line const& line, Line const& serial, Reference<refined> const& control) {
        using Ref = Reference<refined>;
        std::array<Cell, Ref::size> cells;
        double total = 0, signedFlux = 0;
        serial.visit([&](int l, int i, double h, Cell const& u) {
            cells[Ref::index(l, i)] = u;
            total += h * u[1][0];
            signedFlux += h * u[0][0];
        });
        energy = std::max(energy, std::abs(total - initialEnergy));
        netFlux = std::max(netFlux, std::abs(signedFlux));
        line.visit([&](int l, int i, double, Cell const& u) {
            int const j = Ref::index(l, i);
            ++checked;
            changed += !identical(u, cells[j]);
            violations += !cone(u);
            angular = std::max(angular, pressureError(State({u[0][0], u[1][0]})));
            for (int f = 0; f < State::kFields; ++f) {
                for (int m = 0; m < order; ++m) {
                    double const v = u[f][m];
                    double const expected = control.state()[f][m][j];
                    violations += !std::isfinite(expected) || !std::isfinite(v);
                    reference = std::max(reference, std::abs(v - expected));
                    double const mirror = cells[Ref::size - 1 - j][f][m];
                    // Reflected odd Legendre modes change sign, as does F_x.
                    double const sign = (m % 2 == 0) == (f == 1) ? 1. : -1.;
                    parity = std::max(parity, std::abs(v - sign * mirror));
                }
            }
        });
    }
};

// Independently total the actual owner fields at the final time. These
// three scalars per worker are test diagnostics, outside the step counters.
bool ownerBudget(Line const& line, int expectedCells) {
    std::vector<std::vector<double>> send(dist::sites());
    send[0] = {double(line.size()), 0., 0.};
    line.visit([&](int, int, double dx, Cell const& u) {
        send[0][1] += dx * u[1][0];
        send[0][2] += dx * u[0][0];
    });
    auto const received = dist::exchange(std::move(send));
    if (dist::rank() != 0) return true;
    double count = 0, energy = 0, flux = 0;
    for (auto const& row : received) {
        count += row.at(0);
        energy += row.at(1);
        flux += row.at(2);
    }
    std::printf("owner_cells=%.0f energy_error=%.4g signed_flux=%.4g\n",
        count, energy - initialEnergy, flux);
    return count == expectedCells && std::abs(energy - initialEnergy) < 5e-13 &&
        std::abs(flux) < 5e-13;
}

template <bool refined>
bool run(bool reversed) {
    using Ref = Reference<refined>;
    auto const patches = layout(refined);
    Line line(patches, reversed ? Line::Placement::reversed : Line::Placement::natural);
    Line serial(patches, Line::Placement::serial);
    Ref control;
    problems::Scattering<order, 1> source;
    Result result;
    line.initialize();
    serial.initialize();
    result.sample(line, serial, control);
    double t = 0;
    constexpr double end = 0.2;
    while (t < end) {
        double const dt = std::min(end - t, 0.6 * Ref::dx / (2 * order - 1));
        line.step(dt);
        serial.step(dt);
        source.advance(control, dt, chi, chi * Ref::dx);
        t += dt;
        ++result.steps;
        result.sample(line, serial, control);
    }
    auto const& traffic = line.traffic();
    auto const stages = result.steps * Line::RungeKutta::stageCount();
    // Two cuts between owners: the periodic seam and one internal
    // interface. For the mixed mesh only the latter is coarse/fine.
    auto const packets = dist::sites() == 2 ? stages : 0;
    auto const reductions = dist::sites() == 2 ? 2 * result.steps + stages : 0;
    bool const ok = ownerBudget(line, Ref::size) && line.size() > 0 && result.checked == (result.steps + 1) * line.size() &&
        !result.changed && !result.violations && result.reference < 5e-12 &&
        result.parity < 5e-12 && result.energy < 5e-13 && result.netFlux < 5e-13 &&
        result.angular < 5e-15 && traffic.buffers == packets && traffic.traces == 2 * packets &&
        traffic.mixed == (refined ? packets : 0) && traffic.bytes == 4 * sizeof(double) * packets &&
        traffic.exchanges == packets && traffic.reductions == reductions;
    std::printf("sites=%zu rank=%zu refined=%d reversed=%d cells=%d steps=%zu checks=%zu "
        "changed=%zu bad=%zu control=%.4g parity=%.4g energy=%.4g net_flux=%.4g "
        "closure=%.4g traces=%zu remote_cf=%zu bytes=%zu buffers=%zu exchanges=%zu "
        "reductions=%zu ok=%d\n", dist::sites(), dist::rank(), int(refined), int(reversed),
        line.size(), result.steps, result.checked, result.changed, result.violations,
        result.reference, result.parity, result.energy, result.netFlux, result.angular,
        traffic.traces, traffic.mixed, traffic.bytes, traffic.buffers, traffic.exchanges,
        traffic.reductions, int(ok));
    std::fflush(stdout);
    return ok;
}

}    // namespace

bool checkMomentOwners() {
    bool const pressure = angular();
    bool const rejected = rejection();
    bool ok = pressure && rejected;
    std::printf("rank=%zu angular=%d rejection=%d\n", dist::rank(), int(pressure), int(rejected));
    ok &= run<false>(false);
    ok &= run<true>(false);
    if (dist::sites() == 2) ok &= run<true>(true);
    return ok;
}

HPX_PLAIN_ACTION(checkMomentOwners, checkMomentOwnersAction);

int main(int argc, char** argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    hpx::program_options::options_description options("M1 Gaussian owner pilot");
    options.add_options()("sites", hpx::program_options::value<int>()->default_value(1),
        "Expected number of HPX localities");
    params.desc_cmdline = options;
    return hpx::init([](hpx::program_options::variables_map& vm) {
        auto const sites = dist::sites();
        bool ok = sites <= 2 && int(sites) == vm["sites"].as<int>();
        if (ok) {
            std::vector<hpx::future<bool>> results;
            for (auto const& peer : hpx::find_remote_localities())
                results.push_back(hpx::async<checkMomentOwnersAction>(peer));
            ok = checkMomentOwners();
            for (auto& result : results) ok &= result.get();
        }
        hpx::finalize();
        return ok ? 0 : 1;
    }, argc, argv, params);
}
