// The production subcycled Q3 driver must advect the oblique contact
// with either subcell flux. Keep the same two cuts, phase and end time as
// the order study. Only gather the distributed mesh at the endpoint.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <exception>
#include <limits>
#include <stdexcept>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_collectives.hpp"
#include "nodal_amr_step.hpp"
#include "nodal_amr_workers.hpp"
#include "nodal_order.hpp"
#include "options.hpp"

namespace nodal::adaptive::accuracy {
namespace {

constexpr double phase = 0.137;
constexpr int axis = 1;
using Totals = std::array<long double, Gas::kFields>;

struct Audit {
    Totals initial{}, drift{};
    double pressure = 0, rate = 0;

    // Check every accepted synchronization, including reflux. The two
    // halves use different quadrature spacings, so use the initial discrete
    // integrals and accumulate independently of the production reduction.
    void observe(Mesh const &mesh, int width, bool first = false) {
        Totals sum{};
        std::array<double, 2> speed{};
        visit(mesh, width, axis, true, phase, [&](auto i, int j, double, double w, bool, int) {
            auto const &u = mesh.state[i][j];
            if (!admissible(u)) throw std::runtime_error("Nonphysical oblique contact");
            double const inverse = 1 / u.getDensity();
            double const p = Gas::kGammaMinusOne * u.energyResidual(inverse);
            if (!std::isfinite(p)) throw std::runtime_error("Nonfinite contact pressure");
            pressure = std::max(pressure, std::abs(p - 1));
            double const sound = std::sqrt(Gas::kGamma * p * inverse);
            for (int d = 0; d < 2; ++d)
                speed[d] = std::max(speed[d], std::abs(u[d] * inverse) + sound);
            for (int f = 0; f < Gas::kFields; ++f) sum[f] += static_cast<long double>(w) * u[f];
        });
        // Both levels vote on the parent interval. The two fine steps
        // already account for the smaller cells on the refined half.
        rate = width * (speed[0] + speed[1]);
        if (first) initial = sum;
        for (int f = 0; f < Gas::kFields; ++f)
            drift[f] = std::max(drift[f], std::abs(sum[f] - initial[f]));
    }
};

using Errors = std::array<double, 4>;

Errors errors(Mesh const &mesh, int width, double time) {
    Errors result{};
    std::array<double, 2> area{};
    visit(mesh, width, axis, true, phase, [&](auto i, int j, double z, double w, bool edge, int level) {
        double const delta = std::abs(mesh.state[i][j].getDensity() - density(z, time));
        result[0] += w * delta;
        result[1] += w * delta * delta;
        if (edge) {
            result[2 + level] += w * delta;
            area[level] += w;
        }
    });
    result[1] = std::sqrt(result[1]);
    for (int l = 0; l < 2; ++l) {
        if (std::abs(area[l] - 2. / (width << l)) > 1.e-12)
            throw std::runtime_error("Incorrect oblique refinement strip");
        result[2 + l] /= area[l];
    }
    return result;
}

bool check(int width, double end, bool ader, Subcells flux, Errors &previous) {
    auto serial = contact(width, axis, true, phase);
    Audit audit;
    audit.observe(serial, width, true);
    double time = 0, firstDt = 0, secondDt = 0, stepError = 0;
    int cycles = 0;
    Statistics stats;
    {
        Transfer const transfer;
        Stepper stepper;
        stepper.setSubcells(flux);
        while (time < end) {
            double const remaining = end - time;
            double const cfl = !ader && !cycles ? 0.5 / 7 : 1. / 7;
            // Use the original SSPRK(10,4) factor independently of the
            // stepper. Include the startup half step and final clipping.
            double const expected = std::min(remaining, (ader ? 1. : 6.) * cfl / audit.rate);
            double const dt = stepper.step(serial, transfer, width, ader, remaining, cfl, true);
            if (!(dt > 0 && dt <= remaining)) throw std::runtime_error("Invalid contact timestep");
            if (cycles == 0) firstDt = dt;
            if (cycles == 1) secondDt = dt;
            stepError = std::max(stepError, std::abs(dt - expected) / expected);
            time = dt == remaining ? end : time + dt;
            ++cycles;
            audit.observe(serial, width);
        }
        stats = stepper.statistics();
    }

    auto distributed = contact(width, axis, true, phase);
    auto const batch = advanceOwners(distributed, width, ader, 0, 0., end,
        std::numeric_limits<int>::max(), flux);
    auto const &r = batch.result;
    auto const count = std::size_t(cycles);
    if (r.time != end || r.cycles != cycles || r.fineSteps != 2 * count || batch.retries ||
        r.updates != count * (9 * width * width / 2) || batch.remoteMixed != std::size_t(8 * width) ||
        !r.packets || !r.bytes || !r.transferPackets || !r.transferBytes ||
        batch.stats.interfaces != r.updates * 24 * (ader ? 1 : 10) ||
        batch.stats.interfaces != stats.interfaces || batch.stats.limited != stats.limited ||
        batch.stats.predictorFallbacks != stats.predictorFallbacks)
        throw std::runtime_error("Incorrect HPX contact exchange or update counts");
    bool const equal = serial.state.size() == distributed.state.size() &&
        std::memcmp(serial.state.data(), distributed.state.data(), serial.state.size() * sizeof(Cell)) == 0;

    auto const e = errors(distributed, width, end);
    Errors rate{};
    bool pass = equal && audit.pressure < 1.e-10 && stepError <= 8 * std::numeric_limits<double>::epsilon();
    if (!ader && width == 64 && end == 0.08) pass &= cycles == 24;
    for (auto const x : audit.drift) pass &= x < 2.e-12L;
    for (std::size_t i = 0; i < e.size(); ++i) {
        pass &= std::isfinite(e[i]) && e[i] > 0;
        if (previous[i] > 0) {
            rate[i] = std::log2(previous[i] / e[i]);
            if (width >= 32) pass &= rate[i] >= 3.7;
        }
    }
    previous = e;
    auto const &d = audit.drift;
    std::printf("contact method=%s subcell=%s W=%d t=%g cycles=%d remote_mixed=%zu "
                "fine_steps=%zu dt_first=%.12g dt_second=%.12g max_dt_rel=%.5g "
                "values=%zu bitwise=%d max_dp=%.8g px=%.5Le py=%.5Le mass=%.5Le energy=%.5Le "
                "tau=%.5Le L1=%.10g L2=%.10g coarse=%.10g fine=%.10g "
                "order_L1=%.5f order_L2=%.5f order_coarse=%.5f order_fine=%.5f "
                "limited=%zu fallbacks=%zu valid=%d\n",
        ader ? "ader" : "rk", usesHllc(flux) ? "hllc" : "llf", width, end, cycles,
        count * batch.remoteMixed, r.fineSteps, firstDt, secondDt, stepError,
        serial.state.size() * order * order * Gas::kFields, int(equal),
        audit.pressure, d[0], d[1], d[2], d[3], d[4], e[0], e[1], e[2], e[3],
        rate[0], rate[1], rate[2], rate[3], stats.limited, stats.predictorFallbacks, int(pass));
    std::fflush(stdout);
    return pass;
}

// Put either the pressure jump or the transverse contact across the
// owner boundary. Compare every node, including the two periodic seams.
void transverse(bool ader, bool mixed, bool remoteJump) {
    constexpr int width = 4;
    constexpr double dt = 1.e-7;
    int const n = mixed ? 2 * width : width;
    using Box2 = amr::Region<2>;
    Mesh serial(width, {{0, Box2({0, 0}, {width, width / 2})},
        {int(mixed), Box2({0, n / 2}, {n, n})}});
    int const shock = remoteJump ? 1 : 0;
    for (int p = 0; p < 2; ++p) {
        int const count = p ? n : width;
        auto const &box = serial.layout[p].box;
        forEach(box, [&](amr::Point x) {
            double const rho = x[1 - shock] >= count / 2 ? 2. : 1.;
            bool const high = x[shock] >= count / 2 && (remoteJump || p == 0);
            double const thermal = high ? 6. : 1.5;
            Gas u;
            u.setDensity(rho);
            u.setMomentum(shock, high ? 0. : rho);
            u.setEnergy(thermal + (high ? 0. : 0.5 * rho));
            u.setTau(Gas::entropyTracer(thermal));
            serial.state[serial.offset[p] + box.flatten(x)].fill(u);
        });
    }
    auto distributed = serial;
    Stepper stepper;
    stepper.setSubcells(Subcells::hllc);
    stepper.step(serial, Transfer{}, width, ader, dt, 1. / 7, true);
    auto const batch = advanceOwners(distributed, width, ader, 0, 0., dt, 1, Subcells::hllc);
    amr::Point const x{n / 2 - int(!remoteJump), n / 2};
    auto const i = serial.offset[1] + serial.layout[1].box.flatten(x);
    auto const rho = serial.state[i][endpoint(1 - shock, 0, 1)].getDensity();
    if (!(rho < 2. - 1.e-7) || batch.result.time != dt || !batch.result.packets ||
        bool(batch.remoteMixed) != mixed || serial.state != distributed.state)
        throw std::runtime_error("Incorrect HPX transverse shock control");
}

bool study() {
    if (amr::distributed::sites() != 2) throw std::runtime_error("Expected two HPX localities");
    bool ok = true;
    for (bool ader : {false, true})
        for (bool mixed : {false, true})
            for (bool remoteJump : {false, true})
                transverse(ader, mixed, remoteJump);
    for (auto flux : {Subcells::llf, Subcells::hllc}) {
        for (bool ader : {false, true}) {
            Errors previous{};
            for (int width : {8, 16, 32, 64})
                ok &= check(width, 0.08, ader, flux, previous);
        }
        Errors late{};
        ok &= check(16, 0.5, false, flux, late);
    }
    return ok;
}

}    // namespace
}    // namespace nodal::adaptive::accuracy

int main(int argc, char **argv) {
    globalOptions.amr.levels = 1;
    globalOptions.amr.ratio = 2;
    globalOptions.amr.subcycle = true;
    globalOptions.amr.distributed = true;
    globalOptions.hydro.reconstruction = "nodal";
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    return hpx::init([](int, char **) {
        bool pass = false;
        try {
            pass = nodal::adaptive::accuracy::study();
        } catch (std::exception const &e) {
            std::fprintf(stderr, "Oblique contact failure: %s\n", e.what());
        }
        hpx::finalize();
        return pass ? 0 : 1;
    }, argc, argv, params);
}
