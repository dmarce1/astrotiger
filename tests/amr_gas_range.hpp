// Verify the same non-dyadic volume average on one or more FFT owners.
#pragma once

#include <array>
#include <cfenv>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <span>
#include <utility>
#include <vector>

#include "amr_collectives.hpp"
#include "amr_launch.hpp"
#include "amr_poisson.hpp"
#include "amr_slab_gas.hpp"

namespace gas_range {

namespace d = amr::distributed;

struct Mesh {
    amr::PatchBox<3> box{0, amr::Region<3>(6)};
    std::array<std::array<double, 216>, 1> density{};
    int baseWidth() const { return 6; }
    std::size_t size() const { return 1; }
    std::size_t owner(std::size_t) const { return d::sites() - 1; }
    auto const &region(std::size_t) const { return box; }
    auto const &state(std::size_t) const { return *this; }
    auto const &getDensity() const { return density; }
};

// Check the contiguous cells used by SlabGas against the coordinate API,
// including a three-site four-plane multigrid with an empty owner.
inline bool samePotential(d::PeriodicPoisson const &field, int n) {
    auto const slab = field.potentialSlab();
    int const count = field.planeCount();
    if (!count)
        return slab.empty();
    std::size_t const plane = std::size_t(n) * n;
    if (slab.size() != (count + 2) * plane)
        return false;
    std::size_t cell = plane;
    for (int x = 0; x < count; ++x)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k)
                if (slab[cell++] != field.potential(field.firstPlane() + x, j, k))
                    return false;
    return true;
}

inline bool verify(double constant) {
    constexpr int width = 8;
    constexpr double profile[]{4.75, .25, 1.75};
    Mesh mesh;
    bool const owner = d::rank() == mesh.owner(0);
    if (owner)
        forEach(mesh.box.box, [&](auto x) {
            mesh.density[0][mesh.box.box.flatten(x)] = profile[x[0] % 3];
        });
    d::PeriodicPoisson field(width, 1., constant, 0, false, gravity::Method::fft);
    d::SlabGas gas(mesh, field, width);
    auto const views = [](auto const &packets) {
        std::vector<std::span<double const>> in;
        for (auto const &packet : packets)
            in.emplace_back(packet);
        return in;
    };
    std::vector<std::vector<double>> out(d::sites());
    gas.pack(out);
    auto const queries = d::exchange(std::move(out));
    auto in = views(queries);
    gas.deposit(in, field.scalarSource());
    d::Result solve{};
    field.solve(solve);

    // Each split spans just two planes. Only continuations need extra
    // range. Completed replies keep the original stride.
    std::size_t split = 0;
    for (int x = 0; x < 6; ++x) {
        auto const first = field.owner(x * width / 6);
        auto const last = field.owner(((x + 1) * width - 1) / 6);
        split += first == d::rank() && first != last;
    }
    constexpr int bits = std::numeric_limits<double>::digits;
    constexpr int parts = (std::numeric_limits<long double>::digits + bits - 1) / bits;
    // Exercise both the initial solve and the residual-work continuation.
    std::vector<double> const work(field.planeCount() * width * width, .5);
    bool ok = samePotential(field, width);
    for (bool const step : {false, true}) {
        std::vector<double> cells(owner ? (step ? 5 : 4) * 216 : 0);
        std::vector<std::vector<double>> answers(d::sites());
        d::Result traffic{};
        std::feclearexcept(FE_INVALID | FE_OVERFLOW);
        gas.sample(answers, work, step, traffic, cells);
        ok &= !std::fetestexcept(FE_INVALID | FE_OVERFLOW);
        auto const replies = d::exchange(std::move(answers));
        auto packets = views(replies);
        gas.unpack(packets, cells, step);

        // Projection gives [4.75,1.75,.75,1.75] repeated twice, a cosine
        // plus the Nyquist mode. Centered differences kill the latter.
        // Grid forces [0,-K,0,K], K=4G/pi, do not fit double at large G.
        if (owner)
            forEach(mesh.box.box, [&](auto x) {
                constexpr double fraction[]{-.25, -.5, .75};
                auto const i = mesh.box.box.flatten(x);
                double const expected = 4 / std::numbers::pi * fraction[x[0] % 3];
                ok &= std::abs(cells[3 * i] / constant - expected) < 1.e-13;
                ok &= std::abs(cells[3 * i + 1] / constant) < 1.e-13;
                ok &= std::abs(cells[3 * i + 2] / constant) < 1.e-13;
                ok &= std::isfinite(cells[3 * 216 + i]);
                if (step)
                    ok &= cells[4 * 216 + i] == .5;
            });

        std::size_t const stride = (constant == 1 ? 4 : 1 + 3 * (parts + 1)) + step;
        ok &= traffic.gravityBytes == 36 * split * stride * sizeof(double);
        ok &= traffic.gravityPackets == (split != 0);
        for (auto const packet : packets)
            ok &= packet.empty();
    }
    return ok;
}

}    // namespace gas_range
