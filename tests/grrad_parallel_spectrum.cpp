#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cmath>
#include <exception>
#include <limits>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include "constants.hpp"
#include "grrad_parallel_spectrum.hpp"

namespace grrad {
namespace {

void compare(double actual, double reference, double tolerance) {
    if (!(std::abs(actual - reference) <= tolerance)) {
        throw std::runtime_error("Parallel GR spectral exchange differs from serial reference");
    }
}

fo_ccz4::State background() {
    fo_ccz4::AdmData a;
    a.lapse = .625;
    a.shift = {.03, -.11, .13};
    a.spatial = {4, 1, -.5, 3, .125, 2};
    return fo_ccz4::fromAdm(a);
}

std::size_t index(Parallel const &domain, std::size_t i) {
    auto const local = domain.localShape()[0];
    return domain.offset() + i % local + i / local * domain.shape()[0];
}

template <class Site>
void checkGray(Parallel const &domain) {
    auto const g = background();
    Frame const frame(g);
    auto const velocity = frame.toCoord({.13, -.11, .27});
    std::vector<Site> cells(domain.size());
    std::vector<double> packed(4 * domain.size());
    Opacity const opacity{3., .5, 1., 1.4};
    double const dt = .01;
    auto const initial = [&](std::size_t i) {
        Site site{};
        site.geometry = g;
        double const pressure = .2 + .001 * index(domain, i);
        if constexpr (std::is_same_v<Site, Cell>) {
            site.gas = valencia::fromPrimitive(g, {1, velocity, pressure}, opacity.gamma);
        } else {
            site.gas = grmhd::fromPrimitive(g, {1, velocity, pressure, {.1, -.02, .03}, .01},
                opacity.gamma);
        }
        return site;
    };
    auto const rad = frame.pack(.12, {.04, -.01, .03});
    domain.checked([&] {
        for (std::size_t i = 0; i < cells.size(); ++i) {
            cells[i] = initial(i);
            std::copy(rad.begin(), rad.end(), packed.data() + 4 * i);
        }
    });
    auto const initialCells = cells;
    auto const initialPacked = packed;
    int const iterations = exchange(domain, cells, packed, opacity, dt);
    Parallel::Vote scalar{};
    auto const expected = domain.checked([&] {
        auto const exact = [](double a, double b) {
            if (std::bit_cast<std::uint64_t>(a) != std::bit_cast<std::uint64_t>(b)) {
                throw std::runtime_error("CPU gray batch and scalar exchange differ");
            }
        };
        for (std::size_t i = 0; i < cells.size(); ++i) {
            auto ref = initial(i);
            auto u = rad;
            scalar[0] = std::max(scalar[0], double(exchange(g, u, ref.gas, opacity, dt)));
            if (iterations < 1 || cells[i].geometry != ref.geometry) {
                throw std::runtime_error("Parallel GR gray exchange failed");
            }
            for (std::size_t j = 0; j < u.size(); ++j) {
                if (domain.device()) compare(packed[4 * i + j], u[j], 2.e-11);
                else exact(packed[4 * i + j], u[j]);
            }
            for (std::size_t j = 0; j < ref.gas.size(); ++j) {
                if (domain.device()) compare(cells[i].gas[j], ref.gas[j], 2.e-11);
                else exact(cells[i].gas[j], ref.gas[j]);
            }
        }
    }, scalar);
    if (domain.device()) return;
    domain.checked([&] {
        if (iterations != expected[0]) throw std::runtime_error("CPU gray iteration mismatch");
    });

    auto const reject = [&](bool empty, double step, Opacity const &medium) {
        auto input = initialCells;
        auto radiation = initialPacked;
        bool rejected = false;
        try {
            if (empty) {
                exchange(domain, std::span<Site>{}, std::span<double>{}, medium, step);
            } else {
                exchange(domain, input, radiation, medium, step);
            }
        } catch (std::invalid_argument const &) {
            rejected = true;
        } catch (std::domain_error const &) {
            rejected = true;
        }
        domain.checked([&] {
            if (!rejected || radiation != initialPacked) {
                throw std::runtime_error("CPU gray batch accepted invalid input or modified radiation");
            }
            for (std::size_t i = 0; i < input.size(); ++i) {
                if (input[i].gas != initialCells[i].gas || input[i].geometry != initialCells[i].geometry) {
                    throw std::runtime_error("Rejected CPU gray batch modified gas or geometry");
                }
            }
        });
    };

    // Infinity is ordered and must still fail the finite input checks.
    auto const infinity = std::numeric_limits<double>::infinity();
    auto invalid = opacity;
    invalid.absorption = infinity;
    reject(false, infinity, opacity);
    reject(false, dt, invalid);
    reject(true, dt, opacity);
}

} // namespace

void testSpectral(Parallel const &domain) {
    checkGray<Cell>(domain);
    checkGray<gpu::MagneticCell>(domain);

    using Solver = radiation::MultigroupExchange<1>;
    using Band = radiation::FrequencyGroup;
    constexpr double t = 1.e10, gamma = 5. / 3, heat = .01, dt = .01;
    constexpr std::size_t width = 8;
    auto const c = getCodeConstants();
    double const bb = c.aR * std::pow(t, 4), rho = bb / 1.e-4;
    double const mu = t * c.kB / ((gamma - 1) * c.amu * heat);
    std::array const bands{Band{t, 0, 2}, Band{std::numeric_limits<double>::infinity(), 0, 2}};
    Solver solver(bands, radiation::Redistribution::none, radiation::Compton::full);
    std::array<Solver::Moments, 2> scratch{};
    Transport tr(1, false, 8);
    Frame const frame(background());
    auto const size = domain.size();
    auto const shape = domain.shape();
    auto const total = shape[0] * shape[1] * shape[2];
    Vec const dx{1, 1, 1};
    std::vector<Cell> all(total), current(size), next(size);
    std::vector<double> global(width * total), u(width * size), out(u.size());
    std::vector<valencia::Conserved> rates(size);
    std::vector<double> pairs(size);
    domain.checked([&] {
        // Replicate only this tiny serial reference. The initial pulse varies
        // across x boundaries, including the periodic wrap and a ragged split.
        for (std::size_t i = 0; i < total; ++i) {
            auto &cell = all[i];
            cell.geometry = background();
            Vec const v = frame.toCoord({.25, -.15, .10});
            cell.gas = valencia::fromPrimitive(cell.geometry, {rho, v, rho * (gamma - 1) * heat}, gamma);
            for (int b = 0; b < 2; ++b) {
                tr.isotropic(frame, .001 * (b + 1) * (1 + .1 * i) * bb,
                    std::span(global).subspan(width * i + 4 * b, 4));
            }
        }
        for (std::size_t i = 0; i < size; ++i) {
            auto const j = index(domain, i);
            current[i] = all[j];
            std::copy_n(global.data() + width * j, width, u.data() + width * i);
        }
        out = u;
    });

    spectrumRate(domain, tr, current, out, rates, solver, scratch, mu, gamma, 0, pairs);
    domain.checked([&] {
        for (std::size_t i = 0; i < size; ++i) {
            std::array<double, 1> z{};
            for (int b = 0; b < 2; ++b) {
                tr.unpack(frame, std::span(u).subspan(width * i + 4 * b, 4), scratch[b]);
            }
            auto const expected = spectrumRate(frame, solver, scratch, current[i].gas, mu, gamma, 0, z);
            if (!(z[0] > 0)) {
                throw std::runtime_error("Missing positive pair production rate");
            }
            compare(pairs[i], z[0], 1.e-10 * z[0]);
            for (int j = 0; j < 5; ++j) {
                compare(rates[i][j], expected[j], 1.e-12 * bb);
            }
            for (int b = 0; b < 2; ++b) {
                State packed{};
                tr.pack(frame, scratch[b], packed);
                for (int j = 0; j < 4; ++j) {
                    compare(out[width * i + 4 * b + j], packed[j], 1.e-12 * bb);
                }
            }
        }
    });

    // Exercise the extended packed layout on uneven partitions. Start
    // with free shells only, so the atomic gain is radiative capture.
    radiation::PairModel model{{1., 1.3, 2.}};
    model.cooling = true;
    model.leptonTransport = true;
    model.leptonScattering = .25;
    model.positronium = true;
    model.cutoff = .12;
    Solver extended(bands, radiation::Redistribution::none, radiation::Compton::full, model);
    auto const stride = model.bins();
    std::vector<double> populations(stride * size);
    for (std::size_t i = 0; i < size; ++i) {
        populations[i * stride + 1] = 1.e-5;
        populations[i * stride + model.index(1, 2)] = -1.e-6;
    }
    auto const before = populations;
    out = u;
    spectrumRate(domain, tr, current, out, rates, extended, scratch, mu, gamma, 0, populations);
    domain.checked([&] {
        for (std::size_t i = 0; i < size; ++i) {
            for (int b = 0; b < 2; ++b) {
                tr.unpack(frame, std::span(u).subspan(width * i + 4 * b, 4), scratch[b]);
            }
            std::vector<double> z(before.data() + i * stride, before.data() + (i + 1) * stride);
            auto const expected = spectrumRate(frame, extended, scratch, current[i].gas, mu, gamma, 0, z);
            if (!(z[model.freeBins()] > 0 && z[model.freeBins() + 1] > 0)) {
                throw std::runtime_error("Missing GR positronium production");
            }
            for (std::size_t j = 0; j < stride; ++j) {
                compare(populations[i * stride + j], z[j], 1.e-15 + 2.e-9 * std::abs(z[j]));
            }
            for (int j = 0; j < 5; ++j) {
                compare(rates[i][j], expected[j], 1.e-11 * bb);
            }
            for (int b = 0; b < 2; ++b) {
                State packed{};
                tr.pack(frame, scratch[b], packed);
                for (int j = 0; j < 4; ++j) {
                    compare(out[width * i + 4 * b + j], packed[j], 1.e-11 * bb);
                }
            }
        }
    });

    // An invalid buffer on one locality must fail everywhere before traces
    // are sent. The next collective then exercises reuse after that failure.
    bool rejected = false;
    try {
        auto const bad = std::span(scratch).first(domain.rank() == 0 ? 1 : 2);
        advanceSpectral(domain, tr, dx, dt, current, u, next, out, solver, bad, mu, gamma);
    } catch (std::exception const &) {
        rejected = true;
    }
    domain.checked([&] {
        if (!rejected) {
            throw std::runtime_error("Missing collective GR spectral buffer rejection");
        }
    });
    advanceSpectral(domain, tr, dx, dt, current, u, next, out, solver, scratch, mu, gamma);
    domain.checked([&] {
        std::vector<Cell> reference(total);
        std::vector<double> result(global.size());
        advanceSpectral(tr, shape, dx, dt, all, global, reference, result, solver, scratch, mu, gamma);
        for (std::size_t i = 0; i < size; ++i) {
            auto const k = index(domain, i);
            for (std::size_t j = 0; j < width; ++j) {
                compare(out[width * i + j], result[width * k + j], 1.e-12 * bb);
            }
            for (int j = 0; j < 5; ++j) {
                compare(next[i].gas[j], reference[k].gas[j], 1.e-14 * rho);
            }
        }
    });

    if (domain.device()) return;

    // Only rank zero has a negative gray trial. The other ranks must also
    // reject it and be ready for a shorter step using the same input.
    {
        auto g = fo_ccz4::minkowski();
        if (domain.rank() == 0) g[fo_ccz4::K] = -6;
        ThermalPairs const mix(.5, 9. / 8);
        std::vector<Cell> const cells(size, {g, mix.fromPrimitive(g, {1, {}, .125}, 0)});
        std::vector<double> gray(4 * size), trial(4 * size), zero(size), qNext(size);
        for (std::size_t i = 0; i < size; ++i) gray[4 * i] = 1;
        PairCurrent const model(mix, zero, qNext);
        Vec const spacing{8, 8, 8};
        rejected = false;
        try {
            domain.advanceCoupled(tr, spacing, 1, cells, gray, next, trial, model);
        } catch (std::exception const &) {
            rejected = true;
        }
        domain.checked([&] {
            if (!rejected) throw std::runtime_error("Missing collective gray pair rejection");
        });
        domain.advanceCoupled(tr, spacing, .25, cells, gray, next, trial, model);
        domain.checked([&] {
            for (std::size_t i = 0; i < size; ++i)
                compare(trial[4 * i], domain.rank() == 0 ? .5 : 1., 1.e-14);
        });
    }

    // One extra conserved field crosses each material face, including
    // the ragged partition seam. Reject a bad extent before exchanging traces.
    ThermalPairs const eos(mu, gamma);
    std::vector<double> q(total), local(size), trial(size);
    domain.checked([&] {
        for (std::size_t i = 0; i < total; ++i) {
            auto &cell = all[i];
            double const z = .01 * (1 + i);
            Vec const v = frame.toCoord({.08 + .01 * i, -.05, .12});
            cell.gas = eos.fromPrimitive(cell.geometry,
                {rho, v, rho * (gamma - 1) * heat * (1 + z)}, z);
            q[i] = cell.gas[valencia::mass] * z;
        }
        for (std::size_t i = 0; i < size; ++i) {
            current[i] = all[index(domain, i)];
            local[i] = q[index(domain, i)];
        }
    });
    rejected = false;
    try {
        auto const bad = std::span(local).subspan(domain.rank() == 0 ? 1 : 0);
        advanceSpectral(domain, tr, dx, dt, current, u, next, out, solver, scratch,
            PairCurrent{eos, bad, trial});
    } catch (std::exception const &) {
        rejected = true;
    }
    domain.checked([&] {
        if (!rejected) throw std::runtime_error("Missing collective pair layout rejection");
    });
    for (bool fixed : {true, false}) {
        advanceSpectral(domain, tr, dx, dt, current, u, next, out, solver, scratch,
            PairCurrent{eos, local, trial}, fixed);
        domain.checked([&] {
            std::vector<Cell> reference(total);
            std::vector<double> result(global.size()), expected(total);
            advanceSpectral(tr, shape, dx, dt, all, global, reference, result, solver, scratch,
                PairCurrent{eos, q, expected}, fixed);
            for (std::size_t i = 0; i < size; ++i) {
                auto const k = index(domain, i);
                compare(trial[i], expected[k], 2.e-13 * rho);
                for (std::size_t j = 0; j < width; ++j) {
                    compare(out[width * i + j], result[width * k + j], 2.e-10 * bb);
                }
                for (int j = 0; j < 5; ++j) {
                    compare(next[i].gas[j], reference[k].gas[j], 2.e-14 * rho);
                }
                for (std::size_t j = 0; j < next[i].geometry.size(); ++j) {
                    compare(next[i].geometry[j], reference[k].geometry[j], 1.e-13);
                }
            }
        });
    }
}

} // namespace grrad
