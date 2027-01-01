#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <filesystem>
#include <numbers>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <H5Cpp.h>
#include <gtest/gtest.h>
#include <silo.h>
#include <unistd.h>

#include "amr_hydro.hpp"
#include "amr_io.hpp"
#include "hydro_problems.hpp"
#include "species.hpp"
#include "species_donor_cases.hpp"

namespace {

using Mesh = amr::Hydro;
using Grid = HyperSubgrid<double, 1, 8, 1, Rk1Stage1<double>, EulerStateHLLC>;

auto flow(double velocity) {
    return [=](auto const&) {
        return EulerStateHLLC<double, 1>({velocity, 1, 1.5 + .5 * velocity * velocity, 1});
    };
}

TEST(Species, SplitFluxReadsOnlyRequiredDonors) {
    using Modes = std::array<double, 3>;
    for (Modes const &mass : {Modes{1.}, Modes{-1.}, Modes{-0.}, Modes{0., 1.}}) {
        auto const f = dgSynthesize<double, 1, 3, kSolverQuadrature, Degree::total>(mass);
        std::array<std::array<int, 2>, 2> calls{};
        auto const mean = [](int s, bool left) { return (s == int(left)) ? .25 : .75; };
        auto const trace = [&](int s, bool left) {
            ++calls[s][left];
            return Modes{mean(s, left)};
        };
        std::array<Modes, 2> result{};
        species::splitFlux<1, 3, Degree::total>(2, mass, trace, mean,
            [&](int s, Modes const &flux) { result[s] = flux; });
        for (int s = 0; s < 2; ++s) {
            // Both normalization passes reuse the same upwind direction per node.
            EXPECT_EQ(calls[s][0], mass[0] > 0 ? 0 : 2);
            EXPECT_EQ(calls[s][1], mass[0] > 0 || mass[1] != 0 ? 2 : 0);
            auto expected = f;
            for (size_t j = 0; j < f.size(); ++j)
                expected[j] *= mean(s, f[j] > 0);
            auto const modal = dgAnalyze<double, 1, 3, kSolverQuadrature, Degree::total>(expected);
            for (size_t m = 0; m < modal.size(); ++m)
                EXPECT_DOUBLE_EQ(result[s][m], modal[m]);
        }
    }
}

TEST(Species, ThirteenComponentFaceMatchesUncachedProjection) {
    using Modes = std::array<double, 6>;
    for (auto const &mass : {Modes{1.}, Modes{-1.}, Modes{0., 1., -0.5}}) {
        int calls = 0;
        auto const mean = [](int s, bool left) {
            return s == 13 ? 0. : (left ? 1. + s : 13. - s) / 91.;
        };
        auto const trace = [&](int s, bool left) {
            ++calls;
            double const x = mean(s, left);
            return Modes{x, x * (s == 2 ? 1.25 : 0.1), -0.125 * x};
        };
        auto project = [&](int n) {
            std::array<Modes, 14> result{};
            species::splitFlux<2, 3, Degree::total>(n, mass, trace, mean,
                [&](int s, Modes const &mode) { result[s] = mode; });
            return result;
        };
        auto const cached = project(13);
        EXPECT_EQ(calls, mass[0] ? 13 : 26);
        // An extra identically absent species selects the general path.
        EXPECT_EQ(cached, project(14));
    }
}

TEST(Species, ReactiveScratchMatchesFullRkAndRestoresForRetry) {
    using Scratch = species::Block::Scratch;
    using RK = Rk3Stage3<double>;
    constexpr int cells = 7;
    species::Field saved;
    saved.resize(13, cells, 10);
    std::ranges::fill(saved.density, 1. / 13);
    for (size_t i = 0; i < saved.higher.size(); ++i)
        saved.higher[i] = (int(i % 19) - 9) / 137.;
    for (auto plan : {Scratch::leaf, Scratch::parent}) {
        species::Block full, compact;
        for (int cycle = 0; cycle < 3; ++cycle) {
            for (auto *b : {&full, &compact}) {
                b->count = 13;
                b->begin(3, 0, cells, b == &full ? Scratch::full : plan);
                if (cycle)
                    EXPECT_EQ(b->higher.size(), saved.higher.size());
                static_cast<species::Field &>(*b) = saved;
            }
            for (int sub = 0; sub < 4; ++sub) {
                for (int stage = 0; stage < 3; ++stage) {
                    for (auto *b : {&full, &compact}) {
                        b->prepare<3, 3, Degree::total, RK>(stage);
                        auto &k = b->increments[stage];
                        ASSERT_EQ(k.higher.size(), saved.higher.size());
                        for (auto *v : {&k.density, &k.higher})
                            for (size_t i = 0; i < v->size(); ++i) {
                                EXPECT_EQ((*v)[i], 0.);
                                (*v)[i] = (int(i % 7) - 3) * (stage + sub + 1) / 4321.;
                            }
                    }
                    EXPECT_EQ(compact.trial.density, full.trial.density);
                    EXPECT_EQ(compact.trial.higher, full.trial.higher);
                    EXPECT_EQ(compact.initial().higher, full.initial().higher);
                    EXPECT_EQ(compact.density, saved.density);
                    if (sub)
                        EXPECT_EQ(compact.higher.capacity(), 0u);
                    if (plan == Scratch::leaf) {
                        auto const &unused = compact.increments[stage == 2 ? 1 : 2];
                        EXPECT_EQ(unused.higher.capacity() + unused.density.capacity(), 0u);
                    } else {
                        EXPECT_EQ(compact.increments[0].higher, full.increments[0].higher);
                        EXPECT_EQ(compact.increments[1].higher, full.increments[1].higher);
                    }
                }
                for (auto *b : {&full, &compact}) {
                    // The limiter may change the stage polynomial independently.
                    b->trial.higher[0] = 0.;
                    b->combine(3, RK::b);
                }
                EXPECT_EQ(compact.trial.density, full.trial.density);
                EXPECT_EQ(compact.trial.higher, full.trial.higher);
            }
            if (!cycle)
                continue; // Reject after transport, before committing either field.
            for (auto *b : {&full, &compact}) {
                b->limited = true;
                std::array<double, cells> rho;
                rho.fill(1.);
                species::advect(13, [&](auto visit) { visit(*b, rho); }, [](auto) {});
            }
            EXPECT_EQ(compact.density, full.density);
            EXPECT_EQ(compact.higher, full.higher);
            EXPECT_EQ(compact.previous.higher.capacity(), 0u);
        }
    }
}

TEST(Species, AbortedFineStageCanRestartOnAnotherSchedule) {
    using Scratch = species::Block::Scratch;
    using RK = Rk3Stage3<double>;
    species::Block b;
    b.resize(13, 2, 10);
    std::ranges::fill(b.higher, .25);
    species::Field const saved = b;
    for (auto plan : {Scratch::full, Scratch::leaf, Scratch::parent, Scratch::leaf}) {
        for (int last = 0; last < 3; ++last) {
            b.begin(3, 0, 2, plan);
            ASSERT_EQ(b.higher.size(), saved.higher.size());
            static_cast<species::Field &>(b) = saved;
            for (int k = 0; k < 3; ++k)
                b.prepare<3, 3, Degree::total, RK>(k);
            b.combine(3, RK::b);
            b.trial.higher.front() += .5;
            for (int k = 0; k <= last; ++k) {
                b.prepare<3, 3, Degree::total, RK>(k);
                EXPECT_EQ(b.trial.higher.front(), .75);
            }
            // Reject the second substep before the endpoint combination.
        }
    }
    b.begin(3, 0, 2);
    EXPECT_EQ(b.higher.size(), saved.higher.size());
}

// Isolate the compact time update on all 130 coefficients. Relax toward
// a uniform mixture with constant total density and known exact solution.
TEST(Species, ReactiveScratchHasThirdOrderTimeConvergence) {
    using RK = Rk3Stage3<double>;
    using Scratch = species::Block::Scratch;
    auto const integrate = [](Scratch plan, int n) {
        species::Block b;
        b.resize(13, 1, 10);
        std::ranges::fill(b.density, 1. / 24);
        b.density[0] = .5;
        for (int s = 0; s < 13; ++s)
            for (int m = 0; m < 9; ++m)
                b.higher[s * 9 + m] = (s - 6) * (m + 1) * 1.e-5;
        b.begin(3, 0, 1, plan);
        for (int t = 0; t < n; ++t) {
            for (int k = 0; k < 3; ++k) {
                b.prepare<3, 3, Degree::total, RK>(k);
                for (int s = 0; s < 13; ++s) {
                    auto q = b.trial.load<double, 10>(s, 0);
                    q[0] -= 1. / 13;
                    for (auto &v : q)
                        v /= -n;
                    b.increments[k].store(s, 0, q);
                }
            }
            b.combine(3, RK::b);
        }
        return std::move(b.trial);
    };
    double previous = 0;
    for (int n : {8, 16, 32}) {
        auto const x = integrate(Scratch::leaf, n);
        auto const reference = integrate(Scratch::full, n);
        EXPECT_EQ(x.density, reference.density);
        EXPECT_EQ(x.higher, reference.higher);
        double const error = std::abs(x.density.front() - (1 + 5.5 * std::exp(-1.)) / 13);
        std::printf("species RK3 compact temporal error(%d) = %.12g\n", n, error);
        if (previous)
            EXPECT_GT(std::log2(previous / error), 2.9);
        previous = error;
    }
}

TEST(Species, RuntimeCountAndMixtureValidation) {
    Grid grid;
    grid.initialize(flow(0.25));
    EXPECT_TRUE(grid.species().empty());
    EXPECT_THROW(grid.initializeSpecies(-1), std::length_error);
    EXPECT_THROW(
        grid.initializeSpecies(2, [](auto, auto f) { f[0] = 0.2; }), std::invalid_argument);
    EXPECT_THROW(grid.initializeSpecies(2,
                     [](auto, auto f) {
                         f[0] = 1.1;
                         f[1] = -0.1;
                     }),
        std::invalid_argument);
    for (int count : {1, 3, 257, 0}) {
        grid.initializeSpecies(count);
        ASSERT_EQ(grid.species().size(), size_t(count * 8));
        grid.advanceHydro<false>(0, .01);
        for (int s = 0; s < count; ++s) {
            double mass = 0;
            for (double rho : grid.species().subspan(s * 8, 8)) {
                EXPECT_GE(rho, 0.);
                mass += rho;
            }
            EXPECT_NEAR(mass / 8, 1. / count, 1.e-15);
        }
    }
}

TEST(Species, MixtureUsesFluidOrigin) {
    Grid grid;
    grid.initialize(flow(0.), {-4});
    grid.initializeSpecies(2, [](auto x, auto fractions) { fractions[x[0] < 0 ? 0 : 1] = 1; });
    for (int i = 0; i < 8; ++i) {
        EXPECT_DOUBLE_EQ(grid.species()[i], i < 4 ? 1. : 0.);
        EXPECT_DOUBLE_EQ(grid.species()[8 + i], i < 4 ? 0. : 1.);
    }
}

TEST(Species, SignedFluxThroughPeriodicSeam) {
    for (double v : {-0.5, 0.5}) {
        Grid grid;
        grid.initialize(flow(v));
        grid.initializeSpecies(
            3, [](auto x, auto fractions) { fractions[x[0] < .125 ? 0 : 1] = 1; });
        double const dt = grid.advanceHydro<false>(0, .02);
        for (int i = 0; i < 8; ++i) {
            double const transferred = 8 * std::abs(v) * dt;
            double const expected = i == 0 ? 1 - transferred :
                i == (v > 0 ? 1 : 7)       ? transferred :
                                             0;
            EXPECT_NEAR(grid.species()[i], expected, 3.e-15);
            EXPECT_NEAR(grid.species()[8 + i], 1 - expected, 3.e-15);
            EXPECT_EQ(grid.species()[16 + i], 0.);
        }
    }
}

template <typename Integrator, int width>
double smoothMixtureError() {
    using Line = HyperSubgrid<double, 1, width, 3, Integrator, EulerStateHLLC>;
    constexpr double velocity = 1., end = .125, k = 2 * std::numbers::pi;
    Line grid;
    grid.initialize(flow(velocity));
    grid.initializeSpecies(2, [](auto x, auto f) {
        f[0] = .5 + .25 * std::sin(k * x[0]);
        f[1] = 1 - f[0];
    });
    // As in the smooth hydro tests, bypass the shock limiter.
    double time = 0;
    while (time < end) {
        double const dt = grid.template advanceHydro<false>(time, end);
        time = Line::stepEndTime(time, dt, end);
    }
    // Average the translated wave analytically over each cell.
    double const half = k / (2 * width);
    double const amplitude = .25 * std::sin(half) / half;
    auto const modes = grid.speciesModes();
    EXPECT_EQ(modes.size(), 4u * width);
    double error = 0;
    for (int i = 0; i < width; ++i) {
        double const exact = .5 + amplitude * std::sin(k * ((i + .5) / width - velocity * end));
        error += std::abs(grid.species()[i] - exact);
        EXPECT_NEAR(grid.species()[i] + grid.species()[width + i], 1., 3.e-14);
    }
    for (size_t i = 0; i < modes.size() / 2; ++i) {
        EXPECT_NEAR(modes[i] + modes[modes.size() / 2 + i], 0., 3.e-14);
    }
    return error / width;
}

template <typename Integrator>
void checkSmoothMixture(char const* method) {
    double const coarse = smoothMixtureError<Integrator, 16>();
    double const medium = smoothMixtureError<Integrator, 32>();
    double const fine = smoothMixtureError<Integrator, 64>();
    ASSERT_GT(coarse, 0.);
    ASSERT_GT(medium, 0.);
    ASSERT_GT(fine, 0.);
    double const rate1 = std::log2(coarse / medium);
    double const rate2 = std::log2(medium / fine);
    std::printf("species DG3 %s L1(16,32,64) = %.12g %.12g %.12g, rates = %.4f %.4f\n", method,
        coarse, medium, fine, rate1, rate2);
    EXPECT_GT(rate1, 2.5);
    EXPECT_GT(rate2, 2.7);
}

TEST(Species, ThreeDimensionalVolumeTransport) {
    using Cube = HyperSubgrid<double, 3, 8, 3, Rk3Stage3<double>, EulerStateHLLC>;
    constexpr int count = 13, cells = 8 * 8 * 8;
    constexpr double k = 2 * std::numbers::pi;
    constexpr std::array velocity{.25, -.125, .0625};
    Cube grid;
    grid.initialize([&](auto const &) {
        return EulerStateHLLC<double, 3>({velocity[0], velocity[1], velocity[2], 1., 2., 1.});
    });
    // Six complementary pairs probe all three volume derivatives. The
    // remaining constant fraction must stay uniform throughout the step.
    grid.initializeSpecies(count, [](auto const &x, auto f) {
        for (int s = 0; s < count - 1; s += 2) {
            double const wave = .25 * std::sin(k * x[(s / 2) % 3]);
            f[s] = (1 + wave) / count;
            f[s + 1] = (1 - wave) / count;
        }
        f[count - 1] = 1. / count;
    });
    double time = 0.;
    for (int step = 0; step < 10; ++step)
        time += grid.advanceHydro<false>(time, time + .001);
    ASSERT_NEAR(time, .01, 1.e-15);
    // The first cell spans [0, 1/8] on each axis.
    double const amplitude = .25 * std::sin(k / 16) / (k / 16);
    for (int d = 0; d < 3; ++d) {
        double const mean = (1 + amplitude * std::sin(k * (1. / 16 - velocity[d] * time))) / count;
        EXPECT_NEAR(grid.species()[2 * d * cells], mean, 1.e-5);
    }
    std::array<double, count> mass{};
    for (int i = 0; i < cells; ++i) {
        std::array<double, 10> total{};
        for (int s = 0; s < count; ++s) {
            std::array<double, 10> q{};
            q[0] = grid.species()[s * cells + i];
            mass[s] += q[0] / cells;
            for (int m = 1; m < 10; ++m)
                q[m] = grid.speciesModes()[(9 * s + m - 1) * cells + i];
            for (int m = 0; m < 10; ++m)
                total[m] += q[m];
            auto const nodes = dgSynthesize<double, 3, 3, kSolverQuadrature, Degree::total>(q);
            ASSERT_GE(*std::min_element(nodes.begin(), nodes.end()), 0.);
        }
        EXPECT_NEAR(grid.species()[(count - 1) * cells + i], 1. / count, 1.e-14);
        for (int m = 0; m < 10; ++m)
            EXPECT_NEAR(total[m], grid.state()[3][m][i], 2.e-13);
    }
    for (double const value : mass)
        EXPECT_NEAR(value, 1. / count, 2.e-13);
}


TEST(Species, SmoothPeriodicMixtureConvergesAtThirdOrder) {
    checkSmoothMixture<Rk3Stage3<double>>("RK3");
    checkSmoothMixture<Ader>("ADER");
}

// Check the complete polynomial on both levels, including both periodic
// coarse-fine seams. This also exercises tangential face variation.
template <typename Model>
double subcycledError(int n) {
    Model mesh(n, 1);
    mesh.reset({{0, {{0, 0}, {n / 2, n}}}, {1, {{n, 0}, {2 * n, 2 * n}}}});
    mesh.initialize([](auto const&) { return problems::hydroState(1., .75, .25, 1.); });
    auto const wave = [](double phase) { return .5 + .2 * std::sin(2 * std::numbers::pi * phase); };
    mesh.initializeSpecies(2, [&](auto x, auto f) {
        f[0] = wave(x[0] + x[1]);
        f[1] = 1. - f[0];
    });
    constexpr double end = .03125;
    for (double t = 0; t < end;)
        t += mesh.advance(t, end, amr::TimeStepping::subcycle);
    double error = 0.;
    for (size_t p = 0; p < mesh.size(); ++p) {
        auto const& [level, box] = mesh.region(p);
        double const h = 1. / (n << level);
        auto const modes = mesh.speciesModes(p);
        forEach(box, [&](amr::Point cell) {
            size_t const i = box.flatten(cell);
            std::array<double, kModeSize<2, Model::order>> q;
            q[0] = mesh.species(p)[i];
            for (size_t m = 1; m < q.size(); ++m)
                q[m] = modes[(m - 1) * box.volume() + i];
            auto const nodes = dgSynthesize<double, 2, Model::order, kSolverQuadrature>(q);
            for (size_t j = 0; j < nodes.size(); ++j) {
                auto const xi = getQuadraturePoint<double, 2, Model::order, kSolverQuadrature>(j);
                double const phase = h * (cell[0] + cell[1] + 1. + .5 * (xi[0] + xi[1])) - end;
                error += h * h * std::abs(nodes[j] - wave(phase)) / nodes.size();
            }
        });
    }
    return error;
}

template <typename Model>
void checkSubcycling(char const* method) {
    double const coarse = subcycledError<Model>(8);
    double const medium = subcycledError<Model>(16);
    double const fine = subcycledError<Model>(32);
    double const rate1 = std::log2(coarse / medium);
    double const rate2 = std::log2(medium / fine);
    std::printf(
        "species DG3 %s subcycled nodal error(8,16,32) = %.12g %.12g %.12g, rates = %.4f %.4f\n",
        method, coarse, medium, fine, rate1, rate2);
    EXPECT_GT(rate1, 2.5);
    EXPECT_GT(rate2, 2.7);
}

TEST(Species, SmoothSubcycledMixtureConvergesAtThirdOrder) {
    checkSubcycling<Mesh>("RK3");
    checkSubcycling<amr::AderHydro>("ADER");
}

TEST(Species, UniformOutputAndReplay) {
    auto const base = (std::filesystem::path(testing::TempDir()) /
        ("octoII_species_uniform_" + std::to_string(getpid())))
                          .string();
    auto const file = base + ".chk.h5";
    auto const snapshot = base + ".1.silo";
    Grid grid;
    grid.initialize(flow(.2));
    grid.initializeSpecies(7);
    double const dt = grid.advanceHydro<false>(0, .01);
    grid.writeCheckpoint(file, 1, dt);
    grid.output(base, 1, dt);
    auto* db = DBOpen(snapshot.c_str(), DB_HDF5, DB_READ);
    ASSERT_NE(db, nullptr);
    for (int s = 0; s < 7; ++s) {
        auto const name = "rho_species_" + std::to_string(s);
        auto* v = DBGetQuadvar(db, name.c_str());
        ASSERT_NE(v, nullptr);
        ASSERT_EQ(v->nels, 8);
        auto const* values = static_cast<double const*>(v->vals[0]);
        for (int i = 0; i < 8; ++i) {
            EXPECT_EQ(values[i], grid.species()[s * 8 + i]);
        }
        DBFreeQuadvar(v);
    }
    DBClose(db);
    Grid replay;
    EXPECT_THROW(replay.readCheckpoint(file, 1.), std::runtime_error);
    EXPECT_THROW(replay.readCheckpoint(file, 1., 6), std::runtime_error);
    EXPECT_TRUE(replay.species().empty());
    replay.readCheckpoint(file, 1., 7);
    EXPECT_TRUE(std::ranges::equal(grid.species(), replay.species()));
    EXPECT_EQ(grid.advanceHydro<false>(dt, .02), replay.advanceHydro<false>(dt, .02));
    EXPECT_TRUE(std::ranges::equal(grid.species(), replay.species()));
    replay.initialize(flow(.1));
    EXPECT_TRUE(replay.species().empty());
    std::filesystem::remove(file);
    std::filesystem::remove(snapshot);
    std::filesystem::remove(base + ".visit");
}

TEST(Species, SubnormalFaceBudgets) {
    donor_cases::check([](auto const &blocks, auto const &edges) {
        std::feclearexcept(FE_DIVBYZERO | FE_INVALID);
        species::advect(2, blocks, edges);
        EXPECT_EQ(std::fetestexcept(FE_DIVBYZERO | FE_INVALID), 0);
    });
}

TEST(Species, NoChildVolumeOnUnrefinedMesh) {
    struct Restore {
        int const ratio = globalOptions.amr.ratio;
        ~Restore() { globalOptions.amr.ratio = ratio; }
    } restore;
    globalOptions.amr.ratio = 1291;
    ASSERT_TRUE(amr::fitsHierarchy<3>(4, 0));
    amr::Hydro3D mesh(4, 0);
    mesh.initialize([](auto const &) {
        amr::Hydro3D::State u(0.);
        u.setDensity(1.);
        u.setMomentum({.25, 0., 0.});
        u.setEnergy(1.53125);
        u.setTau(u.entropyTracer(1.5));
        return u;
    });
    mesh.initializeSpecies(2);
    amr::Hydro3D::Kick kick;
    kick.recordMass = true;
    EXPECT_NO_THROW(mesh.advance(0., .001, amr::TimeStepping::synchronized, kick));
    EXPECT_NO_THROW(mesh.visitMassFluxes([](auto, auto, double, double) {}));
}

TEST(Species, NearlyExhaustedAndSubnormalDonors) {
    for (double mass : {1., 0x1p-1025}) {
        species::Block b;
        b.resize(2, 2);
        b.density = {mass, 0., 0., mass};
        b.begin(1);
        double const remaining = mass * 0x1p-20;
        double const outgoing = mass - remaining;
        std::array const rho{remaining, mass + outgoing};
        species::advect(
            2, [&](auto apply) { apply(b, rho); },
            [&](auto visit) { visit(b, 0, outgoing, b, 1, outgoing); });
        EXPECT_DOUBLE_EQ(b.density[0], remaining);
        EXPECT_DOUBLE_EQ(b.density[1], outgoing);
        EXPECT_EQ(b.density[2], 0.);
        EXPECT_DOUBLE_EQ(b.density[3], mass);
    }
}

TEST(Species, OneFaceLimiterConservesBothSpecies) {
    species::Block b;
    b.resize(2, 2);
    b.density = {.1, .9, .9, .1};
    b.begin(1);
    b.start(1, 1, 1);
    // The unlimited flux exports more of species zero than is available.
    auto const t = b.transfer(0, 0);
    t[0] = .18;
    t[1] = .02;
    b.trial.density = {-.08, 1.08, .88, .12};
    std::array const rho{.8, 1.2};
    species::advect(
        2, [&](auto apply) { apply(b, rho); }, [&](auto visit) { visit(b, 0, .2, b, 1, .2, t); });
    EXPECT_GE(b.density[0], 0.);
    EXPECT_LT(b.density[0], 1.e-14);
    for (int i = 0; i < 2; ++i) {
        EXPECT_NEAR(b.density[i] + b.density[2 + i], rho[i], 2.e-15);
        EXPECT_NEAR(b.density[2 * i] + b.density[2 * i + 1], 1., 2.e-15);
    }
}

TEST(Species, RejectedBalanceLeavesAcceptedModesIntact) {
    species::Block b;
    b.resize(2, 2, 2);
    b.density = {.25, .75, .75, .25};
    b.higher = {.02, .01, -.02, -.01};
    auto const original = static_cast<species::Field const&>(b);
    b.begin(1);
    b.start(2, 1, 2);
    b.trial.density = {.3, .7, .7, .3};
    std::array const inconsistent{1., 2.};
    auto const apply = [&](auto visit) { visit(b, inconsistent); };
    EXPECT_THROW(species::advect(2, apply, [](auto) {}), std::runtime_error);
    EXPECT_EQ(b.density, original.density);
    EXPECT_EQ(b.higher, original.higher);
}

TEST(Species, MultipleDonorTraversalsStayPositive) {
    species::Block b;
    b.resize(2, 2);
    b.density = {1, 0, 0, 1};
    b.begin(1);
    std::array const rho{1., 1.};
    species::advect(
        2, [&](auto apply) { apply(b, rho); },
        [&](auto visit) {
            visit(b, 0, 2.5, b, 1, 2.5);
            visit(b, 1, 2.5, b, 0, 2.5);
        });
    for (double q : b.density) {
        EXPECT_GT(q, 0.);
        EXPECT_LT(q, 1.);
    }
    EXPECT_NEAR(b.density[0] + b.density[1], 1., 1.e-15);
    EXPECT_NEAR(b.density[0] + b.density[2], 1., 1.e-15);
}

auto speciesMass(auto const& mesh) {
    std::vector<double> mass(mesh.speciesCount());
    for (size_t p = 0; p < mesh.size(); ++p) {
        auto const& rho = mesh.state(p).getDensity()[0];
        double const h = 1. / (mesh.baseWidth() << mesh.region(p).level);
        double const volume = std::pow(h, mesh.dimensions);
        for (size_t i = 0; i < rho.size(); ++i) {
            double sum = 0;
            for (int s = 0; s < mesh.speciesCount(); ++s) {
                double const q = mesh.species(p)[s * rho.size() + i];
                EXPECT_GE(q, 0.);
                sum += q;
                mass[s] += volume * q;
            }
            EXPECT_NEAR(sum, rho[i], 3.e-14 * rho[i]);
        }
    }
    return mass;
}

auto wave(std::array<double, 2> const& x) {
    double const rho = 1. + .2 * std::sin(2 * std::numbers::pi * (x[0] + x[1]));
    return problems::hydroState(rho, -.4, .3, 1.);
}

Mesh::Layout split() {
    return {{0, {{0, 0}, {4, 8}}}, {1, {{8, 0}, {16, 16}}}};
}

TEST(Species, QuadraticMixtureSurvivesRefinementAndCoarsening) {
    Mesh mesh(8, 1);
    mesh.initialize([](auto const&) { return problems::hydroState(1., 0., 0., 1.); });
    mesh.initializeSpecies(2, [](auto x, auto f) {
        double const z = x[0] + 2 * x[1];
        f[0] = .25 + z * z / 16;
        f[1] = 1 - f[0];
    });
    auto const check = [&] {
        for (size_t p = 0; p < mesh.size(); ++p) {
            auto const& [level, box] = mesh.region(p);
            double const half = .5 / (mesh.baseWidth() << level);
            size_t const n = box.volume();
            auto const modes = mesh.speciesModes(p);
            ASSERT_EQ(modes.size(), 2 * 5 * n);
            forEach(box, [&](amr::Point cell) {
                size_t const i = box.flatten(cell);
                double const z = (cell[0] + 2 * cell[1] + 1.5) * (2 * half);
                double const mean = .25 + (z * z + 5 * half * half / 3) / 16;
                EXPECT_NEAR(mesh.species(p)[i], mean, 3.e-15);
                EXPECT_NEAR(mesh.species(p)[n + i], 1 - mean, 3.e-15);
                // The graded Legendre order is y, x, P2(y), xy, P2(x).
                std::array const exact{
                    z * half / 4, z * half / 8, half * half / 6, half * half / 4, half * half / 24};
                for (size_t m = 0; m < exact.size(); ++m) {
                    EXPECT_NEAR(modes[m * n + i], exact[m], 3.e-15);
                    EXPECT_NEAR(modes[(exact.size() + m) * n + i], -exact[m], 3.e-15);
                }
            });
        }
    };
    check();
    mesh.regrid(split());
    check();
    mesh.regrid({{0, amr::Region<2>(8)}});
    check();
}

template <typename Model>
void checkRemap(amr::TimeStepping stepping) {
    Model mesh(8, 1);
    mesh.initialize(wave);
    mesh.initializeSpecies(5, [](auto x, auto f) {
        f[0] = .125;
        f[1 + 2 * (x[0] < .5) + (x[1] < .5)] = .875;
    });
    auto const initial = speciesMass(mesh);
    auto const check = [&] {
        auto const current = speciesMass(mesh);
        for (int s = 0; s < 5; ++s) {
            EXPECT_NEAR(current[s], initial[s], 3.e-14);
        }
        for (size_t p = 0; p < mesh.size(); ++p) {
            auto const& rho = mesh.state(p).getDensity()[0];
            for (size_t i = 0; i < rho.size(); ++i) {
                EXPECT_NEAR(mesh.species(p)[i], .125 * rho[i], 5.e-15);
            }
        }
    };
    mesh.regrid(split());
    check();
    double time = 0;
    for (int n = 0; n < 4; ++n) {
        time += mesh.advance(time, 1., stepping);
        check();
    }
    // Material from the right half crossed the face at x = 1/2 to the left.
    auto const plane = mesh.species(0).subspan(32, 64);
    EXPECT_GT(*std::max_element(plane.begin(), plane.end()), .001);
    mesh.regrid({{0, amr::Region<2>(8)}});
    check();
}

TEST(Species, PeriodicCoarseFineFluxesAndRemap) {
    for (auto stepping : {amr::TimeStepping::synchronized, amr::TimeStepping::subcycle}) {
        checkRemap<Mesh>(stepping);
        checkRemap<amr::AderHydro>(stepping);
    }
}

TEST(Species, CheckpointRestoresMixtureAndRejectsCorruptionAtomically) {
    auto const file = (std::filesystem::path(testing::TempDir()) /
        ("octoII_species_" + std::to_string(getpid()) + ".h5"))
                          .string();
    Mesh mesh(8, 1);
    mesh.initialize(wave);
    mesh.initializeSpecies(3);
    mesh.regrid(split());
    double const dt = mesh.advance(0., 1.);
    amr::writeCheckpoint(mesh, file, 1, dt);
    Mesh restarted(8, 1);
    EXPECT_THROW(amr::readCheckpoint(restarted, file), std::runtime_error);
    restarted.initializeSpecies(3);
    amr::readCheckpoint(restarted, file, 1.);
    for (size_t p = 0; p < mesh.size(); ++p) {
        EXPECT_TRUE(std::ranges::equal(mesh.species(p), restarted.species(p)));
        EXPECT_TRUE(std::ranges::equal(mesh.speciesModes(p), restarted.speciesModes(p)));
    }
    restarted.initializeSpecies(3, [](auto, auto f) { f[1] = 1.; });
    for (auto const* name : {"species", "species_modes"}) {
        // Perturb one coefficient, then restore it for the next independent check.
        auto const replace = [&](double value) {
            H5::H5File checkpoint(file, H5F_ACC_RDWR);
            auto const data = checkpoint.openDataSet(name);
            auto const space = data.getSpace();
            H5::DataSpace const scalar(H5S_SCALAR);
            hsize_t const first[] = {0, 0, 0};
            space.selectElements(H5S_SELECT_SET, 1, first);
            double prior;
            data.read(&prior, H5::PredType::NATIVE_DOUBLE, scalar, space);
            data.write(&value, H5::PredType::NATIVE_DOUBLE, scalar, space);
            return prior;
        };
        double const prior = replace(2.);
        EXPECT_THROW(amr::readCheckpoint(restarted, file), std::runtime_error) << name;
        EXPECT_EQ(restarted.species(0)[0], 0.);
        EXPECT_EQ(restarted.speciesModes(0)[0], 0.);
        replace(prior);
    }
    // A legacy mixture has neither modal field. Its only known composition
    // is the mean mass fraction, so all gas modes have that same fraction.
    {
        H5::H5File checkpoint(file, H5F_ACC_RDWR);
        checkpoint.unlink("species_modes");
    }
    EXPECT_THROW(amr::readCheckpoint(restarted, file), std::runtime_error);
    {
        H5::H5File checkpoint(file, H5F_ACC_RDWR);
        checkpoint.removeAttr("species_mode_count");
    }
    amr::readCheckpoint(restarted, file, 1.);
    for (size_t p = 0; p < mesh.size(); ++p) {
        auto const& rho = mesh.state(p).getDensity();
        size_t const n = rho[0].size();
        EXPECT_TRUE(std::ranges::equal(mesh.species(p), restarted.species(p)));
        for (int s = 0; s < mesh.speciesCount(); ++s) {
            for (size_t i = 0; i < n; ++i) {
                double const fraction = mesh.species(p)[s * n + i] / rho[0][i];
                for (size_t m = 1; m < rho.size(); ++m) {
                    size_t const k = (s * (rho.size() - 1) + m - 1) * n + i;
                    EXPECT_DOUBLE_EQ(restarted.speciesModes(p)[k], fraction * rho[m][i]);
                }
            }
        }
    }
    std::filesystem::remove(file);
}

}    // namespace
