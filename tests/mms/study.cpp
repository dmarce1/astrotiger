#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#ifdef ASTROTIGER_NUCLEAR
#include "burn.hpp"
#endif
#include "gravity.hpp"
#include "physics.hpp"
#include "spectral.hpp"
#include "study.hpp"

namespace manufactured {
namespace {

    struct Rows {
        std::size_t stride;
        std::vector<double> data;

        Rows(int n, std::size_t fields)
          : stride(fields)
          , data(n * fields) {}
        Out operator[](int i) {
            return Out(data).subspan(i * stride, stride);
        }
        In operator[](int i) const {
            return In(data).subspan(i * stride, stride);
        }
    };

    // The periodic profile moves at speed 1/2. Heun stages with dt = dx/4
    // therefore coincide with samples of a common, finer Fourier grid.
    struct Reference {
        int count;
        Rows solution, forcing;
        std::vector<double> potential, acceleration;

        Reference(Physics const& model, int finest)
          : count(8 * finest)
          , solution(count, model.fields)
          , forcing(count, model.fields) {
            if (model.poisson) {
                constexpr double k = 2 * std::numbers::pi;
                double const amplitude =
                    -4 * std::numbers::pi * gravitationalConstant * densityAmplitude / (k * k);
                potential.resize(count);
                for (int i = 0; i < count; ++i) {
                    potential[i] = amplitude * std::cos(k * i / count);
                }
                acceleration = potential;
                differentiate(acceleration, count);
                for (double& g : acceleration)
                    g = -g;
            }
            if (model.fields == 0)
                return;
            Rows sources(count, model.fields);
            for (int i = 0; i < count; ++i) {
                model.exact(double(i) / count, model.poisson ? acceleration[i] : 0, solution[i],
                    forcing[i], sources[i]);
            }
            // Q = d/dphase(F - speed*U) - S. Never use the mesh operator to
            // compute Q, or it could cancel its own truncation error exactly.
            for (std::size_t j = 0; j < forcing.data.size(); ++j) {
                forcing.data[j] -= 0.5 * solution.data[j];
            }
            differentiate(forcing.data, count);
            for (std::size_t j = 0; j < forcing.data.size(); ++j) {
                forcing.data[j] -= sources.data[j];
            }
        }
        int index(int n, int cell, int stage) const {
            return ((8 * cell + 4 - stage + 8 * n) % (8 * n)) * (count / (8 * n));
        }
    };

    struct Error {
        double l1{}, l2{}, linf{}, ref1{}, ref2{}, refInf{};
        void add(double value, double exact) {
            double const delta = std::abs(value - exact);
            if (!std::isfinite(delta))
                throw std::runtime_error("Nonfinite MMS solution");
            l1 += delta;
            l2 += delta * delta;
            linf = std::max(linf, delta);
            ref1 += std::abs(exact);
            ref2 += exact * exact;
            refInf = std::max(refInf, std::abs(exact));
        }
        void normalize() {
            if (!(std::isfinite(ref2) && ref2 > 0 && std::isfinite(l2))) {
                throw std::runtime_error("Invalid MMS norm");
            }
            l1 /= ref1;
            l2 = std::sqrt(l2 / ref2);
            linf /= refInf;
        }
    };

    struct Mesh {
        Physics const& model;
        Reference const& ref;
        int n;
        Rows u, predictor, rhs, gradient;
        std::vector<double> left, right;
        std::unique_ptr<gravity::Solver> gravity;

        Mesh(Physics const& model, Reference const& ref, int width)
          : model(model)
          , ref(ref)
          , n(width)
          , u(n, model.fields)
          , predictor(n, model.fields)
          , rhs(n, model.fields)
          , gradient(n, model.fields)
          , left(model.fields)
          , right(model.fields) {
            for (int i = 0; i < n; ++i) {
                std::ranges::copy(ref.solution[ref.index(n, i, 0)], u[i].begin());
            }
            if (model.poisson) {
                gravity::Options options;
                options.boundary = gravity::Boundary::periodic;
                options.gravitationalConstant = gravitationalConstant;
                options.tolerance = 1.e-11;
                gravity = std::make_unique<gravity::Solver>(n, 1.0, options);
            }
        }

        void poisson(Rows const& state, int stage) {
            // The exact planar density is constant in y,z. Use the actual 3-D
            // solver, writing the extruded source into its own scratch space.
            auto source = gravity->scalarSource();
            for (int i = 0; i < n; ++i) {
                double const phase = double(ref.index(n, i, stage)) / ref.count;
                double const rho = model.density(state[i], phase);
                std::fill_n(source.data() + i * n * n, n * n, rho);
            }
            gravity->solve(source);
        }

        void evaluate(Rows const& state, int stage) {
            if (gravity && model.gas)
                poisson(state, stage);
            std::ranges::fill(rhs.data, 0.);
            for (int i = 0; i < n; ++i) {
                int const k = ref.index(n, i, stage);
                auto const prev = state[i == 0 ? n - 1 : i - 1],
                           next = state[i + 1 == n ? 0 : i + 1];
                auto slope = gradient[i];
                for (std::size_t f = 0; f < model.fields; ++f) {
                    slope[f] = 0.5 * n * (next[f] - prev[f]);
                }
                double const g = gravity && model.gas ? gravity->acceleration(i, 0, 0)[0] : 0;
                model.volume(state[i], slope, double(k) / ref.count, g, rhs[i]);
                for (std::size_t f = 0; f < model.fields; ++f) {
                    rhs[i][f] += ref.forcing[k][f];
                }
            }
            if (!(model.gas || model.light || model.metric))
                return;
            double const halfWidth = 0.5 / n;
            for (int i = 0; i < n; ++i) {
                int const j = i + 1 == n ? 0 : i + 1;
                for (std::size_t f = 0; f < model.fields; ++f) {
                    left[f] = std::fma(halfWidth, gradient[i][f], state[i][f]);
                    right[f] = std::fma(-halfWidth, gradient[j][f], state[j][f]);
                }
                model.face(left, right, n, rhs[i], rhs[j]);
            }
        }

        std::vector<Error> run(std::vector<Block> const& blocks) {
            int const steps = n / 2;
            double const dt = 0.25 / n;
            if (model.fields) {
                for (int s = 0; s < steps; ++s) {
                    evaluate(u, s);
                    for (std::size_t j = 0; j < u.data.size(); ++j) {
                        predictor.data[j] = std::fma(dt, rhs.data[j], u.data[j]);
                    }
                    evaluate(predictor, s + 1);
                    for (std::size_t j = 0; j < u.data.size(); ++j) {
                        u.data[j] = 0.5 * std::fma(dt, rhs.data[j], u.data[j] + predictor.data[j]);
                    }
                    if (model.metric) {
                        for (int i = 0; i < n; ++i)
                            projectGr(model.metric(u[i]));
                    }
                }
            }
            if (gravity)
                poisson(u, steps);
            std::vector<Error> errors(blocks.size() + (gravity ? 2 : 0));
            for (int i = 0; i < n; ++i) {
                int const k = ref.index(n, i, steps);
                for (std::size_t b = 0; b < blocks.size(); ++b) {
                    auto const block = blocks[b];
                    for (std::size_t f = block.start; f < block.start + block.size; ++f) {
                        errors[b].add(u[i][f], ref.solution[k][f]);
                    }
                }
                if (gravity) {
                    for (int j = 0; j < n; ++j) {
                        for (int z = 0; z < n; ++z) {
                            errors[blocks.size()].add(
                                gravity->potential(i, j, z), ref.potential[k]);
                            auto const g = gravity->acceleration(i, j, z);
                            for (int d = 0; d < 3; ++d) {
                                errors.back().add(g[d], d == 0 ? ref.acceleration[k] : 0.);
                            }
                        }
                    }
                }
            }
            for (auto& error : errors)
                error.normalize();
            return errors;
        }
    };

    bool refine(std::string const& selection, int first, int last, bool check) {
        Physics const model(selection);
        auto const blocks = model.blocks();
        Reference const ref(model, last);
        std::vector<Error> previous;
        bool ok = true;
        for (int n = first; n <= last; n *= 2) {
            auto errors = Mesh(model, ref, n).run(blocks);
            for (std::size_t b = 0; b < errors.size(); ++b) {
                auto const label = b < blocks.size() ?
                    blocks[b].name :
                    (b == blocks.size() ? "potential" : "acceleration");
                auto const& e = errors[b];
                std::printf("%s,%s,%d,%.12e,%.12e,%.12e,", selection.c_str(), label.data(), n, e.l1,
                    e.l2, e.linf);
                if (!previous.empty()) {
                    double const rate = std::log2(previous[b].l2 / e.l2);
                    std::printf("%.6f", rate);
                    if (check && !(std::isfinite(rate) && rate >= 1.5)) {
                        std::fprintf(stderr, "%s %s width %d: L2 rate %.6g below 1.5\n",
                            selection.c_str(), label.data(), n, rate);
                        ok = false;
                    }
                }
                std::puts("");
            }
            std::fflush(stdout);
            previous = std::move(errors);
        }
        return ok;
    }

}    // namespace

void study(std::string const& physics, int first, int last, bool check) {
    if (first < 8 || first > last || last > 1024 || !std::has_single_bit(unsigned(first)) ||
        !std::has_single_bit(unsigned(last)) || (check && first == last)) {
        throw std::invalid_argument(
            "Use ascending powers of two from 8 to 1024, at least two for --check");
    }
    std::vector<std::string> cases;
    if (physics == "single" || physics == "all") {
        cases = {"hydro", "gravity", "gr", "radiation", "mhd"};
#ifdef ASTROTIGER_NUCLEAR
        cases.emplace_back("nuclear");
#endif
    }
    if (physics == "coupled" || physics == "all") {
        cases.insert(cases.end(),
            {"hydro+gravity", "hydro+gr", "hydro+radiation", "mhd+gravity", "mhd+gr",
                "hydro+gravity+radiation"});
#ifdef ASTROTIGER_NUCLEAR
        cases.insert(cases.end(), {"hydro+nuclear", "hydro+gr+nuclear", "hydro+gravity+nuclear"});
#endif
    }
    if (physics == "matrix") {
        // MHD already evolves the gas. Count each distinct fluid model once.
        constexpr std::array names{
            "hydro", "mhd", "gravity", "gr", "radiation",
#ifdef ASTROTIGER_NUCLEAR
            "nuclear",
#endif
        };
        for (int count = 1; count < int(names.size()); ++count) {
            for (unsigned mask = 1; mask < (1u << names.size()); ++mask) {
                if ((mask & 3u) == 3u || std::popcount(mask) != count)
                    continue;
                std::string name;
                for (std::size_t b = 0; b < names.size(); ++b) {
                    if (mask & (1u << b)) {
                        if (!name.empty())
                            name += '+';
                        name += names[b];
                    }
                }
                cases.push_back(std::move(name));
            }
        }
    }
    if (cases.empty())
        cases.push_back(physics);
    bool nuclear = false;
    for (auto const& name : cases) {
        Physics const model(name);
        nuclear |= bool(model.fuel);
    }
    checkDerivative();
#ifdef ASTROTIGER_NUCLEAR
    if (nuclear)
        checkReaction();
#endif
    std::puts("physics,block,width,rel_l1,rel_l2,rel_linf,order_l2");
    bool ok = true;
    for (auto const& name : cases)
        ok &= refine(name, first, last, check);
    if (!ok)
        throw std::runtime_error("MMS convergence check failed");
}

}    // namespace manufactured
