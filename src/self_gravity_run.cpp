// Second-order finite volumes for the Euler-Poisson benchmarks. The axes
// have the same order as gravity::Solver, with the last index contiguous.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "binary_components.hpp"
#include "binary_rotation.hpp"
#include "euler_state.hpp"
#include "fv_shocks.hpp"
#include "gravity.hpp"
#include "literature_gravity.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "synchronized_binary.hpp"

namespace problems {
namespace {
    using namespace self_gravity;
    namespace components = binary_components;
    using Gas = EulerStateHLLC<double, 3>;
    using Grid = std::vector<Gas>;
    constexpr double gammaGas = Gas::kGamma;

    Gas gas(double rho, double pressure, Vec const& v = {}) {
        double const heat = pressure / (gammaGas - 1);
        return Gas({rho * v[0], rho * v[1], rho * v[2], rho, heat + 0.5 * rho * norm2(v),
            Gas::entropyTracer(heat)});
    }

    // Primitive reconstruction, retaining the independent entropy tracer.
    Gas primitive(Gas const& u) {
        Gas w = u;
        w[4] = u.getPressure();
        for (int d = 0; d < 3; ++d)
            w[d] /= u[3];
        return w;
    }

    Gas conserved(Gas w) {
        double const speed2 = norm2(w.getMomentum());
        w[4] = w[4] / (gammaGas - 1) + 0.5 * w[3] * speed2;
        for (int d = 0; d < 3; ++d)
            w[d] *= w[3];
        return w;
    }

    struct Faces {
        Gas lo, hi;
    };

    Faces reconstruct(Gas const& a, Gas const& b, Gas const& c) {
        Gas lo, hi;
        for (int f = 0; f < Gas::kFields; ++f) {
            double const left = b[f] - a[f], right = c[f] - b[f];
            // Half the monotonized central slope, with a strict positivity
            // margin for scalar data spanning many orders of magnitude.
            double const delta = left * right <= 0 ?
                0 :
                std::copysign(std::min({0.25 * std::abs(left + right), 0.95 * std::abs(left),
                                  0.95 * std::abs(right)}),
                    left);
            lo[f] = b[f] - delta;
            hi[f] = b[f] + delta;
        }
        return {conserved(lo), conserved(hi)};
    }

    Gas reflect(Gas u, int d) {
        u[d] = -u[d];
        return u;
    }

    // Restrict lower and upper open boundaries to outward material flow.
    Gas boundary(Gas const& u, int axis, int side, bool wall) {
        if (wall || side * u[axis] < 0) {
            Gas const mirror = reflect(u, axis);
            Gas const solution = side < 0 ? solveRiemannProblem(mirror, u, axis) :
                                            solveRiemannProblem(u, mirror, axis);
            // Only normal stress crosses an impermeable plane.
            Gas stress;
            stress[axis] = solution[axis];
            return stress;
        }
        return u.flux(axis);
    }

    Gas wave(Vec const& x, double h, double time, bool slab, bool unstable) {
        // Cell averages, including the kinetic contribution to energy.
        using Rule = dg_detail::Rule<3, Quadrature::gaussLegendre>;
        Gas sum;
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
                for (int c = 0; c < 3; ++c) {
                    auto const w = periodicGas({x[0] + 0.5 * h * double(Rule::nodes[a]),
                                                   x[1] + 0.5 * h * double(Rule::nodes[b]),
                                                   x[2] + 0.5 * h * double(Rule::nodes[c])},
                        time, slab, unstable);
                    auto const u = gas(w.rho, w.pressure, w.velocity);
                    double const weight =
                        double(Rule::weights[a] * Rule::weights[b] * Rule::weights[c]) / 8;
                    for (int f = 0; f < Gas::kFields; ++f)
                        sum[f] += weight * u[f];
                }
        return sum;
    }

    // Average the cusp before the first gravity solve. Even Gauss nodes
    // avoid evaluating 1/r at a singular point. The Cartesian origin is
    // the common corner of eight cells.
    double cusp(Vec const& x, double h) {
        using Rule = dg_detail::Rule<8, Quadrature::gaussLegendre>;
        double sum = 0;
        for (int i = 0; i < 8; ++i)
            for (int j = 0; j < 8; ++j)
                for (int k = 0; k < 8; ++k) {
                    double const r2 = norm2({x[0] + 0.5 * h * double(Rule::nodes[i]),
                        x[1] + 0.5 * h * double(Rule::nodes[j]),
                        x[2] + 0.5 * h * double(Rule::nodes[k])});
                    if (r2 < 1)
                        sum += double(Rule::weights[i] * Rule::weights[j] * Rule::weights[k]) /
                            (16 * pi * std::sqrt(r2));
                }
        return sum;
    }

    struct Budget {
        double mass = 0, energy = 0, angular = 0, work = 0, torque = 0, repair = 0;
        double frameWork = 0;
    };

    struct Evolution {
        Run const& run;
        bool slab, unstable, periodic, evrard, binary;
        Mesh3 mesh;
        gravity::Solver solver;
        Binary frame;
        double h, dv;
        Grid u, half, next;
        FVShocks shocks;
        std::vector<Faces> faces;
        std::vector<Vec> transport;
        std::vector<double> phi, donorFraction;
        components::Partition partition;
        Budget budget;
        struct Loss {
            std::size_t p;
            double mass;
        };
        std::vector<Loss> escaping;

        explicit Evolution(Run const& r)
          : run(r)
          , slab(r.name == "gravitating_slab")
          , unstable(r.name == "jeans_unstable")
          , periodic(slab || unstable || r.name == "jeans_stable")
          , evrard(r.name == "evrard")
          , binary(r.name == "synchronized_binary")
          , mesh{r.width, (slab ? 6 * pi : (periodic ? 3 : (binary ? 2.5 : 4))) / r.width}
          , solver(mesh.n, mesh.n * mesh.h,
                {.boundary = periodic ? gravity::Boundary::periodic : gravity::Boundary::james,
                    .gravitationalConstant =
                        slab ? 1 / (4 * pi) : (periodic ? pi * (unstable ? 2.25 : 0.25) : 1),
                    .method = getOptions().gravity.solver})
          , h(mesh.h)
          , dv(h * h * h)
          , u(mesh.size())
          , half(u.size())
          , next(u.size())
          , faces(mesh.n)
          , transport(u.size())
          , phi(u.size()) {
            if (binary) {
                frame = equilibrium(mesh, solver, phi);
                for (std::size_t p = 0; p < u.size(); ++p) {
                    double const rho = std::max(phi[p], 1.e-6);
                    u[p] = gas(rho, std::max(1.e-8, frame.entropy * std::pow(rho, gammaGas)));
                }
            } else if (periodic) {
                mesh.each([&](std::size_t p, int i, int j, int k) {
                    u[p] = wave(mesh.point(i, j, k), h, 0, slab, unstable);
                });
            } else {
                double mass = 0;
                mesh.each([&](std::size_t p, int i, int j, int k) {
                    auto const x = mesh.point(i, j, k);
                    double const f = fraction(x, h, 1, 1);
                    phi[p] = evrard && f > 0 ? cusp(x, h) : 3 * f / (4 * pi);
                    mass += dv * phi[p];
                    u[p][3] = (evrard ? 1.e-4 : 1.e-5) * (1 - f);
                });
                for (std::size_t p = 0; p < u.size(); ++p) {
                    double const rho = u[p][3] + phi[p] / mass;
                    u[p] = gas(rho, rho * (gammaGas - 1) * (evrard ? 0.05 : 1.e-4));
                }
            }
            field(u);
        }

        void field(Grid const& data) {
            auto rho = solver.scalarSource();
            for (std::size_t p = 0; p < data.size(); ++p)
                rho[p] = data[p][3];
            solver.solve(rho);
        }

        // Sweep one line. Each numerical flux updates both neighbors.
        void line(Grid const& stage, Grid& dest, std::size_t base, std::size_t stride, int axis,
            double dt, bool finish) {
            int const n = mesh.n;
            auto const at = [&](int i) { return base + i * stride; };
            Gas a = primitive(stage[at(periodic ? n - 1 : 0)]);
            Gas b = primitive(stage[base]);
            for (int i = 0; i < n; ++i) {
                Gas const c = primitive(stage[at(i + 1 == n ? (periodic ? 0 : i) : i + 1)]);
                faces[i] = reconstruct(a, b, c);
                a = b;
                b = c;
            }
            double const weight = dt / h;
            for (int i = 0; i < n - !periodic; ++i) {
                int const j = (i + 1 == n ? 0 : i + 1);
                auto const l = at(i), r = at(j);
                auto const flux = solveRiemannProblem(faces[i].hi, faces[j].lo, axis, shocks.face(l, r, axis));
                transport[l][axis] = weight * flux[3];
                // Hanawa's split Coriolis term. Half from the average
                // mass flux at adjacent faces, half from cell momentum.
                if (binary && axis < 2) {
                    double const turn = (axis ? 0.5 : -0.5) * frame.omega * dt * flux[3];
                    dest[l][1 - axis] += turn;
                    dest[r][1 - axis] += turn;
                }
                for (int f = 0; f < Gas::kFields; ++f) {
                    dest[l][f] -= weight * flux[f];
                    dest[r][f] += weight * flux[f];
                }
            }
            if (!periodic) {
                for (int side : {-1, 1}) {
                    auto const p = at(side < 0 ? 0 : n - 1);
                    Gas const f = boundary(stage[p], axis, side, evrard);
                    for (int j = 0; j < Gas::kFields; ++j)
                        dest[p][j] -= side * weight * f[j];
                    if (binary && axis < 2)
                        dest[p][1 - axis] += (axis ? 0.5 : -0.5) * frame.omega * dt * f[3];
                    if (finish) {
                        double const out = side * weight * dv;
                        budget.mass += out * f[3];
                        budget.energy += out * f[4];
                        escaping.push_back({p, out * f[3]});
                        if (binary) {
                            Vec x = mesh.point(p / (n * n), p / n % n, p % n);
                            x[0] -= frame.axis;
                            x[axis] += 0.5 * side * h;
                            budget.angular += out *
                                (x[0] * f[1] - x[1] * f[0] +
                                    frame.omega * (x[0] * x[0] + x[1] * x[1]) * f[3]);
                        }
                    }
                }
            }
        }

        // Explicit midpoint. For the final update use the endpoint-averaged
        // potential drop on each face and the very same mass flux that
        // updated density. Its work cancels the change in 1/2 <rho,Phi>.
        void update(Grid const& stage, Grid& dest, double dt, double drag, bool finish) {
            dest = u;
            int const n = mesh.n;
            shocks.reset(stage.size());
            std::size_t stride = 1;
            for (int axis = 2; axis >= 0; --axis) {
                shocks.scan(0, stage.size(), axis, n, stride, periodic,
                    [&](std::size_t i) -> Gas const & { return stage[i]; });
                stride *= n;
            }
            escaping.clear();
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j) {
                    line(stage, dest, n * i + j, n * n, 0, dt, finish);
                    line(stage, dest, n * n * i + j, n, 1, dt, finish);
                    line(stage, dest, n * (n * i + j), 1, 2, dt, finish);
                }

            double const omega = frame.omega;
            mesh.each([&](std::size_t p, int i, int j, int k) {
                Vec x = mesh.point(i, j, k);
                if (!finish)
                    phi[p] = solver.potential(i, j, k) + frame.centrifugal(x);
                auto const& v = stage[p];
                auto& w = dest[p];
                Vec const g = solver.acceleration(i, j, k);
                for (int d = 0; d < 3; ++d)
                    w[d] += dt * v[3] * g[d];
                if (binary) {
                    x[0] -= frame.axis;
                    double const radius2 = x[0] * x[0] + x[1] * x[1];
                    double const l = x[0] * v[1] - x[1] * v[0] + omega * radius2 * v[3];
                    double const torque = drag * l;
                    w[0] += dt * (omega * (omega * x[0] * v[3] + v[1]) - x[1] * torque / radius2);
                    w[1] += dt * (omega * (omega * x[1] * v[3] - v[0]) + x[0] * torque / radius2);
                    double const work = torque * (l / (v[3] * radius2) - omega);
                    w[4] += dt * work;
                    if (finish) {
                        budget.work += dt * dv * work;
                        budget.torque += dt * dv * torque;
                    }
                }
                if (!(w[3] > 0))
                    throw std::domain_error("Nonpositive Euler-Poisson density");
            });
            field(dest);
            if (finish) {
                mesh.each([&](std::size_t p, int i, int j, int k) {
                    phi[p] = 0.5 *
                        (phi[p] + solver.potential(i, j, k) +
                            frame.centrifugal(mesh.point(i, j, k)));
                });
                for (auto const& item : escaping)
                    budget.energy += item.mass * phi[item.p];
            }
            mesh.each([&](std::size_t p, int i, int j, int k) {
                int const indices[] = {i, j, k};
                int const strides[] = {n * n, n, 1};
                for (int d = 0; d < 3; ++d) {
                    bool const wrap = indices[d] == n - 1;
                    if (!periodic && wrap)
                        continue;
                    auto const q = wrap ? p - strides[d] * (n - 1) : p + strides[d];
                    double const work = 0.5 * transport[p][d] * (phi[p] - phi[q]);
                    dest[p][4] += work;
                    dest[q][4] += work;
                }
            });
            for (auto& w : dest) {
                // Self-gravitating cold gas can have unresolved gas energy
                // differences even with a positive entropy tracer. Record any
                // energy put back by the dual-energy fallback independently.
                double const residual = w.energyResidual(1 / w[3]);
                if (residual <= 0 && w[5] > 0) {
                    double const repair = std::pow(w[5], gammaGas) - residual;
                    w[4] += repair;
                    if (finish)
                        budget.repair += dv * repair;
                }
                w[5] = w.synchronizedTau(w[4]);
                if (!(w.sanityCheck() && std::isfinite(w[4])))
                    throw std::domain_error("Invalid Euler-Poisson gas state");
            }
        }

        Vec inertialMomentum(Gas const &cell, Vec const &x, double m) const {
            return {dv * cell[0] - frame.omega * m * x[1],
                dv * cell[1] + frame.omega * m * x[0], dv * cell[2]};
        }

        struct Integrated {
            double mass = 0, kinetic = 0, thermal = 0, binding = 0, rotation = 0;
            double speed = 0;
            Vec momentum{};
            double shockRadius = 0;
            double peak = 0, center = 0, separation = 0, orbital = 0;
            double omega = 0, outsideMass = 0, outsideAngular = 0, gridAngular = 0;
            void addGas(Gas const &cell, double dv, bool advancing) {
                double const k = 0.5 * dv * norm2(cell.getMomentum()) / cell[3];
                kinetic += k;
                thermal += dv * cell[4] - k;
                for (int d = 0; d < 3; ++d)
                    momentum[d] += dv * cell[d];
                if (advancing) {
                    double const normal =
                        std::max({std::abs(cell[0]), std::abs(cell[1]), std::abs(cell[2])});
                    speed = std::max(speed,
                        normal / cell[3] + std::sqrt(gammaGas * cell.getPressure() / cell[3]));
                }
            }
            double angular() const {
                return gridAngular;
            }
            std::array<double, 2> starMass{}, spin{};
            double total() const {
                return kinetic + thermal + binding + rotation;
            }
        };

        Integrated measureGrid(bool advancing) {
            Integrated total;
            components::Pair seed{};
            Vec barycenter{};
            std::vector<double> radialMass(evrard ? mesh.n / 2 : 0);
            std::vector<double> radialMomentum(radialMass.size());
            mesh.each([&](std::size_t p, int i, int j, int k) {
                auto const& cell = u[p];
                auto x = mesh.point(i, j, k);
                double const m = dv * cell[3];
                total.mass += m;
                total.binding += 0.5 * m * solver.potential(i, j, k);
                total.peak = std::max(total.peak, cell[3]);
                double const radius2 = norm2(x);
                if (radius2 < h * h)
                    total.center += cell[3] / 8;
                if (evrard) {
                    double const r = std::sqrt(radius2);
                    int const b = int(r / h);
                    if (b < mesh.n / 2) {
                        radialMass[b] += m;
                        for (int d = 0; d < 3; ++d)
                            radialMomentum[b] += dv * cell[d] * x[d] / r;
                    }
                }
                if (!binary) {
                    total.addGas(cell, dv, advancing);
                    return;
                }
                x[0] -= frame.axis;
                Vec const momentum = inertialMomentum(cell, x, m);
                total.gridAngular += components::crossZ(x, momentum);
                for (int d = 0; d < 2; ++d)
                    barycenter[d] += m * x[d];
                auto const owner = components::majority(donorFraction[p]);
                if (owner != components::Component::neither)
                    seed[owner == components::Component::donor].add(m, x, momentum);
            });
            if (binary) {
                for (int d = 0; d < 2; ++d)
                    barycenter[d] /= total.mass;
                auto const result = components::identify(seed, barycenter, [&](auto visit) {
                    mesh.each([&](std::size_t p, int i, int j, int k) {
                        Vec x = mesh.point(i, j, k);
                        x[0] -= frame.axis;
                        double const m = dv * u[p][3];
                        visit(x, solver.acceleration(i, j, k), m, inertialMomentum(u[p], x, m));
                    });
                });
                if (!result) {
                    // A disrupted or coincident pair has no binary diagnostics.
                    partition = {};
                    total.outsideMass = total.mass;
                    total.outsideAngular = total.gridAngular;
                    return total;
                }
                partition = result->partition;
                total.separation = result->orbit.separation;
                total.omega = result->orbit.omega;
                total.outsideMass = result->outsideMass;
                total.outsideAngular = result->outsideAngular;
                for (int s = 0; s < 2; ++s) {
                    auto const &star = result->stars[s];
                    double const orbit = components::crossZ(result->orbit.center[s], star.momentum);
                    total.starMass[s] = star.mass;
                    total.orbital += orbit;
                    total.spin[s] = result->angular[s] - orbit;
                }
            }
            // Track the steepest compressive jump in shell-averaged radial
            // velocity. Pre-bounce this is only a compression marker.
            double jump = 0;
            for (std::size_t i = 1; i < radialMass.size(); ++i) {
                double const dv =
                    radialMomentum[i - 1] / radialMass[i - 1] - radialMomentum[i] / radialMass[i];
                if (dv > jump) {
                    jump = dv;
                    total.shockRadius = i * h;
                }
            }
            return total;
        }

        // The stellar velocities and angular momentum must be measured
        // before we change the frame. Fuse that change and the remaining
        // integrals with the CFL sweep. All retries use the same frame.
        Integrated measureAndTrack(double time, double end) {
            Integrated total = measureGrid(time < end);
            if (!binary)
                return total;

            FrameChange const change(frame.omega, total.separation,
                time == 0 ? frame.omega : total.omega);
            frame.omega = change.omega;
            budget.frameWork += change.work(total.gridAngular);
            mesh.each([&](std::size_t p, int i, int j, int k) {
                auto const x = mesh.point(i, j, k);
                auto &cell = u[p];
                if (change.delta != 0)
                    change.apply(cell, x[0] - frame.axis, x[1]);
                total.rotation += dv * cell[3] * frame.centrifugal(x);
                total.addGas(cell, dv, time < end);
            });
            return total;
        }

        double step(double speed) const {
            // In particular, a cloud initially at rest can fall through
            // many zones in one acoustic step (Bryan et al. Eq. 91).
            if (!periodic && !binary) {
                double acceleration = 0;
                mesh.each([&](std::size_t, int i, int j, int k) {
                    acceleration = std::max(acceleration, norm2(solver.acceleration(i, j, k)));
                });
                speed = std::max(speed, std::sqrt(h * std::sqrt(acceleration)));
            }
            return 0.24 * h / speed;
        }

        void evolve(double target, bool driven, bool control) {
            double const period = frame.period(), end = period * target;
            if (binary) {
                // Both control and driven runs start from the original SCF state.
                donorFraction.resize(mesh.size());
                mesh.each([&](std::size_t p, int i, int, int) {
                    donorFraction[p] = mesh.point(i, 0, 0)[0] > frame.l1;
                });
            }
            budget = {};
            Integrated const start = measureAndTrack(0, end);
            if (binary && !start.separation)
                throw std::runtime_error("Could not identify both initial stars");
            std::ofstream history;
            if (run.output && !control) {
                history.exceptions(std::ios::badbit | std::ios::failbit);
                history.open(std::string(run.name) + "_history.csv");
                history << "time,mass,kinetic,thermal,binding,centrifugal,mass_out,energy_out,"
                           "energy_repair,energy_defect,energy_drift,px,py,pz,rho_max,rho_center";
                if (evrard)
                    history << ",compression_radius";
                if (binary)
                    history << ",separation,accretor_mass,donor_mass,spin_a,spin_d,J_out,dJ_drive,"
                               "work_drive,J_orb,J_total,J_defect,omega_orb,outside_mass,J_outside"
                               ",omega_frame,work_frame";
                history << '\n' << std::setprecision(17);
            }
            int steps = 0;
            double energyDrift = 0, maxEnergy = 0, maxDensity = 0, peakTime = 0, time = 0;
            Integrated current;
            while (true) {
                current = steps ? measureAndTrack(time, end) : start;
                energyDrift = current.total() - start.total() + budget.energy - budget.work -
                    budget.frameWork;
                double const defect = energyDrift - budget.repair;
                maxEnergy = std::max(maxEnergy, std::abs(defect));
                if (current.center > maxDensity) {
                    maxDensity = current.center;
                    peakTime = time;
                }
                if (history.is_open()) {
                    history << time / period << ',' << current.mass << ',' << current.kinetic << ','
                            << current.thermal << ',' << current.binding << ',' << current.rotation
                            << ',' << budget.mass << ',' << budget.energy << ',' << budget.repair
                            << ',' << defect << ',' << energyDrift;
                    for (double v : current.momentum)
                        history << ',' << v;
                    history << ',' << current.peak << ',' << current.center;
                    if (evrard)
                        history << ',' << current.shockRadius;
                    if (binary)
                        history << ',' << current.separation << ',' << current.starMass[0] << ','
                                << current.starMass[1] << ',' << current.spin[0] << ','
                                << current.spin[1] << ',' << budget.angular << ',' << budget.torque
                                << ',' << budget.work << ',' << current.orbital << ','
                                << current.angular() << ','
                                << current.angular() + budget.angular - start.angular() -
                                budget.torque
                                << ',' << current.omega << ',' << current.outsideMass << ','
                                << current.outsideAngular << ',' << frame.omega << ','
                                << budget.frameWork;
                    history << '\n';
                }
                if (time >= end)
                    break;
                bool const drive = driven && time < 2.7 * period;
                double const stop = drive ? std::min(end, 2.7 * period) : end;
                double dt = std::min(step(current.speed), stop - time);
                double const drag = drive ? -0.01 / period : 0.;
                Budget const saved = budget;
                for (int retry = 0;; ++retry) {
                    if (!(time + dt > time))
                        throw std::runtime_error("Euler-Poisson time step stalled");
                    try {
                        update(u, half, 0.5 * dt, drag, false);
                        update(half, next, dt, drag, true);
                        break;
                    } catch (std::domain_error const&) {
                        if (retry >= 12)
                            throw;
                        budget = saved;
                        field(u);
                        dt *= 0.5;
                    }
                }
                if (binary) {
                    // The averaged potential is dead after the energy update.
                    components::advectOrigin(mesh, transport, donorFraction, phi,
                        [&](std::size_t p, double left) {
                            return left ? std::lerp(next[p][3], u[p][3], left) : next[p][3];
                        });
                }
                u.swap(next);
                time += dt;
                ++steps;
            }
            if (history.is_open())
                history.close();
            double const scale =
                start.kinetic + start.thermal + std::abs(start.binding) + std::abs(start.rotation);
            double const massError = std::abs(current.mass + budget.mass - start.mass) / start.mass;
            std::printf("steps=%d mass=%.12g mass_out=%.9g mass_residual=%.9g energy_residual=%.9g "
                        "energy_repair=%.9g energy_drift=%.9g rho_center=%.9g",
                steps, current.mass, budget.mass, massError, maxEnergy / scale,
                budget.repair / scale,
                energyDrift / scale, current.center);
            if (!(massError < 1.e-8 && maxEnergy < 1.e-6 * scale))
                throw std::runtime_error("Euler-Poisson mass or energy budget failed");
            if (periodic) {
                Vec drift;
                for (int d = 0; d < 3; ++d)
                    drift[d] = current.momentum[d] - start.momentum[d];
                std::printf(" momentum_drift=%.9g", std::sqrt(norm2(drift)));
            } else if (binary) {
                std::printf(
                    " preflight=%d separation=%.9g spin_a=%.9g spin_d=%.9g "
                    "donor_loss=%.9g J_out=%.9g dJ_drive=%.9g J_orb=%.9g J_relative_defect=%.9g "
                    "omega_orb=%.9g outside_mass=%.9g J_outside=%.9g "
                    "omega_frame=%.9g work_frame=%.9g",
                    control, current.separation, current.spin[0], current.spin[1],
                    start.starMass[1] - current.starMass[1], budget.angular, budget.torque,
                    current.orbital,
                    (current.angular() + budget.angular - start.angular() - budget.torque) /
                        start.angular(), current.omega, current.outsideMass, current.outsideAngular,
                    frame.omega, budget.frameWork);
                if (control &&
                    !(std::abs(current.separation / start.separation - 1) < 0.05 &&
                        std::abs(current.starMass[1] / start.starMass[1] - 1) < 0.05))
                    throw std::runtime_error("Binary failed the unforced equilibrium control");
            } else if (evrard) {
                std::printf(" peak_central_density=%.9g peak_time=%.9g compression_radius=%.9g",
                    maxDensity, peakTime, current.shockRadius);
            } else {
                double const reference = freeFallDensity(time);
                std::printf(" freefall_density=%.9g density_relative_error=%.9g", reference,
                    std::abs(current.center / reference - 1));
            }
            std::puts("");
        }

        void profile() const {
            std::ofstream csv;
            if (run.output) {
                csv.exceptions(std::ios::badbit | std::ios::failbit);
                csv.open(std::string(run.name) + ".csv");
                csv << "x,y,z,rho,vx,vy,vz,p,E,phi";
                if (binary)
                    csv << ",component";
                if (periodic)
                    csv << ",rho_ref,mx_ref,my_ref,mz_ref,E_ref";
                csv << '\n' << std::setprecision(17);
            }
            double error = 0, densityError = 0, transverse = 0;
            double cosine = 0, sine = 0, refCos = 0, refSin = 0;
            mesh.each([&](std::size_t p, int i, int j, int k) {
                Vec const x = mesh.point(i, j, k);
                auto const& a = u[p];
                if (run.output) {
                    csv << x[0] << ',' << x[1] << ',' << x[2] << ',' << a[3];
                    for (int d = 0; d < 3; ++d)
                        csv << ',' << a[d] / a[3];
                    csv << ',' << a.getPressure() << ',' << a[4] << ','
                        << solver.potential(i, j, k);
                    if (binary) {
                        Vec relative = x;
                        relative[0] -= frame.axis;
                        csv << ',' << int(partition(relative, solver.acceleration(i, j, k)));
                    }
                }
                if (periodic) {
                    Gas const ref = wave(x, h, run.finalTime, slab, unstable);
                    densityError += std::abs(a[3] - ref[3]);
                    for (int f = 0; f < 5; ++f)
                        error += std::abs(a[f] - ref[f]);
                    if (slab) {
                        transverse += std::hypot(a[0] / a[3] - 0.8, a[1] / a[3] - 0.6, a[2] / a[3]);
                    } else {
                        double const axial = std::fma(2., x[2], std::fma(2., x[1], x[0]));
                        double const phase = 2 * pi * axial / 3;
                        double const c = std::cos(phase), s = std::sin(phase);
                        cosine += (a[3] - 1) * c;
                        sine += (a[3] - 1) * s;
                        refCos += (ref[3] - 1) * c;
                        refSin += (ref[3] - 1) * s;
                    }
                    if (run.output)
                        csv << ',' << ref[3] << ',' << ref[0] << ',' << ref[1] << ',' << ref[2]
                            << ',' << ref[4];
                }
                if (run.output)
                    csv << '\n';
            });
            if (run.output)
                csv.close();
            if (!periodic)
                return;
            std::printf(
                "density_l1=%.9g conserved_l1=%.9g", densityError / u.size(), error / u.size());
            if (slab) {
                std::printf(" velocity_l1=%.9g\n", transverse / u.size());
            } else {
                double const speed = pi * std::sqrt(unstable ? 5. : 3.);
                double const phase =
                    std::atan2(cosine, sine) - (unstable ? 0 : speed * run.finalTime);
                double const ratio = std::hypot(cosine, sine) / std::hypot(refCos, refSin);
                std::printf(
                    " phase_error=%.9g amplitude_ratio=%.9g", std::remainder(phase, 2 * pi), ratio);
                if (unstable && run.finalTime > 0)
                    std::printf(" growth_rate=%.9g growth_exact=%.9g",
                        speed + std::log(ratio) / run.finalTime, speed);
                std::puts("");
            }
        }
    };

    struct Shell {
        double volume = 0, mass = 0, momentum = 0, entropy = 0;
        void accumulate(double v, double speed, Gas const& u) {
            volume += v;
            mass += v * u[3];
            momentum += v * u[3] * speed;
            entropy += v * u[3] * (u.getPressure() / std::pow(u[3], gammaGas));
        }
        Vec average() const {
            return {mass / volume, momentum / mass, entropy / mass};
        }
    };

    using Profile = std::vector<Shell>;

    // Independent radial gravity from Gauss's law. Integrate GM(r)/r²
    // exactly over each shell for a piecewise constant density.
    Profile radialReference(int n, int bins, double target) {
        double const dr = 2. / n;
        Grid u(n), half(n), next(n);
        std::vector<Faces> faces(n);
        for (int i = 0; i < n; ++i) {
            double const a = i * dr, b = a + dr;
            double const rho = a >= 1 ? 1.e-4 : 3 * (b + a) / (4 * pi * (a * a + a * b + b * b));
            u[i] = gas(rho, (gammaGas - 1) * rho * 0.05);
        }
        auto const advance = [&](Grid const& stage, Grid& dest, double dt) {
            Gas a = primitive(reflect(stage.front(), 0));
            Gas b = primitive(stage.front());
            for (int i = 0; i < n; ++i) {
                Gas const c = primitive(i + 1 < n ? stage[i + 1] : reflect(stage[i], 0));
                faces[i] = reconstruct(a, b, c);
                a = b;
                b = c;
            }
            Gas flux;
            double enclosed = 0;
            for (int i = 0; i < n; ++i) {
                double const l = i * dr, r = l + dr, ll = l * l, rr = r * r;
                double const volume = dr * (ll + l * r + rr) / 3;
                auto const& w = stage[i];
                double const g =
                    -(dr * enclosed +
                        4 * pi * w[3] / 3 * (0.25 * (rr * rr - ll * ll) - dr * ll * l)) /
                    volume;
                enclosed += 4 * pi * volume * w[3];
                Gas const left = flux;
                flux = solveRiemannProblem(
                    faces[i].hi, i + 1 < n ? faces[i + 1].lo : reflect(faces[i].hi, 0), 0);
                auto& v = dest[i];
                for (int f = 0; f < Gas::kFields; ++f)
                    v[f] = u[i][f] + dt * (ll * left[f] - rr * flux[f]) / volume;
                v[0] += dt * ((rr - ll) * w.getPressure() / volume + g * w[3]);
                v[4] += dt * g * w[0];
                v[5] = v.synchronizedTau(v[4]);
                if (!v.sanityCheck())
                    throw std::runtime_error("Invalid spherical reference state");
            }
        };
        for (double time = 0; time < target;) {
            double speed = 0;
            for (auto const& w : u)
                speed = std::max(
                    speed, std::abs(w[0]) / w[3] + std::sqrt(gammaGas * w.getPressure() / w[3]));
            double const dt = std::min(target - time, 0.22 * dr / speed);
            if (!(time + dt > time))
                throw std::runtime_error("Evrard reference step stalled");
            advance(u, half, dt / 2);
            advance(half, next, dt);
            u.swap(next);
            time += dt;
        }

        Profile profile(bins);
        for (int i = 0; i < n; ++i) {
            double const a = i * dr, b = a + dr;
            profile[i * bins / n].accumulate(
                dr * (a * a + a * b + b * b) / 3, u[i][0] / u[i][3], u[i]);
        }
        return profile;
    }

    void compareEvrard(Evolution const& sim) {
        int const bins = sim.mesh.n / 2;
        Profile measured(bins);
        sim.mesh.each([&](std::size_t p, int i, int j, int k) {
            Vec const x = sim.mesh.point(i, j, k);
            double const r = std::sqrt(norm2(x));
            int const b = int(r / sim.h);
            if (b >= bins)
                return;
            auto const& u = sim.u[p];
            double const v = (x[0] * u[0] + x[1] * u[1] + x[2] * u[2]) / (r * u[3]);
            measured[b].accumulate(sim.dv, v, u);
        });
        int const n = std::max(512, 2 * bins);
        auto const coarse = radialReference(n, bins, sim.run.finalTime);
        auto const fine = radialReference(2 * n, bins, sim.run.finalTime);
        std::ofstream csv;
        if (sim.run.output) {
            csv.exceptions(std::ios::badbit | std::ios::failbit);
            csv.open("evrard_radial.csv");
            csv << "r,rho,v_r,entropy,rho_ref,v_r_ref,entropy_ref,rho_coarse,v_r_coarse,entropy_"
                   "coarse\n"
                << std::setprecision(17);
        }
        Vec error{}, sensitivity{};
        for (int i = 0; i < bins; ++i) {
            Vec const a = measured[i].average(), b = fine[i].average(), c = coarse[i].average();
            for (int d = 0; d < 3; ++d) {
                error[d] += std::abs(a[d] - b[d]) / bins;
                sensitivity[d] += std::abs(b[d] - c[d]) / bins;
            }
            if (sim.run.output) {
                csv << (i + 0.5) * sim.h;
                for (auto const& state : {a, b, c})
                    for (double value : state)
                        csv << ',' << value;
                csv << '\n';
            }
        }
        if (sim.run.output)
            csv.close();
        std::printf("radial_rho_l1=%.9g radial_velocity_l1=%.9g radial_entropy_l1=%.9g "
                    "reference_cells=%d reference_rho_delta=%.9g reference_velocity_delta=%.9g "
                    "reference_entropy_delta=%.9g\n",
            error[0], error[1], error[2], 2 * n, sensitivity[0], sensitivity[1], sensitivity[2]);
    }
}    // namespace

void runSelfGravity(Run const& run) {
    auto const& opts = getOptions();
    bool const binary = run.name == "synchronized_binary";
    bool const driven = binary && opts.run.mode == "driven";
    if (!(opts.run.mode.empty() || driven || (binary && opts.run.mode == "control")))
        throw std::invalid_argument("Only synchronized_binary supports control or driven mode");
    if (run.order != 2 || (binary && run.width < 32))
        throw std::invalid_argument("Euler-Poisson requires order 2 and binaries need width >= 32");
    if (run.name == "cloud_freefall" && run.finalTime >= self_gravity::fallTime)
        throw std::invalid_argument("Stop the cold collapse before the free-fall singularity");
#ifndef OCTOII_JAMES
    if (opts.gravity.solver == gravity::Method::multigrid &&
        (binary || run.name == "evrard" || run.name == "cloud_freefall"))
        throw std::invalid_argument("Isolated Euler-Poisson requires OCTOII_JAMES=ON");
#endif
    if (opts.gravity.solver != gravity::Method::multigrid)
        std::printf("gravity_solver=%s\n", gravity::methodName(opts.gravity.solver));
    Evolution simulation(run);
    if (driven) {
        auto const initial = simulation.u;
        double const initialOmega = simulation.frame.omega;
        simulation.evolve(0.01, false, true);
        simulation.frame.omega = initialOmega;
        simulation.u = initial;
        simulation.field(initial);
    }
    simulation.evolve(run.finalTime, driven, false);
    simulation.profile();
    if (simulation.evrard)
        compareEvrard(simulation);
}

}    // namespace problems
