#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <H5Cpp.h>
#include <helmholtz/eos.hpp>

#include "physical_constants.hpp"
#include "amr_gravity.hpp"
#include "amr_io.hpp"
#include "detonation_amr.hpp"
#include "dwd.hpp"
#include "dwd_distributed.hpp"
#include "dwd_orbit.hpp"
#include "dwd_profiles.hpp"
#include "nuclear_hydro.hpp"
#include "supernova_hydro.hpp"
#include "white_dwarf.hpp"

namespace dwd {
namespace {
    namespace fs = std::filesystem;
    using Mesh = OrbitMesh;
    using Field = amr::PeriodicGravity<Mesh>;
    constexpr double solar = PhysicalConstants::solarMass<double>(), density = 1.e6, speed = 1.e8, floorDensity = 1.e-5;
    static_assert(nuclear::name == "aprox13" && nuclear::count == 13);

    struct Evolution {
        Orbit orbit{};
        int cycle = 0;
        double time = 0, heat = 0, initialMass = 0, initialEnergy = 0, initialJ = 0;
        double escapedMass = 0, escapedEnergy = 0, escapedJ = 0, atmosphere = 0;
    };

    double massUnit() {
        double const length = supernova::hydroUnits().length();
        return density * length * length * length;
    }

    void configure(Settings const &s, double end) {
        if (s.preset != "Double_Det" || s.directory.empty() ||
            (s.restart && (s.equilibriumOnly || !s.primary.empty() || !s.secondary.empty())) ||
            !std::isfinite(end) || end <= 0 || !(s.dt > 0 && s.dt <= 1) ||
            s.steps < 0 || s.checkpoint < 1 || s.regrid < 1 ||
            !(s.length >= 6.e9 && s.length <= 1.e12 && s.separation > 2.5e9 && s.separation < .5 * s.length) ||
            s.levels < 1 || !amr::fitsRefinement(s.width, s.levels) || s.width < 8 || s.width > 1024 || !std::has_single_bit(unsigned(s.width)) ||
            (!s.regression && s.width < 64) || (s.regression && (s.levels != 1 || s.width >= 64)))
            throw std::invalid_argument("Invalid Double_Det configuration");
        if (!(s.driveKmS >= 0 && s.driveKmS <= 100) ||
            (!s.comparison && (s.driveKmS != 100 || !s.burning || s.rotationLimiter)) ||
            (s.testL1Cutoff != 1.e4 && !(s.comparison && s.regression && s.driveKmS > 0 &&
                s.testL1Cutoff > 0 && s.testL1Cutoff < 1.e4)))
            throw std::invalid_argument("Invalid Double_Det comparison controls");
        if (s.comparison) {
            auto const *mode = std::getenv("OCTOII_CUDA");
            if (amr::distributed::sites() != 1 ||
                (mode && *mode && std::string_view(mode) != "0" && std::string_view(mode) != "auto"))
                throw std::invalid_argument("Double_Det comparison requires one HPX locality and OCTOII_CUDA=0");
        }
        configureHydro(s.length, s.levels, s.regrid);
    }

    // Restricted CI meshes retain the integrated mass, momentum, species
    // and mass-weighted temperature. Re-evaluate the cold curve after
    // restriction. Averaging degenerate energy would generate fictitious heat.
    void restrictStar(Mesh &mesh, white_dwarf::Data const &star) {
        mesh.allocateSpecies(nuclear::count);
        helmholtz::Eos const eos;
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            auto const &[level, box] = mesh.region(p);
            int const r = star.model.width / (mesh.baseWidth() * amr::refinementPower(level));
            double const weight = 1. / (r * r * r);
            auto &u = mesh.state(p);
            auto &species = mesh.speciesField(p);
            for (auto &f : u)
                for (auto &mode : f)
                    std::ranges::fill(mode, 0.);
            forEach(box, [&](auto const &j) {
                auto const i = box.flatten(j);
                nuclear::Fractions x{};
                double t = 0;
                for (int a = 0; a < r; ++a)
                    for (int b = 0; b < r; ++b)
                        for (int c = 0; c < r; ++c) {
                            auto const cell = star.cell(j[0] * r + a, j[1] * r + b, j[2] * r + c);
                            for (int f = 0; f < 4; ++f)
                                u[f][0][i] += weight * cell.conserved[f];
                            t += weight * cell.conserved[3] * cell.material.temperature;
                            for (std::size_t k = 0; k < x.size(); ++k)
                                x[k] += weight * cell.material.partial[k];
                        }
                double const rho = u[3][0][i];
                auto const plasma = getOptions().hydro.composition.plasma(x, 0);
                auto const state = eos.evaluate({t / rho, rho * density, plasma.abar, plasma.zbar});
                double e = rho * state.total.energy.value / (speed * speed);
                for (int d = 0; d < 3; ++d)
                    e += .5 * u[d][0][i] * u[d][0][i] / rho;
                u[4][0][i] = e;
                for (std::size_t k = 0; k < x.size(); ++k)
                    species.density[k * species.cells + i] = x[k];
            });
        }
    }

    struct Slots {
        std::size_t he, c, o, ni;
        static std::size_t slot(unsigned z) {
            auto const &ids = nuclear::isotopes();
            auto const i = std::ranges::find_if(ids, [&](auto id) { return id.Z == z; });
            return getOptions().burn.slot.at(i - ids.begin());
        }
        Slots() : he(slot(2)), c(slot(6)), o(slot(8)), ni(slot(28)) {}
    };

    white_dwarf::Data equilibrium(Evolution &e, Settings const &s) {
        scf::Parameters p;
        p.size = s.separation / s.length;
        p.star[0].mesaProfile = s.primary;
        p.star[1].mesaProfile = s.secondary;
        auto const temperatures = profiles(p, s.directory);
        // The 64^3 seed is limited by the phase of the center within a cell.
        p.tolerance = s.width <= 64 ? 5.e-4 : 1.e-4;
        int const n = std::max(s.width, 64);
        auto star = white_dwarf::solve(n, p, {.order = 4, .degree = 8});
        e.orbit = initialOrbit(star.model);
        e.atmosphere = star.atmosphereMass;
        std::cout << "Double_Det SCF width=" << n << " iterations=" << star.model.iterations
                  << " defect=" << star.model.defect << " pressure_error=" << star.pressureError
                  << " virial_error=" << star.virialError << " separation_cm=" << e.orbit.separation * s.length
                  << " atmosphere_g=" << e.atmosphere * massUnit() << '\n';
        Slots const slot;
        std::array<std::array<double, 4>, 2> budget{};
        for (auto const &[index, gas] : star.occupied) {
            int const component = star.model.component(int(index / n / n));
            auto &b = budget[component];
            double const rho = star.model.density[index];
            double const background = std::max(0., star.background.conserved[3] - rho);
            double const scale = 4. * massUnit() / (solar * n * n * n);
            b[0] += scale * rho;
            b[1] += scale * (gas.partial[slot.he] - background);
            b[2] += scale * gas.partial[slot.c];
            b[3] += scale * gas.partial[slot.o];
        }
        for (int k = 0; k < 2; ++k) {
            auto const &b = budget[k];
            double const mass = k ? .6 : 1.;
            std::cout << "star=" << k + 1 << " mass_Msun=" << b[0] << " He4_Msun=" << b[1]
                      << " C12_Msun=" << b[2] << " O16_Msun=" << b[3]
                      << " profile_peak_K=" << temperatures[k] << std::endl;
            if (!(std::abs(b[0] - mass) < 1.e-8 && std::abs(b[1] - .01) < 1.e-8 &&
                    std::abs(b[2] - .5 * (mass - .01)) < 1.e-8 && std::abs(b[3] - b[2]) < 1.e-8))
                throw std::runtime_error("Double_Det stellar mass or isotope budget failed");
        }
        return star;
    }

    void initialize(Mesh &mesh, Evolution &e, Settings const &s) {
        auto const star = equilibrium(e, s);
        if (s.regression) {
            int const n = star.model.width;
            std::vector<std::vector<amr::PointD<3>>> tags(1);
            int const r = n / s.width;
            for (auto const &cell : star.occupied) {
                int const i = int(cell.index / n / n);
                int const j = int(cell.index / n % n);
                int const k = int(cell.index % n);
                for (int y : {j, n - j - 1})
                    for (int z : {k, n - k - 1})
                        tags[0].push_back({i / r, y / r, z / r});
            }
            mesh.reset(amr::makeLayout<3>(s.width, std::move(tags), mesh.layoutMode(),
                mesh.blockSize(), mesh.spatialIndex().topology()));
            restrictStar(mesh, star);
        } else
            white_dwarf::initialize(mesh, star);
    }

    struct Hot {
        double temperature = 0, rho = 0, fuel = 0, radius = 0;
        std::array<double, 3> x{};
    };

    struct Diagnostics {
        std::array<Hot, 2> peak{};
        double j = 0, helium = 0, carbon = 0, oxygen = 0, nickel = 0, densePeak = 0;
        double heDominated = 0;
        int finest = 0;
    };

    // Mehta section 2.2 plus explicit protection of the cold shells,
    // transfer stream and contact with the primary. A tag is never ignition.
    Mesh::Layout inspect(Mesh const &mesh, Orbit const &o, detonation::Policy const &policy,
        Diagnostics *stats) {
        Slots const slot;
        bool const adapt = !stats;
        int const max = mesh.maxLevel();
        std::vector<std::vector<amr::PointD<3>>> tags(adapt ? max : 0);
        double const length = supernova::hydroUnits().length();
        using Table = DgModeTable<double, 3, Mesh::order, Degree::total>;
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            auto const &[level, box] = mesh.region(p);
            double const h = 1. / (mesh.baseWidth() * amr::refinementPower(level));
            double const volume = h * h * h;
            auto const &u = mesh.state(p);
            auto const species = mesh.species(p);
            int target = 0;
            if (stats) stats->finest = std::max(stats->finest, level);
            forEach(box, [&](auto const &index) {
                if (adapt && target == max) return;
                auto const i = box.flatten(index);
                auto const part = [&](std::size_t s) { return species[s * box.volume() + i]; };
                double const rho = u[3][0][i], physical = density * rho;
                std::array<double, 3> x;
                for (int d = 0; d < 3; ++d)
                    x[d] = (index[d] + .5) * h - .5;
                auto const distance = [&](auto const &center) {
                    double r2 = 0;
                    for (int d = 0; d < 3; ++d)
                        r2 += (x[d] - center[d]) * (x[d] - center[d]);
                    return std::sqrt(r2) * length;
                };
                if (stats) {
                    stats->j += volume * (x[0] * u[1][0][i] - x[1] * u[0][0][i] +
                        h / 6 * (u[1][Table::pairs[0][0].high][i] - u[0][Table::pairs[1][0].high][i]));
                    stats->helium += part(slot.he) * volume;
                    stats->carbon += part(slot.c) * volume;
                    stats->oxygen += part(slot.o) * volume;
                    stats->nickel += part(slot.ni) * volume;
                } else if (o.l1Valid && distance(o.l1) < 2.e8)
                    target = std::max({target, 1, max - 2});
                if (physical < 1.) return;
                double const he = part(slot.he) / rho, c = part(slot.c) / rho;
                double const r = distance(o.center[0]), r2 = distance(o.center[1]);
                double const t = u.equilibriumGas(species, i).temperature;
                if (stats) {
                    if (he > .5) stats->heDominated += volume * part(slot.he);
                    if (physical > 1.e5) stats->densePeak = std::max(stats->densePeak, t);
                    if (o.mass[0] > 0 && (o.mass[1] == 0 || r < r2)) {
                        auto const update = [&](Hot &hot, double fuel) {
                            if (fuel >= policy.minimumFuel && t > hot.temperature)
                                hot = {t, physical, fuel, r, x};
                        };
                        update(stats->peak[0], he);
                        update(stats->peak[1], c);
                    }
                    return;
                }
                bool const convergence = r < r2 ? physical >= 5.e7 : physical >= 6.4e6;
                bool const helium = he >= policy.minimumFuel && physical >= 100.;
                bool const stream = helium && ((o.l1Valid && distance(o.l1) < 3.e8) ||
                    (r < r2 && r > 6.e8) || t >= 1.e8);
                if (convergence || stream || t >= 1.e9 || policy.hot(t, he, c))
                    target = max;
                else if (helium || (physical >= 1.e5 && std::min(r, r2) <= 6.e8))
                    target = std::max({target, 1, max - 1});
            });
            // Octree splits are per block. Only its deepest request matters.
            if (target) {
                int const split = std::min(level, target - 1);
                amr::PointD<3> cell;
                for (int d = 0; d < 3; ++d)
                    cell[d] = box.lowerBound(d) / amr::refinementPower(level - split);
                tags[split].push_back(cell);
            }
        }
        if (!adapt) return {};
        auto next = amr::makeLayout<3>(mesh.baseWidth(), std::move(tags), mesh.layoutMode(),
            mesh.blockSize(), mesh.spatialIndex().topology());
        if (std::ranges::equal(mesh.layout(), next,
                [](auto const &a, auto const &b) { return a.level == b.level && a.box == b.box; }))
            return {};
        return next;
    }

    // Extend the regular isolated hydro checkpoint before publishing it.
    // Every scalar has a name, including the irreversible drive latch.
    template <bool writing>
    void metadata(fs::path const &path, Settings const &s, Evolution &e, std::size_t count) {
        H5::H5File file(path.string(), writing ? H5F_ACC_RDWR : H5F_ACC_RDONLY);
        auto const value = [&](std::string const &name, double &x) {
            auto const &type = H5::PredType::NATIVE_DOUBLE;
            auto const key = "dwd_" + name;
            if constexpr (writing) {
                file.createAttribute(key, type, H5::DataSpace(H5S_SCALAR)).write(type, &x);
            } else {
                auto const a = file.openAttribute(key);
                if (a.getSpace().getSimpleExtentType() != H5S_SCALAR || a.getDataType() != type)
                    throw std::runtime_error("Invalid " + key);
                a.read(type, &x);
                if (!std::isfinite(x)) throw std::runtime_error("Nonfinite " + key);
            }
        };
        auto const require = [&](char const *name, double expected) {
            double x = expected;
            value(name, x);
            if (x != expected) throw std::runtime_error(std::string("Incompatible dwd_") + name);
        };
        auto const flag = [&](char const *name, bool &b) {
            double x = b;
            value(name, x);
            if (x != 0 && x != 1) throw std::runtime_error("Invalid DWD flag");
            b = x != 0;
        };
        // Keep the reference format identical. Older readers must reject comparisons.
        require("Double_Det_version", s.rotationLimiter ? 3 : (s.comparison ? 2 : 1));
        if (s.rotationLimiter) require("rotation_limiter", 1);
        if (s.comparison) require("burning", s.burning);
        require("tracers", double(count));
        require("binary_bytes", double(fs::file_size(fs::path(s.directory) / "binary.csv")));
        require("tracer_bytes", double(fs::file_size(fs::path(s.directory) / "tracers.bin")));
        require("regrid", s.regrid);
        require("dt_s", s.dt);
        require("separation_cm", s.separation);
        require("length_cm", s.length);
        require("regression", s.regression);
        require("fraction", s.fraction);
        require("l1_cutoff", s.testL1Cutoff);
        require("drive_cm_s", -1.e5 * s.driveKmS);
        require("floor_cgs", floorDensity);
        auto &o = e.orbit;
        for (int k = 0; k < 2; ++k) {
            auto const prefix = "star" + std::to_string(k + 1) + "_";
            value(prefix + "mass", o.mass[k]);
            value(prefix + "bound", o.boundMass[k]);
            value(prefix + "rho_max", o.peakDensity[k]);
            for (int d = 0; d < 3; ++d) {
                value(prefix + "x" + std::to_string(d), o.center[k][d]);
                value(prefix + "v" + std::to_string(d), o.velocity[k][d]);
            }
        }
        for (int d = 0; d < 3; ++d)
            value("l1_" + std::to_string(d), o.l1[d]);
        value("separation", o.separation);
        value("omega", o.omega);
        value("rho_l1", o.l1Density);
        value("drive_work", o.work);
        value("drive_dJ", o.torque);
        value("switch_time", o.switchTime);
        flag("driving", o.driving);
        flag("l1_valid", o.l1Valid);
        flag("point_mass_l1", o.pointMassL1);
        value("heat", e.heat);
        value("initial_mass", e.initialMass);
        value("initial_energy", e.initialEnergy);
        value("initial_J", e.initialJ);
        value("escaped_mass", e.escapedMass);
        value("escaped_energy", e.escapedEnergy);
        value("escaped_J", e.escapedJ);
        value("atmosphere", e.atmosphere);
        if (!(e.initialMass > 0 && e.atmosphere >= 0 && o.mass[0] >= 0 && o.mass[1] >= 0 &&
                (s.burning || e.heat == 0) &&
                (s.driveKmS || (!o.driving && o.switchTime == 0 && o.work == 0 && o.torque == 0)) &&
                (o.driving ? o.switchTime == -1 && o.l1Valid && o.l1Density < s.testL1Cutoff :
                              o.switchTime >= 0 && o.switchTime <= e.time)))
            throw std::runtime_error("Inconsistent Double_Det checkpoint");
        file.close();
    }

    void save(Mesh const &mesh, Settings const &s, Evolution &e, std::size_t count,
        amr::GravityCheckpoint const &gravity) {
        auto const path = (fs::path(s.directory) / "restart.h5").string();
        output_detail::PendingOutput pending(path + ".next");
        amr::writeCheckpoint(mesh, pending.prepare(), e.cycle, e.time, gravity);
        pending.claim();
        metadata<true>(pending.path, s, e, count);
        pending.publish(path);
    }

    void report(std::ofstream &out, Mesh const &mesh, Field const &field, Diagnostics const &d,
        Evolution &e) {
        auto const total = mesh.totals();
        auto const &o = e.orbit;
        double const energy = total[4] + field.potentialEnergy();
        double const m = massUnit(), sec = getOptions().burn.timeUnit, l = speed * sec;
        double const erg = m * speed * speed, angular = m * speed * l;
        if (!e.cycle) {
            e.initialMass = total[3];
            e.initialEnergy = energy;
            e.initialJ = d.j;
            if (!(std::abs((e.initialMass - e.atmosphere) * m / solar - 1.6) < 1.e-8 &&
                    std::abs((d.helium - e.atmosphere) * m / solar - .02) < 1.e-8 &&
                    std::abs(d.carbon * m / solar - .79) < 1.e-8 &&
                    std::abs(d.oxygen * m / solar - .79) < 1.e-8))
                throw std::runtime_error("Mapped Double_Det inventory mismatch");
            out << "cycle,time_s,cells,level,dx_min_cm,poisson_width,mass_g,mass_error_g,energy_erg,heat_erg,"
                   "drive_work_erg,escaped_g,escaped_erg,energy_error_erg,Jz,drive_dJz,escaped_Jz,Jz_error,"
                   "a_cm,omega_s,driving,switched_s,L1_valid,point_mass_L1,L1_rho,L1_x,L1_y,L1_z";
            for (auto k : {"primary", "secondary"})
                for (auto name : {"mass_g", "bound_g", "rho_max", "x", "y", "z", "vx", "vy", "vz"})
                    out << ',' << k << '_' << name;
            out << ",He4_g,C12_g,O16_g,Ni56_g,He_dominated_g,dense_peak_K";
            for (auto fuel : {"He", "CO"})
                for (auto name : {"T_K", "rho", "X", "r_cm", "x", "y", "z"})
                    out << ',' << fuel << '_' << name;
            out << '\n';
        }
        double const defect = energy - e.initialEnergy - e.heat - o.work + e.escapedEnergy;
        out << e.cycle << ',' << e.time * sec << ',' << mesh.cells() << ',' << d.finest
            << ',' << l / (mesh.baseWidth() * amr::refinementPower(d.finest)) << ',' << field.width() << ',' << total[3] * m
            << ',' << (total[3] - e.initialMass + e.escapedMass) * m << ',' << energy * erg
            << ',' << e.heat * erg << ',' << o.work * erg << ',' << e.escapedMass * m
            << ',' << e.escapedEnergy * erg << ',' << defect * erg << ',' << d.j * angular
            << ',' << o.torque * angular << ',' << e.escapedJ * angular
            << ',' << (d.j - e.initialJ - o.torque + e.escapedJ) * angular
            << ',' << o.separation * l << ',' << o.omega / sec << ',' << o.driving
            << ',' << (o.driving ? -1 : o.switchTime * sec) << ',' << o.l1Valid
            << ',' << o.pointMassL1 << ',' << o.l1Density;
        for (double x : o.l1) out << ',' << x * l;
        for (int k = 0; k < 2; ++k) {
            out << ',' << o.mass[k] * m << ',' << o.boundMass[k] * m << ',' << o.peakDensity[k];
            for (double x : o.center[k]) out << ',' << x * l;
            for (double v : o.velocity[k]) out << ',' << v * speed;
        }
        out << ',' << d.helium * m << ',' << d.carbon * m << ',' << d.oxygen * m
            << ',' << d.nickel * m << ',' << d.heDominated * m << ',' << d.densePeak;
        for (auto const &hot : d.peak) {
            out << ',' << hot.temperature << ',' << hot.rho << ',' << hot.fuel << ',' << hot.radius;
            for (double x : hot.x) out << ',' << x * l;
        }
        out << std::endl;
        std::cout << "cycle=" << e.cycle << " t_s=" << e.time * sec << " cells=" << mesh.cells()
                  << " rho_L1=" << o.l1Density << " driving=" << o.driving
                  << " dense_peak_K=" << d.densePeak << " energy_error_erg=" << defect * erg << std::endl;
    }

    // A capture may have stopped partway through a tracer frame. Copy
    // only published prefixes and leave the interrupted directory intact.
    void recover(fs::path const &source, fs::path const &dir) {
        H5::H5File file((source / "restart.h5").string(), H5F_ACC_RDONLY);
        if (!fs::create_directories(dir))
            throw std::runtime_error("Recovery needs a new destination");
        auto const copy = [&](char const *name, char const *key) {
            auto const attr = file.openAttribute(key);
            auto const &type = H5::PredType::NATIVE_DOUBLE;
            if (attr.getSpace().getSimpleExtentType() != H5S_SCALAR || attr.getDataType() != type)
                throw std::runtime_error("Invalid DWD history length");
            double bytes;
            attr.read(type, &bytes);
            if (!(bytes > 0 && bytes <= fs::file_size(source / name) &&
                    bytes < 0x1p53 && bytes == std::floor(bytes)))
                throw std::runtime_error("Incomplete DWD history");
            std::ifstream in(source / name, std::ios::binary);
            std::ofstream out(dir / name, std::ios::binary | std::ios::noreplace);
            in.exceptions(std::ios::badbit | std::ios::failbit);
            out.exceptions(std::ios::badbit | std::ios::failbit);
            std::array<char, 32768> block;
            for (auto left = std::size_t(bytes); left;) {
                auto const n = std::min(left, block.size());
                in.read(block.data(), n);
                out.write(block.data(), n);
                left -= n;
            }
            out.close();
        };
        copy("binary.csv", "dwd_binary_bytes");
        copy("tracers.bin", "dwd_tracer_bytes");
        file.close();
        for (auto name : {"primary.data", "secondary.data", "restart.h5"})
            fs::copy_file(source / name, dir / name);
    }

    void simulate(Settings const &s, double end) {
        configure(s, end);
        detonation::Policy const policy{.fraction = s.fraction};
        policy.validate();
        double const sec = getOptions().burn.timeUnit;
        double const stop = end / sec;
        amr::GravityCheckpoint const gravity{.length = 1., .constant = PhysicalConstants::gravitationalConstant<double>() * density * sec * sec,
            .isolated = true};
        fs::path const dir(s.directory);
        if (!s.recoverFrom.empty()) {
            if (!s.restart)
                throw std::invalid_argument("Use --dwd.restart=true when recovering histories");
            recover(s.recoverFrom, dir);
        }
        if (!s.restart && !fs::create_directories(dir))
            throw std::runtime_error("Choose a new Double_Det output directory");
        std::cout << std::setprecision(12) << "Double_Det aprox13 Helmholtz RK3 James diode"
                  << " G=" << gravity.constant << " seconds=" << sec << " width=" << s.width
                  << " levels=" << s.levels << " regression=" << s.regression << std::endl;
        if (s.comparison)
            std::cout << "DWD CPU comparison burning=" << s.burning << " drive_km_s=" << s.driveKmS
                      << " release_g_cm3=" << s.testL1Cutoff << std::endl;
        if (s.rotationLimiter) std::cout << "DWD rotation limiter enabled" << std::endl;
        Evolution e;
        if (s.equilibriumOnly) {
            equilibrium(e, s);
            return;
        }
        // SCF and seedLeaves need the prepared network. On restart the EOS
        // checks the actual evolution mode while reading the checkpoint.
        if (s.restart) globalOptions.burn.hydro = s.burning;
        Mesh mesh(s.width, s.levels, amr::LayoutMode::octree, s.regression ? 2 : 8);
        mesh.enableDiode();
        if (s.rotationLimiter) mesh.enableRotationLimiter();
        if (s.burning) mesh.enableDetonation(policy);
        if (s.restart) {
            auto const step = amr::readCheckpoint(mesh, (dir / "restart.h5").string(), stop, gravity,
                int(nuclear::count));
            e.time = step.time;
            e.cycle = step.cycle;
        }
        supernova::Tracers history(dir / "tracers.bin", supernova::hydroUnits(),
            s.restart ? std::optional<double>(e.time * sec) : std::nullopt);
        if (!s.restart) {
            initialize(mesh, e, s);
            // Seed the initial mass once, before refining to the much
            // smaller time-dependent burning and convergence scales.
            for (int level = 0; ; ++level) {
                bool const done = s.regression || level == s.levels;
                auto const layout = done ? Mesh::Layout{} : inspect(mesh, e.orbit, policy, nullptr);
                if (!history.size() && (level == 2 || layout.empty())) {
                    double const omitted = supernova::seedLeaves(history, mesh, 1.001 * floorDensity);
                    std::cout << "tracers=" << history.size() << " excluded_g=" << omitted << std::endl;
                }
                if (layout.empty()) break;
                mesh.regrid(layout);
            }
            globalOptions.burn.hydro = s.burning;
        }
        Field field(mesh, 1., gravity.constant, std::span<dark_matter::Particle>{},
            gravity::Method::multigrid, true);
        std::ofstream out;
        out.exceptions(std::ios::failbit | std::ios::badbit);
        auto const csv = dir / "binary.csv";
        if (s.restart) {
            metadata<false>(dir / "restart.h5", s, e, history.size());
            std::ifstream rows(csv);
            std::string line;
            if (!std::getline(rows, line) || !line.starts_with("cycle,time_s,cells,"))
                throw std::runtime_error("Invalid binary history");
            for (int i = 0; i <= e.cycle; ++i) {
                if (!std::getline(rows, line) || !line.starts_with(std::to_string(i) + ","))
                    throw std::runtime_error("Invalid binary cycle");
            }
            if (std::stod(line.substr(line.find(',') + 1)) != e.time * sec || rows.peek() != EOF)
                throw std::runtime_error("Invalid binary history clock");
        }
        out.open(csv, s.restart ? std::ios::app : std::ios::out | std::ios::noreplace);
        out << std::setprecision(17);
        if (!s.restart) {
            updateOrbit(e.orbit, mesh, field, 0, 0, s.testL1Cutoff, s.regression, 1.e5 * s.driveKmS);
            if (s.regression) {
                // Exercise crossing and irreversible release on the measured
                // binary without driving or modifying the actual trajectory.
                auto probe = e.orbit;
                probe.driving = true;
                probe.switchTime = -1;
                updateOrbit(probe, mesh, field, 0., 0., 0., true);
                updateOrbit(probe, mesh, field, 1., 0., 1.e99, true);
                if (probe.driving || probe.switchTime != 0 || probe.work || probe.torque)
                    throw std::runtime_error("DWD torque switch regression");
                std::cout << "DWD release latch passed on probe" << std::endl;
            }
            if ((!s.regression || s.comparison) && e.orbit.l1Density >= s.testL1Cutoff)
                throw std::runtime_error("Double_Det requires detached initial conditions at L1");
            supernova::captureHydro(history, mesh, field, 0., 0, s.burning);
            Diagnostics stats;
            inspect(mesh, e.orbit, policy, &stats);
            report(out, mesh, field, stats, e);
            save(mesh, s, e, history.size(), gravity);
        }
        auto const advancing = [&] { return e.time < stop && (!s.steps || e.cycle < s.steps); };
        while (advancing()) {
            double const until = std::min(stop, e.time + s.dt / sec);
            auto const interval = dwd::advance(mesh, field, s, gravity.constant, e.time, until);
            auto const &step = interval.evolution;
            double const dt = step.time - e.time;
            if (!(dt > 0)) throw std::runtime_error("DWD step stalled");
            e.time = step.time;
            e.cycle = checkpoint::nextCycle(e.cycle);
            e.heat += step.sourceHeat;
            e.escapedMass += interval.escapedMass;
            e.escapedEnergy += interval.escapedEnergy;
            e.escapedJ += interval.escapedJ;
            if (e.cycle % s.regrid == 0) {
                auto const next = inspect(mesh, e.orbit, policy, nullptr);
                if (!next.empty()) field.regrid(next);
            }
            updateOrbit(e.orbit, mesh, field, e.time, dt, s.testL1Cutoff, s.regression, 1.e5 * s.driveKmS);
            Diagnostics stats;
            inspect(mesh, e.orbit, policy, &stats);
            supernova::captureHydro(history, mesh, field, e.time, 0, s.burning);
            report(out, mesh, field, stats, e);
            if (e.cycle % s.checkpoint == 0 || !advancing())
                save(mesh, s, e, history.size(), gravity);
        }
    }
}    // namespace

void evolve(Settings const &s, double seconds) {
    try {
        simulate(s, seconds);
    } catch (H5::Exception const &error) {
        throw std::runtime_error("Double_Det HDF5: " + error.getDetailMsg());
    }
}
}    // namespace dwd
