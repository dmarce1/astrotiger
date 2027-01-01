// Leaf patches cover the domain exactly once. Ghost cells, exchange plans and RK
// stages are reconstructed in memory.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <memory>
#include <numbers>
#include <optional>
#include <ratio>
#include <span>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <valarray>
#include <vector>

#include <H5Cpp.h>
#include <silo.h>

#include "amr_apex.hpp"
#include "amr_frame.hpp"
#include "amr_layout.hpp"
#include "amr_mhd_gravity_checkpoint.hpp"
#include "amr_particle_io.hpp"
#include "amr_regrid.hpp"
#include "checkpoint.hpp"
#include "euler_state.hpp"
#include "options.hpp"
#include "pending_output.hpp"
#include "silo_output.hpp"
#include "species.hpp"

namespace amr {

// Fixed Euler profiles use q = X / length and tau = t / length.
// Retain tau exactly across a restart, even when t / length rounds differently.
enum class Advection { none, fast, slow, vortex };

struct ProfileClock {
    static constexpr double length = std::numbers::sqrt3;
    int direction;
    double tau = 0;
    Advection advection = Advection::none;
    double boxLength() const {
        if (advection == Advection::none) return length;
        return advection == Advection::vortex ? 10. : 1.;
    }
};
using AcousticClock = ProfileClock;

namespace detail {

    template <typename Mesh>
    concept MagneticHierarchy = requires { typename Mesh::Potential; };

    inline int speciesCount(auto const& mesh) {
        if constexpr (requires { mesh.speciesCount(); }) {
            return mesh.speciesCount();
        } else {
            return 0;
        }
    }

}    // namespace detail

// A stationary mesh can store physical densities on a non-unit box.
template <typename Hierarchy>
void output(Hierarchy const &mesh, std::string const &base, int cycle, double time,
    bool restart = false, double boxLength = 1) {
    OCTOII_APEX_SCOPE(siloTime, "io.amr.silo");
    constexpr int D = Hierarchy::dimensions;
    if (!(boxLength > 0 && std::isfinite(boxLength)))
        throw std::invalid_argument("Invalid AMR snapshot box length");
    auto const filename = base + "." + std::to_string(cycle) + ".silo";
    output_detail::PendingOutput pending(filename + ".tmp");
    // As for single-block Silo, reserve the path before passing it to DBCreate.
    pending.reserve();
    std::unique_ptr<DBfile, decltype(&DBClose)> file(
        DBCreate(pending.path.c_str(), DB_CLOBBER, DB_LOCAL, "OctoII AMR", DB_HDF5), DBClose);
    std::unique_ptr<DBoptlist, decltype(&DBFreeOptlist)> options(DBMakeOptlist(4), DBFreeOptlist);
    if (!file || !options) {
        throw std::runtime_error("Cannot initialize Silo output " + filename);
    }
    auto const check = [&](int status) {
        if (status < 0) {
            throw std::runtime_error("Cannot write AMR snapshot " + filename);
        }
    };
    // Silo and VisIt describe our (x * ny + y) * nz + z layout as DB_COLMAJOR.
    int ordering = DB_COLMAJOR;
    check(DBAddOption(options.get(), DBOPT_MAJORORDER, &ordering));
    check(DBAddOption(options.get(), DBOPT_CYCLE, &cycle));
    check(DBAddOption(options.get(), DBOPT_DTIME, &time));

    auto const directory = [](size_t p) { return "/patch" + std::to_string(p); };
    auto const names = Hierarchy::State::getFieldNames();
    constexpr int modes = kModeSize<D, Hierarchy::order>;
    int const speciesCount = detail::speciesCount(mesh);
    visualization::writeComposition(file.get(), speciesCount, filename);
    bool const molecularWeight = visualization::hasMolecularWeight(speciesCount);
    auto const variables = [&](auto&& write) {
        for (size_t f = 0; f < names.size(); ++f) {
            for (int m = 0; m < modes; ++m) {
                write(names[f] + "_" + std::to_string(m), f, m, -1);
            }
        }
        // Partial densities are cell means and scale like total density.
        for (int s = 0; s < speciesCount; ++s) {
            write("rho_species_" + std::to_string(s), D, 0, s);
        }
    };
    std::optional<AmrFrame> frame;
    double a = 1;
    std::array<double, 6> inverse{};
    std::array<AmrFrame::Vector, D> momentum;

    if constexpr (D == 3 && !detail::MagneticHierarchy<Hierarchy>) {
        if (mesh.omega().rotating()) {
            frame = mesh.frame(time);
        }
        if (mesh.scale().enabled()) {
            a = frame ? frame->scale().a : mesh.frame(time).scale().a;
            inverse = AmrFrame::supercomovingFactors(a);
            for (double& factor : inverse) {
                factor = 1 / factor;
            }
        }
        // One rotation and unit conversion per output, shared by every
        // modal component of every patch.
        if (frame) {
            for (int f = 0; f < D; ++f) {
                AmrFrame::Vector basis{};
                basis[f] = a == 1 ? 1 : inverse[f];
                momentum[f] = frame->toGridVector(basis);
            }
        }
    }
    // Live 2LPT positions use the generator's origin at zero. Other
    // expanding grids retain the existing fixed center at half a box.
    bool const lpt = a != 1 && getOptions().run.mode == "2lpt";
    std::array<std::vector<double>, D> axis;
    for (size_t p = 0; p < mesh.size(); ++p) {
        auto const path = directory(p);
        check(DBMkDir(file.get(), path.c_str()));
        check(DBSetDir(file.get(), path.c_str()));
        auto const& region = mesh.region(p);
        int const width = mesh.baseWidth() * refinementPower(region.level);
        std::array<int, D> cells, nodes;
        std::array<void const*, D> coordinates;
        for (int d = 0; d < D; ++d) {
            cells[d] = int(region.box.span(d));
            nodes[d] = cells[d] + 1;
        }
        if (frame) {
            // The three physical coordinates now depend on every logical index.
            auto const vertices = region.box.pad({0, 1});
            for (auto& component : axis) {
                component.resize(vertices.volume());
            }
            size_t index = 0;
            forEach(vertices, [&](auto const& vertex) {
                AmrFrame::Vector point{};
                for (int d = 0; d < D; ++d) {
                    point[d] = double(vertex[d]) / width;
                }
                auto const physical = frame->toInertialPosition(point);
                for (int d = 0; d < D; ++d) {
                    axis[d][index] = boxLength * physical[d];
                }
                ++index;
            });
        } else {
            for (int d = 0; d < D; ++d) {
                axis[d].resize(nodes[d]);
                for (int i = 0; i < nodes[d]; ++i) {
                    auto const j = region.box.lowerBound(d) + i;
                    // Use the same fraction on both sides of a coarse/fine
                    // seam and hit the physical outer edge exactly.
                    double const q = double(j) / width;
                    axis[d][i] = boxLength * (a == 1 ? q : lpt ? a * q : 0.5 + a * (q - 0.5));
                }
            }
        }
        for (int d = 0; d < D; ++d) {
            coordinates[d] = axis[d].data();
        }
        check(DBPutQuadmesh(file.get(), "mesh", nullptr, coordinates.data(), nodes.data(), D,
            DB_DOUBLE, frame ? DB_NONCOLLINEAR : DB_COLLINEAR, options.get()));
        auto const& state = mesh.state(p);
        size_t const count = region.box.volume();
        std::span<double const> partial;
        if constexpr (requires { mesh.species(p); }) {
            partial = mesh.species(p);
            if (partial.size() != count * speciesCount) {
                throw std::runtime_error("Invalid AMR species storage in " + filename);
            }
        }
        variables([&](std::string const& name, size_t f, int m, int s) {
            auto const* values =
                s < 0 ? output_detail::modeData(state[f][m], count) : partial.data() + s * count;
            if (frame && f < D) {
                // Reuse a coordinate buffer after Silo consumes the mesh. All three
                // source components must have the full patch extent before mixing.
                auto const* x = output_detail::modeData(state[0][m], count);
                auto const* y = output_detail::modeData(state[1][m], count);
                auto const* z = output_detail::modeData(state[2][m], count);
                for (size_t i = 0; i < count; ++i) {
                    axis[0][i] = AmrFrame::component(momentum[f], x[i], y[i], z[i]);
                }
                values = axis[0].data();
            } else if (a != 1) {
                // The mesh has been written. Reuse one axis for one physical mode.
                axis[0].resize(count);
                for (size_t i = 0; i < count; ++i) {
                    axis[0][i] = inverse[f] * values[i];
                }
                values = axis[0].data();
            }
            check(DBPutQuadvar1(file.get(), name.c_str(), "mesh", values, cells.data(), D,
                nullptr, 0, DB_DOUBLE, DB_ZONECENT, options.get()));
        });
        if (molecularWeight) {
            // Recover from the original code-unit state before output conversions.
            axis[0].resize(count);
            visualization::writeMolecularWeight(
                file.get(), partial, axis[0], cells, options.get(), filename, state);
        }
        check(DBSetDir(file.get(), "/"));
    }
    // Publish the same ordered patch list for the root mesh and every variable.
    std::vector<std::string> paths(mesh.size());
    std::vector<char const*> refs(mesh.size());
    std::vector<int> types(mesh.size());
    auto const publish = [&](std::string const& name, int type, auto put) {
        for (size_t p = 0; p < mesh.size(); ++p) {
            paths[p] = directory(p) + "/" + name;
            refs[p] = paths[p].c_str();
            types[p] = type;
        }
        check(put(
            file.get(), name.c_str(), int(mesh.size()), refs.data(), types.data(), options.get()));
    };
    publish("mesh", frame ? DB_QUAD_CURV : DB_QUAD_RECT, DBPutMultimesh);
    char meshName[] = "mesh";
    check(DBAddOption(options.get(), DBOPT_MMESH_NAME, meshName));
    variables([&](std::string const& name, size_t, int, int) {
        publish(name, DB_QUADVAR, DBPutMultivar);
    });
    if (molecularWeight) {
        publish(visualization::kMolecularWeightName, DB_QUADVAR, DBPutMultivar);
        if (getOptions().hydro.sahaH2)
            publish(visualization::kH2FractionName, DB_QUADVAR, DBPutMultivar);
        if (getOptions().hydro.sahaDeuterium) {
            publish(visualization::kHDFractionName, DB_QUADVAR, DBPutMultivar);
            publish(visualization::kD2FractionName, DB_QUADVAR, DBPutMultivar);
        }
        if (getOptions().hydro.sahaHydrogenIons) {
            publish(visualization::kHMinusFractionName, DB_QUADVAR, DBPutMultivar);
            publish(visualization::kH2PlusFractionName, DB_QUADVAR, DBPutMultivar);
            publish(visualization::kH3PlusFractionName, DB_QUADVAR, DBPutMultivar);
        }
        auto const fractions = [&](bool enabled, auto const& names) {
            if (enabled)
                for (auto const name : names) publish(name, DB_QUADVAR, DBPutMultivar);
        };
        auto const& hydro = getOptions().hydro;
        fractions(hydro.sahaDeuteriumIons, visualization::kDeuteriumIonNames);
        fractions(hydro.sahaOxygenMolecules, visualization::kOxygenMoleculeNames);
        fractions(hydro.sahaOxygenIons, visualization::kOxygenIonNames);
        fractions(hydro.sahaFormylIons, visualization::kFormylIonNames);
        fractions(hydro.sahaIsoformylIons, visualization::kIsoformylIonNames);
        fractions(hydro.sahaDeuteratedOxygenIons, visualization::kDeuteratedOxygenIonNames);
        fractions(hydro.sahaDeuteratedOxygen, visualization::kDeuteratedOxygenNames);
        fractions(hydro.sahaCarbonHydrides, visualization::kCarbonHydrideNames);
        fractions(hydro.sahaMethylene, visualization::kMethyleneNames);
        fractions(hydro.sahaLithiumHydrides, visualization::kLithiumHydrideNames);
        fractions(hydro.sahaHeliumHydrides,
            std::array{visualization::kHeHPlusFractionName, visualization::kHeDPlusFractionName});
    }
    check(DBClose(file.release()));
    pending.publish(filename);
    visualization::recordFrame(
        base + ".visit", std::filesystem::path(filename).filename(), cycle, restart);
}

namespace detail {

    template <bool writing, int D, bool mhd = false>
    hsize_t transferPatchTable(auto const &mesh, std::vector<PatchBox<D>> &layout,
        int count, int span, char const *name, std::string const &path, auto const &dataset) {
        // Level, lower bounds, then exclusive upper bounds in level-local indices.
        {
            constexpr int columns = 1 + 2 * D;
            hsize_t const shape[] = {hsize_t(count), columns};
            auto const& type = checkpoint::dataType<int>();
            H5::DataSpace const tableSpace(2, shape);
            auto const table = dataset(name, type, tableSpace);
            // The file describes logical patches, independent of the runtime owners.
            // Bound the duplicate table to 28 KiB even for a large 3D hierarchy.
            constexpr int batch = 1024;
            using Row = std::array<int, columns>;
            auto const rows = std::make_unique_for_overwrite<Row[]>(std::min(batch, count));
            if constexpr (!writing) layout.reserve(count);
            for (int first = 0; first < count; ) {
                int const n = std::min(batch, count - first);
                hsize_t const slab[] = {hsize_t(n), columns};
                hsize_t const offset[] = {hsize_t(first), 0};
                H5::DataSpace const memory(2, slab);
                tableSpace.selectHyperslab(H5S_SELECT_SET, slab, offset);
                if constexpr (writing) {
                    for (int i = 0; i < n; ++i) {
                        auto const &r = mesh.region(first + i);
                        rows[i][0] = r.level;
                        for (int d = 0; d < D; ++d) {
                            rows[i][1 + d] = r.box.lowerBound(d);
                            rows[i][1 + D + d] = r.box.upperBound(d);
                        }
                    }
                    table.write(rows.get(), type, memory, tableSpace);
                } else {
                    table.read(rows.get(), type, memory, tableSpace);
                    for (int i = 0; i < n; ++i) {
                        auto const &row = rows[i];
                        PointD<D> lo, hi;
                        for (int d = 0; d < D; ++d) {
                            lo[d] = row[1 + d];
                            hi[d] = row[1 + D + d];
                            if (getOptions().amr.shadow && (lo[d] % refinementRatio() || hi[d] % refinementRatio()))
                                throw std::runtime_error("Unaligned shadow AMR patch in " + path);
                            if (mesh.layoutMode() == LayoutMode::octree &&
                                (lo[d] % span || std::ptrdiff_t(hi[d]) - lo[d] != span)) {
                                throw std::runtime_error("Invalid AMR block in " + path);
                            }
                        }
                        layout.push_back({row[0], {lo, hi}});
                    }
                }
                first += n;
            }
        }
        if constexpr (!writing) {
            Topology<D> topology{};
            if constexpr (requires { mesh.lastOutflowJz(); })
                topology = mesh.spatialIndex().topology();
            validateLayout(layout, mesh.baseWidth(), mesh.maxLevel(), topology);
        }
        // Concatenate row-major patches in table order along the cell axis.
        // Each hyperslab is one contiguous mode of the destination patch.
        hsize_t total = 0;
        for (int p = 0; p < count; ++p) {
            auto const& box = writing ? mesh.region(p).box : layout[p].box;
            if constexpr (!writing) {
                // Validate the same index range as the destination solver
                // before sizing any mode from untrusted checkpoint data.
                layout_detail::checkPatchSize(mhd ? box : box.pad(1));
            }
            total += box.volume();
        }
        return total;
    }

    template <bool writing, typename Hierarchy, class Companion = std::nullptr_t, class UV = void>
    checkpoint::Step checkpointTransfer(Hierarchy& mesh, std::string const& filename,
        checkpoint::Step step, std::optional<double> finalTime,
        std::optional<GravityCheckpoint> gravity, std::optional<int> expected = std::nullopt,
        int *regridOffset = nullptr, Companion companion = nullptr, ProfileClock *profile = nullptr, UV *uv = nullptr) {
        constexpr bool coupled = !std::is_same_v<Companion, std::nullptr_t>;
        constexpr int D = Hierarchy::dimensions;
        using Mesh = std::remove_const_t<Hierarchy>;
        using State = typename Hierarchy::State;
        constexpr bool mhd = MagneticHierarchy<Mesh>;
        output_detail::PendingOutput pending(writing ? filename + ".tmp" : filename);
        auto const& path = pending.prepare(writing);
        try {
            H5::H5File file(path, writing ? H5F_ACC_EXCL : H5F_ACC_RDONLY);
            pending.claim(writing);
            auto const attribute = [&]<typename T>(char const* name, T value) {
                auto const& type = checkpoint::dataType<T>();
                if constexpr (writing) {
                    file.createAttribute(name, type, H5::DataSpace(H5S_SCALAR)).write(type, &value);
                } else {
                    auto const attr = file.openAttribute(name);
                    if (attr.getSpace().getSimpleExtentType() != H5S_SCALAR ||
                        attr.getDataType() != type) {
                        throw std::runtime_error("Invalid AMR attribute " + std::string(name));
                    }
                    attr.read(type, &value);
                }
                return value;
            };
            auto const require = [&](char const* name, auto value) {
                if (attribute(name, value) != value) {
                    throw std::runtime_error("Incompatible " + std::string(name) + " in " + path);
                }
            };
            auto const key = checkpoint::versionKey<writing>(
                file, "octoII_amr_version", "astro" "tiger_amr_version");
            // Version 1 had only 2D rectangular patches and five columns per row.
            // Fixed Euler meshes use version 2. Version 3 stores the angular
            // velocity alongside the original modes in the mesh basis. Version 4
            // stores MHD with optional CT potentials and magnetic diffusivity.
            // Version 5 stores supercomoving Euler modes and the complete scale law.
            // Version 6 adds the physical units for periodic Euler-Poisson.
            // Version 7 records rotation and its clock alongside the expansion law.
            // Version 8 stores periodic Euler-Poisson gas and particles at one time.
            bool scaled = false;
            if constexpr (D == 3 && !mhd) {
                scaled = mesh.scale().enabled();
            }
            auto const& omega = mesh.omega();
            bool const mixed = gravity && (gravity->particles || gravity->stream);
            bool const expandingGravity = gravity && scaled;
            // Version 18 is the first magnetic format with self-gravity.
            bool const magneticGravity = mhd && gravity.has_value();
            if (gravity && (D != 3 || omega.rotating() ||
                    (mhd && (Hierarchy::order != 3 || mixed || gravity->stars || gravity->isolated ||
                        gravity->method != gravity::Method::multigrid)) ||
                    (scaled && (mixed ? getOptions().run.mode != "2lpt" || gravity->stars :
                                        !getOptions().abel.hydro)) ||
                    requires { requires State::kSRHD; } ||
                    (requires { requires State::kHelmholtz; } && (gravity->particles || gravity->stream)) ||
                    !(gravity->length > 0 && std::isfinite(gravity->length) &&
                        gravity->constant > 0 && std::isfinite(gravity->constant)))) {
                throw std::invalid_argument("Invalid AMR gravity configuration");
            }
            // Version 9 stores the independent M1 hierarchy at the same accepted step.
            if (coupled && (gravity || scaled || omega.rotating() || mhd || D != 3))
                throw std::invalid_argument("Invalid coupled AMR configuration");
            // Version 10 adds a fixed physical domain and the absolute solver clock.
            // Version 11 distinguishes both cube speeds and the advected vortex.
            bool const advected = profile && profile->advection != Advection::none;
            constexpr bool air = std::is_same_v<State, EulerState<double, D, RiemannSolver::hllc, std::ratio<7, 5>>>;
            if (advected != air || (advected && (profile->direction || profile->advection < Advection::fast ||
                    profile->advection > Advection::vortex)))
                throw std::invalid_argument("Invalid advected AMR profile");
            if (profile && ((!advected && (profile->direction < -1 || profile->direction > 1 || D != 3)) || mhd ||
                    gravity || coupled || scaled || omega.rotating() || requires { requires State::kSRHD; } ||
                    requires { requires State::kHelmholtz; }))
                throw std::invalid_argument("Invalid fixed AMR profile configuration");
            // Version 12 extends the mixed checkpoint with a stellar suffix.
            // Version 13 additionally requires the feedback parameters.
            // Version 16 stores the feedback stencil and optional M1 state.
            int const stellar = stellarVersion(gravity && gravity->stars);
            if (stellar && !mixed)
                throw std::invalid_argument("Star formation requires a mixed checkpoint");
            // Version 14 adds the scale law to gas gravity, 15 to mixed gravity.
            int const expandingVersion = mixed ? 15 : 14;
            int const format = attribute(key, magneticGravity ? magnetic_checkpoint::selfGravity :
                expandingGravity ? expandingVersion :
                stellar ? stellar : advected ? 11 : profile ? 10 : coupled ? 9 : gravity ? (mixed ? 8 : 6) : mhd ? 4 :
                scaled ? (omega.rotating() ? 7 : 5) : omega.rotating() ? 3 : 2);
            checkStellarFormat(file, path, writing, format, stellar, uv != nullptr);
            // The gas and particle tables themselves retain the version 8 layout.
            if (expandingGravity ? format != expandingVersion : (format == 14 || format == 15))
                throw std::runtime_error("Incompatible expanding gravity in " + path);
            int const payload = magnetic_checkpoint::payload<writing>(file, format, mhd, gravity.has_value());
            int const version = expandingGravity ? (mixed ? 8 : 6) : stellar ? 8 : payload;
            if (format == 15) {
                auto const &bg = getOptions().lpt.background;
                require("omega_baryon", bg.omegaB);
                require("omega_cold", bg.omegaC);
            }
            if ((version == 11) != advected || (version == 10) != (profile && !advected))
                throw std::runtime_error("Incompatible AMR profile checkpoint in " + path);
            if ((version == 9) != coupled || (!writing && !coupled &&
                    (file.nameExists("radiation_patches") || file.nameExists("radiation_moments") ||
                        file.attrExists("radiation_width"))))
                throw std::runtime_error("Incompatible AMR radiation checkpoint in " + path);
            bool const hasGravity = magneticGravity || version == 6 || version == 8;
            if constexpr (!writing) {
                // A downgraded version must not silently reinterpret the
                // stored modes in another frame or without self-gravity.
                auto const forbid = [&](auto... names) {
                    if ((file.attrExists(names) || ...)) {
                        throw std::runtime_error("Unexpected AMR metadata in " + path);
                    }
                };
                if (version == 1)
                    forbid("dimensions", "layout_mode", "block_size");
                if (!advected)
                    forbid("advected_profile", "advected_length", "advected_tau");
                if (version != 10)
                    forbid("acoustic_length", "acoustic_direction", "acoustic_tau");
                if (!hasGravity)
                    forbid("gravity_box_length", "gravity_constant", "gravity_solver", "gravity_isolated");
                if (version != 8 && (file.attrExists("particle_count") || file.nameExists("particles"))) {
                    throw std::runtime_error("Unexpected AMR particle data in " + path);
                }
                if (version != 4)
                    forbid("mhd_ct", "magnetic_diffusivity");
                if (version != 5 && version != 7 && !expandingGravity)
                    forbid("scale_initial", "scale_rate", "hubble_constant", "omega_radiation",
                        "omega_matter", "omega_curvature", "omega_lambda", "contracting",
                        "scale_factor", "scale_derivative");
                if (version != 3 && version != 7)
                    forbid("omega_x", "omega_y", "omega_z");
                if (version != 7)
                    forbid("omega_clock");
            }
            if (hasGravity != gravity.has_value() || (version == 8) != mixed) {
                throw std::runtime_error("Incompatible AMR self-gravity in " + path);
            }
            if (gravity && !magneticGravity) {
                require("gravity_box_length", gravity->length);
                require("gravity_constant", gravity->constant);
                if (gravity->isolated || (!writing && file.attrExists("gravity_isolated")))
                    require("gravity_isolated", int(gravity->isolated));
                if (writing || stellar || file.attrExists("gravity_solver"))
                    require("gravity_solver", int(gravity->method));
                else if (gravity->method != gravity::Method::multigrid)
                    throw std::runtime_error("Legacy AMR gravity checkpoints use multigrid");
            }
            if ((version == 4) != mhd)
                throw std::runtime_error("Incompatible AMR fluid model in " + path);
            if ((version == 5 || version == 7 || expandingGravity) != scaled)
                throw std::runtime_error("Incompatible AMR grid scale in " + path);
            if (version >= 2 && version <= 11) {
                require("dimensions", D);
                require("layout_mode", int(mesh.layoutMode()));
                require("block_size", mesh.blockSize());
            } else if (version != 1 || D != 2 || mesh.layoutMode() != LayoutMode::patch) {
                throw std::runtime_error("Incompatible AMR checkpoint version in " + path);
            }
            if ((version == 3 || version == 7) != omega.rotating())
                throw std::runtime_error("Incompatible AMR grid rotation in " + path);
            if (omega.rotating()) {
                require("omega_x", omega.x);
                require("omega_y", omega.y);
                require("omega_z", omega.z);
                if (scaled) {
                    require("omega_clock", int(omega.clock));
                }
            }
            if constexpr (D == 3 && !mhd) {
                if (scaled) {
                    auto const& scale = mesh.scale();
                    require("scale_initial", scale.initial);
                    require("scale_rate", scale.rate);
                    require("hubble_constant", scale.hubbleConstant);
                    require("omega_radiation", scale.omegaRadiation);
                    require("omega_matter", scale.omegaMatter);
                    require("omega_curvature", scale.omegaCurvature);
                    require("omega_lambda", scale.omegaLambda);
                    require("contracting", int(scale.contracting));
                }
            }
            if constexpr (requires { mesh.lastOutflowJz(); }) {
                bool const diode = mesh.spatialIndex().topology().physical[0];
                if (diode || (!writing && file.attrExists("diode")))
                    require("diode", int(diode));
            }
            require("base_width", mesh.baseWidth());
            require("max_level", mesh.maxLevel());
            // Legacy checkpoints used a fixed 2:1 refinement.
            if (writing || advected || magneticGravity || file.attrExists("refinement_ratio"))
                require("refinement_ratio", refinementRatio());
            else if (refinementRatio() != 2)
                throw std::runtime_error("Legacy AMR checkpoint requires ratio 2 in " + path);
            require("order", Hierarchy::order);
            require("quadrature", int(Quadrature::gaussLobatto));
            require("degree", int(Degree::total));
            bool ct = false;
            if constexpr (mhd) {
                ct = magnetic_checkpoint::transfer<writing>(mesh, file, gravity, require);
            } else if constexpr (requires { requires State::kHelmholtz; }) {
                State::checkpointEos(require);
            } else if constexpr (requires { requires State::kSRHD; }) {
                require("srhd", 1);
                require("gamma", State::adiabaticIndex());
            } else {
                if (!writing && file.attrExists("srhd")) {
                    throw std::runtime_error("Incompatible SRHD checkpoint in " + path);
                }
                require("gamma", State::kGamma);
                require("pressure_switch", getOptions().hydro.dualEnergy.pressureSwitch);
                require("update_switch", getOptions().hydro.dualEnergy.updateSwitch);
                if (writing || file.attrExists("fu_shu_threshold"))
                    require("fu_shu_threshold", getOptions().hydro.fuShuThreshold);
            }
            if (!writing && !ct && (file.nameExists("ct_background") || file.nameExists("ct_potential")))
                throw std::runtime_error("Unexpected AMR CT data in " + path);
            int const nSpecies = expected.value_or(speciesCount(mesh));
            if (nSpecies && !requires { mesh.species(0); }) {
                throw std::invalid_argument("Species require a hydro mesh");
            }
            constexpr int modes = kModeSize<D, Hierarchy::order>;
            bool const modal =
                checkpoint::speciesMetadata<writing>(file, path, nSpecies, modes, require);
            require("amr_threshold", getOptions().amr.threshold);
            // An absent marker in an older checkpoint means jump tagging.
            if (getOptions().amr.shadow || (!writing && file.attrExists("amr_shadow")))
                require("amr_shadow", int(getOptions().amr.shadow));
            if (!writing && file.attrExists("amr_patch_time") != getOptions().amr.patchTime)
                throw std::runtime_error("Incompatible amr.patchTime in " + path);
            if (getOptions().amr.patchTime) require("amr_patch_time", 1);
            require("regrid_interval", getOptions().amr.regridInterval);
            step.cycle = attribute("cycle", step.cycle);
            // Older checkpoints and fixed-cycle intervals are aligned to cycle zero.
            int phase = 0;
            bool const automatic = getOptions().amr.regridByFineStep;
            bool const strictPhase = profile || magneticGravity;
            if (strictPhase) {
                require("subcycle", int(getOptions().amr.subcycle));
                require("regrid_by_fine_step", int(automatic));
                if (writing && !automatic && regridOffset && *regridOffset)
                    throw std::runtime_error("Unexpected fixed regrid offset in " + path);
            }
            if (!writing && (coupled || strictPhase) && !automatic && file.attrExists("regrid_offset"))
                throw std::runtime_error("Unexpected fixed regrid offset in " + path);
            if (automatic) {
                if constexpr (writing) {
                    if (regridOffset) phase = *regridOffset;
                } else if (strictPhase || file.attrExists("regrid_offset")) {
                    phase = attribute("regrid_offset", 0);
                }
                if (phase < 0 || phase > step.cycle || phase >= getOptions().amr.regridInterval)
                    throw std::runtime_error("Invalid AMR regrid offset in " + path);
                if constexpr (writing) {
                    if (phase || strictPhase) attribute("regrid_offset", phase);
                }
            }
            step.time = attribute("time", step.time);
            if (magneticGravity) magnetic_checkpoint::checkEndpoint(step);
            double tau = 0;
            if (profile) {
                double const length = profile->boxLength();
                if (advected)
                    require("advected_profile", int(profile->advection));
                else
                    require("acoustic_direction", profile->direction);
                require(advected ? "advected_length" : "acoustic_length", length);
                tau = attribute(advected ? "advected_tau" : "acoustic_tau", profile->tau);
                // Intermediate outputs multiply the solver clock by L. A clipped
                // endpoint instead starts from the requested physical time.
                if (!(std::isfinite(tau) && tau >= 0 && (tau == 0) == (step.time == 0) &&
                        (step.time == tau * length || tau == step.time / length)))
                    throw std::runtime_error("Inconsistent AMR profile clock in " + path);
            }
            if (mesh.size() > std::numeric_limits<int>::max()) {
                throw std::overflow_error("Too many AMR patches in " + path);
            }
            int const count = attribute("patch_count", int(mesh.size()));
            // Even a completely refined domain cannot contain more leaves.
            int const span = mesh.layoutMode() == LayoutMode::octree ? mesh.blockSize() : 1;
            hsize_t const width = (hsize_t(mesh.baseWidth()) * refinementPower(mesh.maxLevel())) / span;
            hsize_t const maxCount = width * width * (D == 3 ? width : 1);
            if ((advected && (step.cycle == 0) != (step.time == 0)) ||
                step.cycle < 0 || !std::isfinite(step.time) || step.time < 0 || count <= 0 ||
                hsize_t(count) > maxCount) {
                throw std::runtime_error("Invalid AMR checkpoint metadata in " + path);
            }
            if constexpr (D == 3 && !mhd) {
                if (scaled) {
                    auto const state = mesh.scale().at(step.time);
                    AmrFrame::supercomovingFactors(state.a);
                    require("scale_factor", state.a);
                    require("scale_derivative", state.adot);
                }
            }
            bool const advancing = checkpoint::willAdvance(step, finalTime);
            auto const dataset = [&](std::string const& name, H5::PredType const& type,
                                     H5::DataSpace const& space) {
                if constexpr (writing) {
                    return file.createDataSet(name, type, space);
                } else {
                    auto data = file.openDataSet(name);
                    checkpoint::requireDataset(data, space, type, name, path);
                    return data;
                }
            };
            std::vector<PatchBox<D>> layout;
            hsize_t const total = transferPatchTable<writing, D, mhd>(
                mesh, layout, count, span, "patches", path, dataset);
            if (strictPhase && phase) {
                int lo = mesh.maxLevel(), hi = 0;
                for (int p = 0; p < count; ++p) {
                    int const level = writing ? mesh.region(p).level : layout[p].level;
                    lo = std::min(lo, level);
                    hi = std::max(hi, level);
                }
                if (RegridSchedule(getOptions().amr, hi - lo, phase).offset() != phase)
                    throw std::runtime_error("Invalid AMR regrid phase in " + path);
            }
            hsize_t const shape[] = {modes, total};
            H5::DataSpace const space(2, shape);
            auto const& type = checkpoint::dataType<double>();
            // An owner-distributed reader stages each validated patch on its
            // destination and commits only after the joint restart succeeds.
            constexpr bool streaming =
                !writing && requires { mesh.beginGasRead(layout, nSpecies); };
            std::vector<typename Hierarchy::Fields> incoming;
            std::vector<species::Block> composition;
            {
                std::vector<H5::DataSet> data;
                data.reserve(State::fieldCount());
                for (auto const& name : State::getFieldNames()) {
                    data.push_back(dataset(name, type, space));
                }
                // Transfer the composition alongside its patch so a remote
                // owner supplies both the modes and partial densities once.
                std::optional<H5::DataSpace> planes, modalSpace;
                std::optional<H5::DataSet> speciesData, modalData;
                if (nSpecies) {
                    hsize_t const dimensions[] = {hsize_t(nSpecies), total};
                    planes.emplace(2, dimensions);
                    speciesData.emplace(dataset("species", type, *planes));
                    if (modal) {
                        hsize_t const modalShape[] = {hsize_t(nSpecies), modes - 1, total};
                        modalSpace.emplace(3, modalShape);
                        modalData.emplace(dataset("species_modes", type, *modalSpace));
                    }
                }
                if constexpr (!writing) {
                    if constexpr (streaming) mesh.beginGasRead(layout, nSpecies);
                    incoming.resize(streaming ? 1 : count);
                    if (nSpecies) composition.resize(incoming.size());
                }
                hsize_t offset[] = {0, 0};
                for (int p = 0; p < count; ++p) {
                    int const slot = streaming ? 0 : p;
                    auto const &box = writing ? mesh.region(p).box : layout[p].box;
                    hsize_t const slab[] = {1, hsize_t(box.volume())};
                    auto &fields = [&]() -> auto & {
                        if constexpr (writing) {
                            return mesh.state(p);
                        } else {
                            for (auto &field : incoming[slot]) {
                                for (auto &mode : field) {
                                    if (mode.size() != slab[1]) mode.resize(slab[1]);
                                }
                            }
                            return incoming[slot];
                        }
                    }();
                    H5::DataSpace const memory(1, slab + 1);
                    for (int m = 0; m < modes; ++m) {
                        offset[0] = m;
                        space.selectHyperslab(H5S_SELECT_SET, slab, offset);
                        for (size_t f = 0; f < data.size(); ++f) {
                            auto* values = output_detail::modeData(fields[f][m], slab[1]);
                            if constexpr (!writing) {
                                data[f].read(values, type, memory, space);
                            }
                            if constexpr (!writing || mhd) {
                                for (double const value : fields[f][m]) {
                                    if (!std::isfinite(value)) {
                                        throw std::runtime_error("Nonfinite AMR field in " + path);
                                    }
                                    if constexpr (mhd) {
                                        if (ct && f == State::kPsi && value != 0) {
                                            throw std::runtime_error(
                                                "Nonzero AMR CT psi in " + path);
                                        }
                                    }
                                }
                            }
                            if constexpr (writing) {
                                data[f].write(values, type, memory, space);
                            }
                        }
                    }
                    // Helmholtz means require the partial densities read below.
                    if constexpr (!writing && !requires { requires State::kHelmholtz; }) {
                        for (size_t i = 0; i < slab[1]; ++i) {
                            State mean;
                            for (int f = 0; f < State::fieldCount(); ++f) {
                                mean[f] = fields[f][0][i];
                            }
                            if (!mean.sanityCheck()) {
                                throw std::runtime_error("Invalid AMR cell average in " + path);
                            }
                        }
                    }
                    if constexpr (requires { mesh.species(0); }) {
                        if (nSpecies) {
                            auto const &rho = fields.getDensity();
                            auto const transfer = [&](auto means, auto higher) {
                                checkpoint::checkSpeciesModeSize(
                                    means.size(), higher.size(), modes, path);
                                hsize_t const size[] = {hsize_t(nSpecies), slab[1]};
                                hsize_t const start[] = {0, offset[1]};
                                H5::DataSpace const partialMemory(2, size);
                                planes->selectHyperslab(H5S_SELECT_SET, size, start);
                                if constexpr (!writing) {
                                    speciesData->read(means.data(), type, partialMemory, *planes);
                                }
                                checkpoint::checkSpecies(means, nSpecies, rho[0], path);
                                hsize_t const modalSlab[] = {size[0], modes - 1, size[1]};
                                H5::DataSpace const modalMemory(3, modalSlab);
                                if (modal) {
                                    hsize_t const origin[] = {0, 0, offset[1]};
                                    modalSpace->selectHyperslab(H5S_SELECT_SET, modalSlab, origin);
                                    if constexpr (!writing) {
                                        modalData->read(
                                            higher.data(), type, modalMemory, *modalSpace);
                                    }
                                }
                                checkpoint::speciesModes<writing>(
                                    modal, means, higher, nSpecies, rho, path);
                                if constexpr (writing) {
                                    speciesData->write(means.data(), type, partialMemory, *planes);
                                    if (modal) {
                                        modalData->write(
                                            higher.data(), type, modalMemory, *modalSpace);
                                    }
                                }
                            };
                            if constexpr (writing) {
                                transfer(mesh.species(p), mesh.speciesModes(p));
                            } else {
                                auto &block = composition[slot];
                                block.resize(nSpecies, slab[1], modes);
                                transfer(std::span(block.density), std::span(block.higher));
                            }
                        }
                    }
                    if constexpr (streaming) {
                        mesh.acceptGas(p, fields, nSpecies ? &composition[slot] : nullptr);
                    }
                    offset[1] += slab[1];
                }
            }
            if constexpr (!std::is_void_v<UV>) {
                if (uv) uv->template transfer<writing>(layout, total, dataset);
            }
            if constexpr (coupled) {
                // The gas is still staged. Any failure in the companion stream or the
                // final gas commit is rolled back by the joint reader.
                companion(step, phase, attribute, require, dataset);
            }
            auto const finish = [&](auto &&...extra) {
                file.close();
                if constexpr (!writing) {
                    if constexpr (streaming) {
                        mesh.finishGasRead(advancing);
                    } else if constexpr (requires { mesh.species(0); }) {
                        mesh.restore(layout, incoming, advancing, composition);
                    } else {
                        mesh.restore(
                            layout, incoming, advancing, std::forward<decltype(extra)>(extra)...);
                    }
                }
            };
            if constexpr (mhd) {
                using Potential = typename Mesh::Potential;
                std::array<double, D> background{};
                std::vector<std::vector<Potential>> potentials;
                if (ct) {
                    auto const check = [&](auto const &values) {
                        for (double const x : values) {
                            if (!std::isfinite(x)) {
                                throw std::runtime_error("Nonfinite AMR CT data in " + path);
                            }
                        }
                    };
                    hsize_t const extent = D;
                    auto const bg = dataset("ct_background", type, H5::DataSpace(1, &extent));
                    if constexpr (writing) {
                        check(mesh.background());
                        bg.write(mesh.background().data(), type);
                    } else {
                        bg.read(background.data(), type);
                        check(background);
                        potentials.resize(count);
                    }
                    // All coefficients of a cell are adjacent. Transfer each patch
                    // directly in table order without a hierarchy-sized packing buffer.
                    constexpr hsize_t k = std::tuple_size_v<Potential>;
                    static_assert(k > 0 && sizeof(Potential) == k * sizeof(double));
                    hsize_t const dimensions[] = {total, k};
                    H5::DataSpace const spaceCT(2, dimensions);
                    auto const data = dataset("ct_potential", type, spaceCT);
                    hsize_t start[] = {0, 0};
                    for (int p = 0; p < count; ++p) {
                        auto const &box = writing ? mesh.region(p).box : layout[p].box;
                        hsize_t const slab[] = {hsize_t(box.volume()), k};
                        H5::DataSpace const memory(2, slab);
                        spaceCT.selectHyperslab(H5S_SELECT_SET, slab, start);
                        if constexpr (writing) {
                            auto const &patch = mesh.potential(p);
                            if (patch.size() != slab[0]) {
                                throw std::runtime_error("Invalid AMR CT patch size in " + path);
                            }
                            for (auto const &cell : patch) {
                                check(cell);
                            }
                            data.write(patch.data(), type, memory, spaceCT);
                        } else {
                            auto &patch = potentials[p];
                            patch.resize(slab[0]);
                            data.read(patch.data(), type, memory, spaceCT);
                            for (auto const &cell : patch) {
                                check(cell);
                            }
                        }
                        start[0] += slab[0];
                    }
                }
                using Projection = typename Mesh::RestoreProjection;
                finish(background, std::move(potentials), ct && format == magnetic_checkpoint::selfGravity
                    ? Projection::retainValidated : Projection::recompute);
            } else if (gravity && gravity->stream) {
                star_formation::Population staged;
                auto *stars = stellar && !writing ? &staged : gravity->stars;
                streamParticles<writing>(file, path, gravity->length, *gravity->stream,
                    step.time, stars, attribute, require);
                finish();
                if constexpr (!writing) {
                    if (stellar) *gravity->stars = std::move(staged);
                }
            } else if (mixed) {
                if constexpr (writing) {
                    dark_matter::detail::transferParticles<true>(
                        file, path, gravity->length, *gravity->particles);
                    if (stellar) transferStars<true>(file, path, step.time,
                        gravity->particles->size(), *gravity->stars, attribute, require);
                    finish();
                } else {
                    // Keep the caller's particles intact until gas restoration succeeds.
                    std::vector<dark_matter::Particle> bodies;
                    dark_matter::detail::transferParticles<false>(file, path, gravity->length, bodies);
                    star_formation::Population stars;
                    if (stellar) transferStars<false>(file, path, step.time, bodies.size(), stars, attribute, require);
                    finish();
                    gravity->particles->swap(bodies);
                    if (stellar) *gravity->stars = std::move(stars);
                }
            } else {
                finish();
            }
            // Publish the phase only after the mesh and any particles have been restored.
            if constexpr (!writing) {
                if (automatic && regridOffset) *regridOffset = phase;
                if (profile) profile->tau = tau;
            }
        } catch (H5::Exception const& error) {
            throw std::runtime_error("AMR checkpoint " + path + " " + error.getDetailMsg());
        }
        if constexpr (writing) {
            pending.publish(filename);
        }
        return step;
    }

}    // namespace detail

template <typename Hierarchy, class UV = void>
void writeCheckpoint(Hierarchy const& mesh, std::string const& filename, int cycle, double time,
    std::optional<GravityCheckpoint> gravity = std::nullopt, int regridOffset = 0,
    std::optional<ProfileClock> profile = std::nullopt, UV *uv = nullptr) {
    OCTOII_APEX_SCOPE(writeTime, "io.amr.write");
    detail::checkpointTransfer<true>(mesh, filename, {cycle, time}, std::nullopt, gravity,
        std::nullopt, &regridOffset, nullptr, profile ? &*profile : nullptr, uv);
}

template <typename Hierarchy, class UV = void>
checkpoint::Step readCheckpoint(Hierarchy& mesh, std::string const& filename,
    std::optional<double> finalTime = std::nullopt,
    std::optional<GravityCheckpoint> gravity = std::nullopt,
    std::optional<int> expectedSpecies = std::nullopt, int *regridOffset = nullptr,
    ProfileClock *profile = nullptr, UV *uv = nullptr) {
    OCTOII_APEX_SCOPE(readTime, "io.amr.read");
    // Never cancel an existing session if a restart targets a live owner.
    constexpr bool staged = requires { mesh.cancelGasRead(); };
    if constexpr (staged) {
        static_assert(noexcept(mesh.cancelGasRead()));
        if (mesh.size()) throw std::logic_error("Active AMR gas restart destination");
    }
    if constexpr (!std::is_void_v<UV>)
        if (uv && uv->key()) throw std::logic_error("Active AMR stellar light restart destination");
    auto *stream = gravity ? gravity->stream : nullptr;
    if (stream && stream->count()) throw std::logic_error("Active AMR particle restart destination");
    std::exception_ptr failure;
    try {
        return detail::checkpointTransfer<false>(
            mesh, filename, {}, finalTime, gravity, expectedSpecies, regridOffset, nullptr, profile, uv);
    } catch (...) {
        failure = std::current_exception();
    }
    // Cancelling all streams can suspend on HPX. Leave the handler first.
    if constexpr (!std::is_void_v<UV>)
        if (uv) uv->cancelLightRead();
    if (stream) stream->cancelRead();
    if constexpr (staged) mesh.cancelGasRead();
    std::rethrow_exception(failure);
}

}    // namespace amr
