// Periodic gas-only magnetic gravity shares the ordinary MHD patch and mode tables.
// The gravitational field is derived from density. Placement belongs to the new
// HPX session and is never a condition on the file.
#pragma once

#include <cmath>
#include <cstddef>
#include <optional>
#include <stdexcept>
#include <string_view>
#include <utility>

#include <H5Cpp.h>

#include "amr_exchange.hpp"
#include "amr_particle_io.hpp"
#include "amr_regrid.hpp"
#include "checkpoint.hpp"
#include "options.hpp"

namespace amr::magnetic_checkpoint {

inline constexpr int standard = 4;
inline constexpr int selfGravity = 18;

// Check the raw on-disk discriminator before mapping either format to the
// common magnetic payload. A restart cannot silently enable or drop gravity.
template <bool writing>
int payload(H5::H5File const &file, int format, bool magnetic, bool gravitating) {
    if constexpr (!writing) {
        if (format != selfGravity &&
            (file.attrExists("mhd_synchronized") || file.attrExists("mhd_solver")))
            throw std::runtime_error("Unexpected magnetic gravity metadata");
    }
    if ((format == selfGravity) != (magnetic && gravitating))
        throw std::runtime_error("Incompatible AMR magnetic gravity checkpoint");
    return format == selfGravity ? standard : format;
}

inline void checkEndpoint(checkpoint::Step step) {
    if (step.cycle < 0 || !std::isfinite(step.time) || step.time < 0 ||
        (step.cycle == 0) != (step.time == 0))
        throw std::runtime_error("Inconsistent AMR magnetic gravity endpoint");
}

// The same restrictions apply to a fresh initial condition and to both
// directions of file transfer. Never discard particle or boundary settings
// just because the gas-only field constructor needs only L and G.
template <class Mesh>
void validateConfiguration(Mesh const &mesh, GravityCheckpoint const &field) {
    auto const &opt = getOptions();
    auto const &g = opt.gravity;
    auto const &h = opt.hydro;
    if (Mesh::dimensions != 3 || Mesh::order != 3 || g.dimensions != 3 ||
        field.particles || field.stream || field.stars || field.isolated ||
        field.method != gravity::Method::multigrid || g.solver != gravity::Method::multigrid ||
        g.isolated || g.darkMatter || opt.starFormation.enabled ||
        opt.grid.omega.rotating() || opt.grid.scale.enabled() ||
        !(std::isfinite(field.length) && field.length > 0 &&
            std::isfinite(field.constant) && field.constant > 0))
        throw std::invalid_argument("Expected periodic multigrid and 3D magnetic gas");
    if (mesh.magneticDiffusivity() || h.magneticDiffusivity || h.eos != "ideal" ||
        h.species || !h.composition.empty() || opt.reacting() ||
        !(std::isfinite(h.gamma) && h.gamma > 1))
        throw std::invalid_argument("Magnetic gravity requires nonreacting ideal MHD");
    if ((h.integrator != "rk" && h.integrator != "ader") || opt.amr.patchTime ||
        (h.reconstruction != "modal" && !h.weno()) ||
        (h.mhdCleaning != MhdCleaning::ct && h.mhdCleaning != MhdCleaning::glm) ||
        mesh.useCT() != (h.mhdCleaning == MhdCleaning::ct) ||
        (h.mhdSolver != RiemannSolver::hll && h.mhdSolver != RiemannSolver::hlld))
        throw std::invalid_argument("Unsupported magnetic gravity integrator or flux");
}

// The common reader checks the mesh and regrid phase against the occupied
// level span before calling restore.
template <bool writing, class Mesh>
bool transfer(Mesh const &mesh, H5::H5File const &file,
    std::optional<GravityCheckpoint> const &field, auto const &require) {
    using State = typename Mesh::State;
    double const gamma = State::adiabaticIndex();
    if (!(std::isfinite(gamma) && gamma > 1))
        throw std::runtime_error("Invalid AMR MHD gamma");
    require("gamma", gamma);
    bool const ct = mesh.useCT();
    require("mhd_ct", int(ct));
    double const eta = mesh.magneticDiffusivity();
    if constexpr (!writing) {
        if (file.attrExists("magnetic_diffusivity") != (eta > 0))
            throw std::runtime_error("Incompatible magnetic diffusivity");
    }
    if (eta) require("magnetic_diffusivity", eta);
    if (!field) return ct;

    validateConfiguration(mesh, *field);
    auto const &h = getOptions().hydro;
    // No pre-OctoII versions of this format or optional gravity defaults.
    if constexpr (!writing) {
        // Reject arbitrary isotope/EOS suffixes as well as fixed names, even
        // when a corrupt file has lost the leading model discriminator.
        auto const foreign = [](hid_t, char const *key, H5A_info_t const *, void *) -> herr_t {
            std::string_view const name(key);
            return name == "astro" "tiger_amr_version" || name == "srhd" ||
                name == "pressure_switch" || name == "update_switch" || name == "diode" ||
                name.starts_with("helmholtz_") || name.starts_with("burn_") ||
                name.starts_with("omega_") || name.starts_with("scale_");
        };
        if (H5Aiterate2(file.getId(), H5_INDEX_NAME, H5_ITER_NATIVE, nullptr, foreign, nullptr) != 0)
            throw std::runtime_error("Incompatible magnetic gravity EOS or frame");
    }
    require("gravity_box_length", field->length);
    require("gravity_constant", field->constant);
    require("gravity_solver", int(field->method));
    require("gravity_isolated", 0);
    require("mhd_synchronized", 1);
    require("mhd_solver", int(h.mhdSolver));
    require("ader", int(h.integrator == "ader"));
    require("weno", int(h.weno()));
    return ct;
}

// Construct directly in its final storage. Field holds a reference to mesh_.
// Replacing a live session by a unique_ptr swap publishes the entire endpoint
// only after HDF5, CT projection and the new Poisson solve have all succeeded.
template <class Field>
class Session {
    using Mesh = typename Field::Mesh;

    GravityCheckpoint const config_;
    Mesh mesh_;
    int phase_ = 0;
    checkpoint::Step step_;
    RegridSchedule schedule_;
    Field field_;
    bool synchronized_ = true;

    checkpoint::Step prepare(auto const &initialize) {
        validateConfiguration(mesh_, config_);
        auto const step = initialize(mesh_, config_, phase_);
        checkEndpoint(step);
        return step;
    }

    RegridSchedule restoredSchedule() const {
        RegridSchedule const schedule(getOptions().amr, mesh_, phase_);
        if (phase_ < 0 || phase_ > step_.cycle || schedule.offset() != phase_)
            throw std::runtime_error("Invalid restored magnetic regrid phase");
        return schedule;
    }

    void requireEndpoint() const {
        if (!synchronized_)
            throw std::logic_error("Magnetic gravity step is not synchronized");
    }

    void checkRecovery() const {
        // External restart data. The multigrid solve uses a relative 1e-11
        // tolerance. Never install an incomplete or nonfinite reconstruction.
        double const r = field_.residual();
        if (!(r >= 0 && r <= 1.e-11 && std::isfinite(field_.potentialEnergy())))
            throw std::runtime_error("Invalid magnetic gravity restart solve");
        for (std::size_t p = 0; p < mesh_.size(); ++p)
            for (int i = 0; i < mesh_.region(p).box.volume(); ++i) {
                if (!std::isfinite(field_.potential(p, i)))
                    throw std::runtime_error("Invalid restart potential");
                for (double g : field_.acceleration(p, i))
                    if (!std::isfinite(g))
                        throw std::runtime_error("Invalid restart acceleration");
            }
    }

public:
    // The initializer fills only the private mesh and phase, returning the
    // physical clock. No owner map or gravitational kick is loaded.
    template <class Initialize, class... Args>
    Session(GravityCheckpoint const &config, Initialize const &initialize, Args &&...args)
      : config_(config)
      , mesh_(std::forward<Args>(args)...)
      , step_(prepare(initialize))
      , schedule_(restoredSchedule())
      , field_(mesh_, config_.length, config_.constant) {
        checkRecovery();
    }

    Session(Session const &) = delete;
    Session &operator=(Session const &) = delete;

    Mesh const &mesh() const { return mesh_; }
    Field const &field() const { return field_; }
    checkpoint::Step clock() const { return step_; }
    int phase() const { return phase_; }

    void save(auto const &write) const {
        requireEndpoint();
        write(mesh_, step_, config_, phase_);
    }

    // An exception during a kick, transport, field update or regrid leaves
    // this session ineligible for publication. Internal retries stay inside
    // advance and expose only their final accepted interval.
    double advance(double end, auto const &regrid, typename Mesh::CTChecks *audit = nullptr) {
        requireEndpoint();
        auto const &amr = getOptions().amr;
        auto const mode = amr.subcycle ? TimeStepping::subcycle : TimeStepping::synchronized;
        int const cycle = checkpoint::nextCycle(step_.cycle);
        synchronized_ = false;
        double const dt = field_.advance(step_.time, end, mode, audit);
        double const time = dt == end - step_.time ? end : step_.time + dt;
        if (schedule_.due(cycle) && regrid(field_, std::as_const(mesh_), time)) {
            schedule_ = RegridSchedule(amr, mesh_, cycle);
            phase_ = schedule_.offset();
        }
        step_ = {cycle, time};
        synchronized_ = true;
        return dt;
    }
};

}    // namespace amr::magnetic_checkpoint
