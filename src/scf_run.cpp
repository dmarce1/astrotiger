#include <array>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>

#include "constants.hpp"
#include "gravity.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "scf.hpp"

namespace problems {
namespace {
    void writeModel(scf::Model const& model, std::string const& mode) {
        std::ofstream out;
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out.open("scf_" + mode + ".csv");
        out << std::setprecision(17)
            << "x,y,z,rho,pressure,enthalpy,vx,vy,vz,star,core,primary_fraction\n";
        int const n = model.width;
        auto const pos = [&](int i) { return (i + 0.5 - n / 2) * model.spacing; };
        std::size_t cell = 0;
        for (int i = 0; i < n; ++i) {
            int const s = model.component(i);
            double const fraction = model.primaryFraction(i);
            for (int j = 0; j < n; ++j) {
                for (int k = 0; k < n; ++k) {
                    double const rho = model.density[cell++];
                    auto const state = model.state(i, j, k);
                    auto const v =
                        rho ? model.velocity(pos(i), pos(j), pos(k)) : std::array<double, 3>{};
                    out << pos(i) << ',' << pos(j) << ',' << pos(k) << ',' << rho << ','
                        << state.pressure << ',' << state.enthalpy << ',' << v[0] << ',' << v[1]
                        << ',' << v[2] << ',' << (rho ? s + 1 : 0) << ',' << state.core << ','
                        << (rho ? fraction : 0) << '\n';
                }
            }
        }
        out.close();
        // Overwrite even for gas-only models so a rerun cannot inherit
        // the previous model's particles.
        out.open("scf_" + mode + "_particles.csv");
        out << "star,mass,softening,x,y,z,vx,vy,vz,ax_rotating\n";
        for (int s = 0; s < 2; ++s) {
            auto const& pt = model.star[s].particle;
            if (!pt.mass)
                continue;
            double const vy = model.omega * (pt.x - model.axis);
            out << s + 1 << ',' << pt.mass << ',' << pt.softening << ',' << pt.x << ",0,0,0," << vy
                << ",0," << pt.acceleration << '\n';
        }
        out.close();
    }
}    // namespace

void runScf(Options const& options) {
    if (options.run.finalTime || !options.checkpoint.restart.empty() || options.output.interval)
        throw std::invalid_argument(
            "SCF is a static initial model without time stepping or restart");
    std::string const mode = options.run.mode.empty() ? "single" : options.run.mode;
    if (mode != "single" && mode != "binary")
        throw std::invalid_argument("SCF mode must be single or binary");
    auto p = options.scf;
    p.binary = mode == "binary";
    gravity::Options g;
    g.order = options.grid.order ? options.grid.order : 4;
    g.degree = options.gravity.multipoleDegree;
    g.gravitationalConstant = getCodeConstants().g;
    g.method = options.gravity.solver;
    int const n = options.grid.cellsPerAxis ? options.grid.cellsPerAxis : 32;
    auto const model = scf::solve(n, options.grid.boxLength, options.initial.totalMass, p, g);
    if (options.output.enabled)
        writeModel(model, mode);
    std::printf("problem=scf mode=%s width=%d iterations=%d defect=%.9g virial_error=%.9g "
                "omega=%.12g axis=%.12g T=%.12g W=%.12g integral_p=%.12g\n",
        mode.c_str(), n, model.iterations, model.defect, model.virialError, model.omega, model.axis,
        model.kinetic, model.binding, model.pressureIntegral);
    if (p.binary)
        std::printf("separation=%.12g L1=%.12g L2=%.12g L3=%.12g contact=%.9g q=%.12g\n",
            model.star[1].center - model.star[0].center, model.l1.x, model.l2.x, model.l3.x,
            p.contact, model.star[1].mass / model.star[0].mass);
    for (int s = 0; s < (p.binary ? 2 : 1); ++s) {
        auto const& a = model.star[s];
        auto const& pt = a.particle;
        if (pt.mass)
            std::printf("star=%d particle_mass=%.12g particle_softening=%.12g particle_x=%.12g "
                        "particle_vy=%.12g particle_ax_rotating=%.12g gas_mass=%.12g "
                        "gravitational_virial=%.12g\n",
                s + 1, pt.mass, pt.softening, pt.x, model.omega * (pt.x - model.axis),
                pt.acceleration, a.mass - pt.mass, model.virial);
        if (a.flow)
            std::printf("star=%d mesa_reference_spin=%.12g gas_spin=%.12g excised_spin=%.12g "
                        "flow_force=%.9g flow_divergence=%.9g\n",
                s + 1, a.referenceSpin, a.spin, a.unresolvedSpin, a.forceError, a.fluxError);
        if (a.eos.mesa)
            std::printf("star=%d mesa_profile=%s mesa_core_radius=%.12g "
                        "mesa_density_scale=%.12g mesa_enthalpy_scale=%.12g\n",
                s + 1, p.star[s].mesaProfile.c_str(), p.star[s].mesaCoreRadius,
                a.eos.mesaDensityScale(), a.eos.mesaEnthalpyScale());
        std::printf("star=%d mass=%.12g core_mass=%.12g center=%.12g C=%.12g "
                    "amplitude=%.12g interface_h=%.12g\n",
            s + 1, a.mass, a.coreMass, a.center, a.constant, a.eos.amplitude, a.eos.interfaceH);
    }
}

}    // namespace problems
