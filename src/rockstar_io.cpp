#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>

#include "pending_output.hpp"
#include "rockstar.hpp"
#include "rockstar_properties.hpp"

namespace rockstar {
namespace {

struct Output {
    std::string path;
    output_detail::PendingOutput pending;
    std::ofstream file;

    explicit Output(std::string name) : path(std::move(name)), pending(path + ".tmp") {
        file.exceptions(std::ios::badbit | std::ios::failbit);
        file.open(pending.path, std::ios::noreplace);
        pending.owned = true;
        file << std::setprecision(std::numeric_limits<double>::max_digits10);
    }

    void id(std::size_t value) {
        if (value == none)
            file << -1;
        else
            file << value;
    }

    void values(auto const &...args) {
        if (!(detail::isFinite(args) && ...))
            throw std::overflow_error("Nonfinite ROCKSTAR property in " + path);
        ((file << ',' << args), ...);
    }

    void vector(Vector const &v) {
        values(v[0], v[1], v[2]);
    }
};

void writeHalos(Output &out, Catalogue const &catalogue, dark_matter::Snapshot step) {
    out.file << "id,fof,host,n_exclusive,system,time,a,z_snapshot,x,y,z,vx,vy,vz,vx_bulk,vy_bulk,vz_bulk,"
                "mvir,rvir,m200,m500,m2500,vmax,rmax,rvmax,rs,rkly,jx,jy,jz,kinetic,potential,energy,"
                "T_over_abs_U,lambda,lambda_B,xoff,voff,sigma_x,sigma_v,sigma_bulk,b_a,c_a,ax,ay,az,"
                "b_a_500,c_a_500,ax_500,ay_500,az_500\n";
    for (auto const &h : catalogue.halos) {
        out.file << h.id << ',' << h.fof << ',';
        out.id(h.host);
        out.file << ',' << h.count << ',' << int(h.system);
        out.values(step.time, step.expansion.a, 1 / step.expansion.a - 1);
        out.vector(h.center);
        out.vector(h.core);
        out.vector(h.bulk);
        out.values(h.mVir, h.rVir, h.m200, h.m500, h.m2500, h.vMax, h.rMax, h.rVMax, h.rs, h.rkly);
        out.vector(h.angularMomentum);
        out.values(h.kinetic, h.potential, h.kinetic + h.potential,
            h.potential < 0 ? -h.kinetic / h.potential : 0, h.spin, h.spinBullock,
            h.xOffset, h.vOffset, h.sigmaX, h.sigmaV, h.sigmaBulk);
        for (auto const *shape : {&h.shape, &h.shape500}) {
            out.values(shape->bToA, shape->cToA);
            out.vector(shape->axis);
        }
        out.file << '\n';
    }
}

}    // namespace

void Series::publish(std::string const &base, dark_matter::Snapshot step, auto const &rows) {
    if (!settings_.enabled)
        return;
    if (frame_.coldFraction)
        step.expansion.a = frame_.background.initial;
    auto catalogue = find(rows, frame_, step.expansion.a, settings_,
        previous_.member.empty() ? nullptr : &previous_);
    auto const prefix = base + ".rockstar." + std::to_string(step.cycle);
    Output complete(prefix + ".complete");
    Output halos(prefix + ".csv");
    Output members(prefix + ".members.csv");
    Output descendants(prefix + ".descendants.csv");
    writeHalos(halos, catalogue, step);
    members.file << "particle_id,halo_id\n";
    for (std::size_t id = 0; id < catalogue.member.size(); ++id) {
        auto const index = catalogue.member[id];
        if (index != Catalogue::field)
            members.file << id << ',' << catalogue.halos[index].id << '\n';
    }
    descendants.file << "previous_id,descendant_id,overlap\n";
    for (auto const &d : catalogue.descendants) {
        descendants.file << d.previous << ',';
        descendants.id(d.id);
        descendants.file << ',' << d.overlap << '\n';
    }
    auto const &bg = frame_.background;
    auto const convention = haloDensityConvention(bg.omegaLambda, bg.omegaCurvature);
    complete.file << "format_version 1\nunits code\nparticles " << rows.size()
                  << "\nhalos " << catalogue.halos.size() << "\nscale_factor " << step.expansion.a
                  << "\nbox_length " << frame_.length << "\nparticle_mass total_matter"
                  << "\nvirial_density " << virialDensityLabel(convention)
                  << "\nso_density_reference " << soDensityReferenceLabel(convention)
                  << "\nlinking_length_spacings " << settings_.linkingLength
                  << "\nsupport_spacings " << settings_.softening << '\n';
    // Keep an existing catalogue intact on any write/close failure. If
    // publication itself fails, no marker may certify a mix of two epochs.
    for (auto *out : {&halos, &members, &descendants, &complete})
        out->file.close();
    std::filesystem::remove(complete.path);
    for (auto *out : {&halos, &members, &descendants, &complete})
        out->pending.publish(out->path);
    if (catalogue.halos.empty()) {
        previous_ = {};
    } else {
        previous_.halos = std::move(catalogue.halos);
        previous_.member = std::move(catalogue.member);
    }
}

void Series::write(std::string const &base, dark_matter::Snapshot step,
    std::span<dark_matter::Particle const> particles) {
    publish(base, step, particles);
}

void Series::write(std::string const &base, dark_matter::Snapshot step,
    dark_matter::ParticleBlock const &particles) {
    publish(base, step, particles);
}

void Series::begin(std::size_t count) {
    if (settings_.enabled) {
        buffer_.resize(count);
        next_ = 0;
    }
}

void Series::append(std::span<dark_matter::Particle const> rows) {
    if (settings_.enabled) {
        if (rows.size() > buffer_.size() - next_)
            throw std::logic_error("Extra ROCKSTAR particle rows");
        for (auto const &p : rows)
            buffer_.put(next_++, p);
    }
}

void Series::finish(std::string const &base, dark_matter::Snapshot step) {
    if (settings_.enabled) {
        if (next_ != buffer_.size())
            throw std::logic_error("Missing ROCKSTAR particle rows");
        publish(base, step, buffer_);
        buffer_ = {};
        next_ = 0;
    }
}

}    // namespace rockstar
