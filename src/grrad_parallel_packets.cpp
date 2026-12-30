#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <limits>
#include <ostream>
#include <random>
#include <stdexcept>
#include <vector>

#include "grrad_case.hpp"
#ifdef GRRAD_CUDA
#include "grrad_cuda_packets.hpp"
#endif
#include "grrad_parallel.hpp"

namespace grrad::detail {
namespace {

using Vote = Parallel::Vote;

// As in Foucart et al. (2021), section 2.9, the spatial owner follows
// the ray across cells. HPX moves only the packet, with unwrapped x.
Report trace(Parallel const &domain, PacketMetric const &metric, double stop, std::ostream *out) {
    std::size_t const n = domain.shape()[0];
    auto owner = domain.owner(n / 4);
    std::vector<Packet> local;
    Report report;
    auto advance = &grrad::advancePacket;
#ifdef GRRAD_CUDA
    if (domain.device()) {
        advance = &gpu::advancePacket;
    }
#endif

    auto observe = [&](Vote &v) {
        if (local.size() > 1) {
            throw std::runtime_error("duplicate GR photon after migration");
        }
        if (local.empty()) {
            std::fill_n(v.begin(), 4, std::numeric_limits<double>::lowest());
            return;
        }
        auto const &p = local.front();
        // Reject NaN on the owning site before the maximum can mask it.
        if (!std::isfinite(p.position[0])) {
            throw std::invalid_argument("Invalid GR packet coordinate");
        }
        Frame const frame = metric(report.time, p.position);
        double const e = packetMomentum(frame, p).energy;
        std::copy_n(p.position.begin(), 3, v.begin());
        v[3] = e;
        v[4] = frame.adm.lapse * e - dot(frame.adm.shift, p.momentum);
        v[5] = 1;
    };

    Vote v{};
    Vote sample = domain.checked([&] {
        if (domain.rank() == owner) {
            Packet p{{.25, 0, 0}, {}};
            p.momentum = metric(0, p.position).lower({.8, .6, 0});
            local.push_back(p);
        }
        if (out) {
            *out << "time,x,y,z,frequency,killing_energy\n";
        }
        observe(v);
    }, v);

    auto record = [&] {
        if (sample[5] != 1) {
            throw std::runtime_error("GR photon ownership failed");
        }
        report.minimum = std::min(report.minimum, sample[3]);
        report.energy = sample[4];
        if (out) {
            *out << report.time << ',' << sample[0] << ',' << sample[1] << ','
                 << sample[2] << ',' << sample[3] << ',' << sample[4] << '\n';
        }
    };
    while (report.time < stop) {
        // Combine endpoint observables with the success vote before routing.
        v = {};
        sample = domain.checked([&] {
            record();
            double const t = report.time;
            double const dt = report.step(.25 / n, stop);
            if (!local.empty()) {
                advance(local.front(), metric, t, dt, {}, 0, 0, 1, .5, .5);
            }
            observe(v);
        }, v);
        if (domain.sites() > 1) {
            // The endpoint vote gives every site the same unwrapped x.
            auto const next = domain.packetOwner(sample[0]);
            if (next != owner) {
                domain.migrate(local, 1);
                owner = next;
            }
        }
    }
    domain.checked(record);
    return report;
}

Report layerRun(Parallel const &domain, PacketMetric const &metric, double stop,
    std::ostream *out) {
    std::size_t const n = domain.shape()[0];
    HybridLayer layer;
    layer.face = {.5, 0, 0};
    layer.width = 1. / n;
    layer.opacity = 10 * n;
    layer.stream = {{-.2, 0, 0}, 0, 6, 0};
    double J = 1, volume = 0;
    Report report;
    std::vector<Packet> census;
    std::mt19937_64 rng(42 + domain.rank());

    Vote initial{};
    bool const writing = domain.checked([&] {
        volume = metric(0, layer.face).volume;
        report.minimum = J;
        report.energy = J * layer.width * volume;
        if (out) {
            initial[0] = 1;
            *out << "time,J,packets,packet_energy,admissions,scatterings\n";
        }
    }, initial)[0] != 0;

    // The layer and background are prescribed everywhere. Rotate the one
    // emitter to share histories and keep each existing packet on its site.
    // A single site retains the serial seed and order. Distinct site counts
    // use distinct random histories, so replay with the same site count.
    while (report.time < stop) {
        std::size_t const emitter = report.steps % domain.sites();
        double const t = report.time;
        double const dt = report.step(.25 / n, stop);
        auto result = domain.hybrid(census, J, layer, metric, t, dt, rng, emitter);
        J = result.J;
        census.swap(result.census);
        report.minimum = std::min(report.minimum, J);

        // Without a profile we only need the final census energy. A run
        // with a profile also needs two integer event totals per step.
        if (writing || report.time >= stop) {
            Vote local{};
            auto const totals = domain.checked([&] {
                for (auto const &p : census) {
                    local[4] += packetMomentum(metric(report.time, p.position), p).energy;
                }
                local[5] = static_cast<double>(census.size());
            }, local);
            report.energy = J * layer.width * volume + totals[4];
            if (writing) {
                Vote events{};
                events[4] = static_cast<double>(result.admissions);
                events[5] = static_cast<double>(result.scatterings);
                auto const counts = domain.reduce(events);
                domain.checked([&] {
                    if (out) {
                        *out << report.time << ',' << J << ',' << std::size_t(totals[5]) << ','
                             << totals[4] << ',' << std::size_t(counts[4]) << ','
                             << std::size_t(counts[5]) << '\n';
                    }
                });
            }
        }
    }
    return report;
}

} // namespace

void packets(Parallel const &domain, bool hybrid, double stop, std::ostream &summary,
    std::ostream *profile) {
    if (domain.rank() != 0) {
        profile = nullptr;
    }
    PacketMetric metric;
    domain.checked([&] {
        if (!(stop >= 0 && std::isfinite(stop))) {
            throw std::invalid_argument("invalid GR packet final time");
        }
        if (profile) {
            *profile << std::setprecision(17);
        }
        metric = [](double, Vec const &x) { return Frame(background(x[0])); };
    });
    Report const report = hybrid ? layerRun(domain, metric, stop, profile) :
                                   trace(domain, metric, stop, profile);
    domain.checked([&] {
        if (domain.rank() == 0) {
            summary << "grrad mode=" << (hybrid ? "mcfld" : "packet")
                    << " steps=" << report.steps << " time=" << report.time
                    << " energy=" << report.energy << " minimum=" << report.minimum << '\n';
        }
    });
}

} // namespace grrad::detail
