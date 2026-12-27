#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <iomanip>
#include <limits>
#include <numbers>
#include <ostream>
#include <random>
#include <stdexcept>
#include <string_view>
#include <vector>

#include "grrad_diffusion.hpp"
#include "grrad_fld.hpp"
#include "grrad_run.hpp"
#include "grrad_transport.hpp"

namespace grrad {
namespace {
constexpr double wave = 2 * std::numbers::pi;

// A smooth, periodic static gravitational field. The lapse and proper cell
// size vary independently. No Einstein constraints are assumed for this test.
fo_ccz4::AdmData background(double x) {
    fo_ccz4::AdmData adm;
    adm.lapse = 1 + 0.1 * std::sin(wave * x);
    adm.dLapse[0] = 0.1 * wave * std::cos(wave * x);
    adm.spatial[0] = 1.2 + 0.15 * std::cos(wave * x);
    adm.dSpatial[0][0] = -0.15 * wave * std::sin(wave * x);
    return adm;
}

double pulse(double x) {
    return 0.02 + 0.05 * std::exp(-60 * (1 - std::cos(wave * (x - 0.3))));
}

struct Report {
    std::size_t steps{};
    double time{}, energy{}, minimum = std::numeric_limits<double>::infinity();

    double step(double maximum, double target) {
        double const dt = std::min(maximum, target - time);
        if (!(dt > 0 && time + dt > time)) {
            throw std::runtime_error("GR radiation timestep underflow");
        }
        time = dt == target - time ? target : time + dt;
        ++steps;
        return dt;
    }

    void sample(std::ostream *out, double x, double volume, Moments const &m, int band = -1) {
        if (!(m.energy >= 0 && std::isfinite(m.energy))) {
            throw std::domain_error("Nonphysical GR radiation profile");
        }
        minimum = std::min(minimum, m.energy);
        energy += volume * m.energy;
        if (out) {
            *out << x << ',' << m.energy << ',' << m.flux[0] << ',' << m.flux[1] << ','
                 << m.flux[2] << ',' << m.pressure[0][0];
            if (band >= 0) {
                *out << ',' << band;
            }
            *out << '\n';
        }
    }
};

Report moments(int degree, bool pn, bool spectral, std::size_t n, double stop, std::ostream *out) {
    Transport tr(degree, pn, std::max(10, degree + 2));
    double const dx = 1. / n;
    Shape const shape{n, 1, 1};
    Vec const spacing{dx, 0, 0};
    std::size_t const nf = tr.fields();
    std::array<radiation::FrequencyGroup, 3> const groups{{
        {1,0,0}, {2,0,0}, {std::numeric_limits<double>::infinity(),0,0}}};
    std::size_t const bands = spectral ? groups.size() : 1;
    std::size_t const width = bands * nf;
    bool const coupled = degree > 0 && !spectral;
    std::vector<Cell> cells(coupled ? n : 0), next(cells.size());
    std::vector<fo_ccz4::State> geometry(coupled ? 0 : n);
    std::vector<double> u(n * width), updated(u.size());
    Opacity const opacity{1, 1.5, 1, 1.4};
    Material const medium{{0.25, 0, 0}, 0, 0, 0};
    auto const metric = [&](std::size_t i) -> fo_ccz4::State const & {
        return coupled ? cells[i].geometry : geometry[i];
    };
    for (std::size_t i = 0; i < n; ++i) {
        double const x = (i + 0.5) * dx;
        auto const g = fo_ccz4::fromAdm(background(x));
        Frame const frame(g);
        if (coupled) {
            cells[i].geometry = g;
            cells[i].gas = valencia::fromPrimitive(g, {1, frame.toCoord(medium.velocity), 0.3},
                opacity.gamma);
        } else {
            geometry[i] = g;
        }
        for (std::size_t b = 0; b < bands; ++b) {
            double const weight = spectral ? (b == 1 ? 0.8 : 0.1) : 1;
            tr.isotropic(frame, weight * pulse(x), std::span(u).subspan(i * width + b * nf, nf));
        }
    }
    Report report;
    while (report.time < stop) {
        double const dt = report.step(0.32 * dx, stop);
        if (coupled) {
            advanceCoupled(tr, shape, spacing, dt, cells, u, next, updated, opacity);
            cells.swap(next);
        } else {
            tr.advance(shape, spacing, dt, geometry, u, updated, {&medium, 1},
                std::span(groups).first(spectral ? groups.size() : 0));
        }
        u.swap(updated);
    }
    std::vector<double> rate(nf);
    if (out && spectral) {
        *out << "x,E,Fx,Fy,Fz,Pxx,band\n";
    } else if (out) {
        *out << "x,E,Fx,Fy,Fz,Pxx\n";
    }
    for (std::size_t i = 0; i < n; ++i) {
        Frame const frame(metric(i));
        for (std::size_t b = 0; b < bands; ++b) {
            auto const m = tr.evaluate(frame, std::span(u).subspan(i * width + b * nf, nf),
                rate, {}, medium);
            report.sample(out, (i + 0.5) * dx, frame.volume * dx, m, spectral ? int(b) : -1);
        }
    }
    return report;
}

Report diffusionPulse(std::size_t n, double stop, std::ostream *out) {
    double constexpr opacity = 12;
    double const dx = 1. / n;
    std::vector<double> u(n);
    std::vector<fo_ccz4::State> geometry(n);
    Material const stationary{{}, 0, opacity, 0};
    for (std::size_t i = 0; i < n; ++i) {
        u[i] = pulse((i + 0.5) * dx);
        geometry[i] = fo_ccz4::fromAdm(background((i + 0.5) * dx));
    }
    auto const closure = [](Frame const &frame, double j, double gradient) {
        return diffusion(frame, j, {}, stationaryGradient(frame, {gradient, 0, 0}), opacity);
    };
    Report report;
    while (report.time < stop) {
        double const dt = report.step(0.3 * dx, stop);
        implicitDiffusion({n, 1, 1}, {dx, 0, 0}, dt, geometry, {&stationary, 1}, u);
    }
    if (out) {
        *out << "x,E,Fx,Fy,Fz,Pxx\n";
    }
    for (std::size_t i = 0; i < n; ++i) {
        double const x = (i + 0.5) * dx;
        Frame const frame(background(x));
        double const gradient = (u[(i + 1) % n] - u[(i + n - 1) % n]) / (2 * dx);
        report.sample(out, x, frame.volume * dx, closure(frame, u[i], gradient));
    }
    return report;
}

Report photon(std::size_t n, double stop, std::ostream *out) {
    PacketMetric const metric = [](double, Vec const &x) { return Frame(background(x[0])); };
    Packet packet{{0.25, 0, 0}, {}};
    Frame const start = metric(0, packet.position);
    packet.momentum = start.lower({0.8, 0.6, 0});
    if (out) {
        *out << "time,x,y,z,frequency,killing_energy\n";
    }
    Report report;
    for (;;) {
        Frame const frame = metric(report.time, packet.position);
        auto const p = packetMomentum(frame, packet);
        report.minimum = std::min(report.minimum, p.energy);
        report.energy = frame.adm.lapse * p.energy - dot(frame.adm.shift, packet.momentum);
        if (out) {
            *out << report.time << ',' << packet.position[0] << ',' << packet.position[1] << ','
                 << packet.position[2] << ',' << p.energy << ',' << report.energy << '\n';
        }
        if (report.time >= stop) {
            return report;
        }
        double const t = report.time;
        double const dt = report.step(0.25 / n, stop);
        advancePacket(packet, metric, t, dt, {}, 0, 0, 1, 0.5, 0.5);
    }
}

Report hybrid(std::size_t n, double stop, std::ostream *out) {
    // A stationary thick cell with a moving scattering layer to its right.
    // The interface is fixed in the coordinates, with proper width 1/n
    // up to the local metric factor. Use the same seed on every replay.
    PacketMetric const metric = [](double, Vec const &x) { return Frame(background(x[0])); };
    HybridLayer layer;
    layer.face = {0.5, 0, 0};
    layer.width = 1. / n;
    layer.opacity = 10 * n;
    layer.stream = {{-0.2, 0, 0}, 0, 6, 0};
    double j = 1;
    std::mt19937_64 random(42);
    std::vector<Packet> census;
    Frame const face = metric(0, layer.face);
    if (out) {
        *out << "time,J,packets,packet_energy,admissions,scatterings\n";
    }
    Report report;
    report.minimum = j;
    report.energy = j * layer.width * face.volume;
    while (report.time < stop) {
        double const t = report.time;
        double const dt = report.step(0.25 / n, stop);
        auto result = advanceHybrid(census, j, layer, metric, t, dt, random);
        j = result.J;
        census.swap(result.census);
        double energy = 0;
        for (auto const &p : census) {
            energy += packetMomentum(metric(report.time, p.position), p).energy;
        }
        report.minimum = std::min(report.minimum, j);
        report.energy = j * layer.width * face.volume + energy;
        if (out) {
            *out << report.time << ',' << j << ',' << census.size() << ',' << energy << ','
                 << result.admissions << ',' << result.scatterings << '\n';
        }
    }
    return report;
}

} // namespace

void run(std::string_view mode, std::size_t cells, double finalTime, std::ostream &summary,
    std::ostream *profile) {
    if (cells < 4 || cells > 65536 || !(std::isfinite(finalTime) && finalTime >= 0)) {
        throw std::invalid_argument("grrad requires 4..65536 cells and a finite nonnegative time");
    }
    if (profile) {
        *profile << std::setprecision(17);
    }
    Report result;
    if (mode == "fld") {
        result = diffusionPulse(cells, finalTime, profile);
    } else if (mode == "mcfld") {
        result = hybrid(cells, finalTime, profile);
    } else if (mode == "packet") {
        result = photon(cells, finalTime, profile);
    } else {
        bool const spectral = mode.starts_with("groups_");
        auto const method = mode.substr(spectral ? 7 : 0);
        bool const pn = method.starts_with('p');
        if (method.size() < 2 || (!pn && !method.starts_with('m'))) {
            throw std::invalid_argument("grrad requires mN, pN, groups_mN, groups_pN, fld, mcfld or packet");
        }
        int degree = -1;
        auto const end = method.data() + method.size();
        auto const parsed = std::from_chars(method.data() + 1, end, degree);
        if (parsed.ec != std::errc{} || parsed.ptr != end || degree < 0 || degree > (pn ? 8 : 4)) {
            throw std::invalid_argument("Unknown grrad angular degree");
        }
        result = moments(degree, pn, spectral, cells, finalTime, profile);
    }
    summary << "grrad mode=" << mode << " steps=" << result.steps << " time=" << result.time
            << " energy=" << result.energy << " minimum=" << result.minimum << '\n';
}

} // namespace grrad
