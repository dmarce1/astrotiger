#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <exception>
#include <iomanip>
#include <limits>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/serialization/string.hpp>

#include "grrad_case.hpp"
#ifdef GRRAD_CUDA
#include "grrad_cuda_packets.hpp"
#endif
#include "grrad_parallel.hpp"
#include "grrad_run.hpp"

namespace grrad::detail {

void packets(Parallel const &, bool, double, std::ostream &, std::ostream *);

struct Output {
    std::string summary, rows;
    void serialize(auto &ar, unsigned) { ar & summary & rows; }
};

namespace {

Report moments(Parallel const &p, int degree, bool pn, bool spectral, double stop, std::ostream *out) {
    Transport tr(degree, pn, std::max(10, degree + 2));
    double const dx = 1. / p.shape()[0];
    std::array<radiation::FrequencyGroup, 3> const bands{{
        {1, 0, 0}, {2, 0, 0}, {std::numeric_limits<double>::infinity(), 0, 0}}};
    auto const groups = std::span(bands).first(spectral ? bands.size() : 0);
    std::size_t const n = p.size(), nf = tr.fields(), width = spectral ? 3 * nf : nf;
    bool const coupled = !spectral && degree > 0;
    std::vector<Cell> cells(coupled ? n : 0), next(cells.size());
    std::vector<fo_ccz4::State> geometry(coupled ? 0 : n);
    std::vector<double> u(n * width), updated(u.size());
    Opacity const opacity{1, 1.5, 1, 1.4};
    Material const medium{{0.25, 0, 0}, 0, 0, 0};
    auto const position = [&](std::size_t i) { return (p.offset() + i + 0.5) * dx; };
    auto const metric = [&](std::size_t i) -> fo_ccz4::State & {
        return coupled ? cells[i].geometry : geometry[i];
    };
    p.checked([&] {
        for (std::size_t i = 0; i < n; ++i) {
            double const x = position(i);
            auto &g = metric(i);
            g = fo_ccz4::fromAdm(background(x));
            Frame const frame(g);
            if (coupled) {
                cells[i].gas = valencia::fromPrimitive(g, {1, frame.toCoord(medium.velocity), 0.3},
                    opacity.gamma);
            }
            for (std::size_t b = 0; b < width / nf; ++b) {
                double const w = spectral ? (b == 1 ? 0.8 : 0.1) : 1;
                tr.isotropic(frame, w * pulse(x), std::span(u).subspan(i * width + b * nf, nf));
            }
        }
    });
    Report report;
    while (report.time < stop) {
        double const dt = report.step(0.32 * dx, stop);
        if (coupled) {
            p.advanceCoupled(tr, {dx, 0, 0}, dt, cells, u, next, updated, opacity);
            cells.swap(next);
        } else {
            p.advance(tr, {dx, 0, 0}, dt, geometry, u, updated, {&medium, 1}, groups);
        }
        u.swap(updated);
    }
    p.checked([&] {
        if (out && !p.rank()) *out << "x,E,Fx,Fy,Fz,Pxx" << (spectral ? ",band\n" : "\n");
        std::vector<double> source(nf);
        for (std::size_t i = 0; i < n; ++i) {
            Frame const frame(metric(i));
            for (std::size_t b = 0; b < width / nf; ++b) {
                auto const m = tr.evaluate(frame, std::span(u).subspan(i * width + b * nf, nf),
                    source, {}, medium);
                report.sample(out, position(i), frame.volume * dx, m, spectral ? int(b) : -1);
            }
        }
    });
    return report;
}

Report fld(Parallel const &p, double stop, std::ostream *out) {
    double const dx = 1. / p.shape()[0];
    std::vector<double> energy(p.size());
    std::vector<fo_ccz4::State> geometry(p.size());
    auto const position = [&](std::size_t i) { return (p.offset() + i + 0.5) * dx; };
    for (std::size_t i = 0; i < p.size(); ++i) {
        energy[i] = pulse(position(i));
        geometry[i] = fo_ccz4::fromAdm(background(position(i)));
    }
    Material const mat{{}, 0, 12, 0};
    Report report;
    while (report.time < stop) {
        double const dt = report.step(0.3 * dx, stop);
        p.implicitDiffusion({dx, 0, 0}, dt, geometry, {&mat, 1}, energy);
    }
    auto const halo = p.faces({energy.front(), energy.back()});
    p.checked([&] {
        if (out && !p.rank()) *out << "x,E,Fx,Fy,Fz,Pxx\n";
        std::vector<Frame> frames;
        frames.reserve(p.size());
        std::vector<Moments> moments(p.size());
#ifdef GRRAD_CUDA
        std::vector<gpu::DiffusionCell> batch;
#endif
        for (std::size_t i = 0; i < p.size(); ++i) {
            auto const &frame = frames.emplace_back(background(position(i)));
            double const right = i + 1 == p.size() ? halo[1] : energy[i + 1];
            double const left = i ? energy[i - 1] : halo[0];
            auto const gradient = stationaryGradient(frame, {(right - left) / (2 * dx), 0, 0});
#ifdef GRRAD_CUDA
            if (p.device()) {
                batch.push_back({energy[i], {}, gradient, mat.scattering});
                continue;
            }
#endif
            moments[i] = diffusion(frame, energy[i], {}, gradient, mat.scattering);
        }
#ifdef GRRAD_CUDA
        if (p.device()) gpu::diffusionBatch(frames, batch, moments);
#endif
        for (std::size_t i = 0; i < p.size(); ++i) {
            report.sample(out, position(i), frames[i].volume * dx, moments[i]);
        }
    });
    return report;
}

} // namespace

Output solve(std::string mode, std::size_t cells, double stop, bool write, bool distributed, bool gpu) {
    if (cells < 4 || cells > 65536 || !(stop >= 0 && std::isfinite(stop))) {
        throw std::invalid_argument("Invalid GR radiation extent or stop time");
    }
    Parallel const p({cells, 1, 1}, distributed, gpu);
    std::ostringstream summary, csv;
    csv << std::setprecision(17);
    auto *out = write ? &csv : nullptr;
    if (mode == "packet" || mode == "mcfld") {
        packets(p, mode == "mcfld", stop, summary, out);
    } else {
        Report result;
        if (mode == "fld") {
            result = fld(p, stop, out);
        } else {
            auto const method = parseMode(mode);
            result = moments(p, method.degree, method.pn, method.spectral, stop, out);
        }
        Parallel::Vote v{};
        v[0] = -result.minimum;
        v[4] = result.energy;
        auto const values = p.reduce(v);
        if (!p.rank()) {
            summary << "grrad mode=" << mode << " steps=" << result.steps << " time=" << result.time
                    << " energy=" << values[4] << " minimum=" << -values[0] << '\n';
        }
    }
    return {std::move(summary).str(), std::move(csv).str()};
}

} // namespace grrad::detail

HPX_PLAIN_ACTION(grrad::detail::solve, grradSolveAction);

namespace grrad {

void runParallel(std::string_view mode, std::size_t cells, double finalTime, std::ostream &summary,
    std::ostream *profile, bool distributed, bool cuda) {
    std::vector<hpx::future<detail::Output>> jobs;
    if (distributed) {
        auto const sites = hpx::find_all_localities();
        if (sites.size() < 2) throw std::invalid_argument("Expected multiple HPX localities");
        jobs.resize(sites.size());
        for (auto const &site : sites) {
            jobs.at(hpx::naming::get_locality_id_from_id(site)) =
                hpx::async<grradSolveAction>(site, std::string(mode), cells, finalTime,
                    profile != nullptr, true, cuda);
        }
    } else {
        jobs.push_back(hpx::make_ready_future(detail::solve(std::string(mode), cells,
            finalTime, profile != nullptr, false, cuda)));
    }
    // Drain every action, even when the console stream or a locality failed.
    std::exception_ptr failure;
    for (auto &job : jobs) {
        try {
            auto result = job.get();
            if (!failure) {
                summary << result.summary;
                if (profile) *profile << result.rows;
            }
        } catch (...) {
            if (!failure) failure = std::current_exception();
        }
    }
    if (failure) std::rethrow_exception(failure);
}

} // namespace grrad
