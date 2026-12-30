#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <span>
#include <stdexcept>
#include <string_view>

#include "flow.hpp"
#include "front.hpp"

namespace shell {

void require(bool condition, char const *reason) {
    if (!condition)
        throw std::runtime_error(reason);
}

struct Passage {
    double position = 0, enclosed = 0, upstream = 0, sound = 0, heat = 0;
    detonation::Probe sample{};
    double rate = 0, centerPressure = 0;
    bool fresh = false;
};

struct Record {
    std::array<Passage, 4> probes{};
    int count = 0;
    double incoming = 0, focus = 0, peak = 0, peakTime = 0, reach = 0;
    bool launched = false;
    detonation::Assessment result{};
};

// Track the basal 2 P0 crossing in He. The outward shock in the core
// sees already compressed, moving fuel. Search for an outward pressure
// drop with converging velocities inside the original drive shell.
int locate(Flow const &s, Record &history, double &position) {
    auto const &p = s.p;
    double const p0 = s.layer(0).pressure;
    auto const &center = s.at(0);
    if (p.core) {
        if (!history.incoming) {
            for (int i = 0; i < s.size() && s.col(i).center() < 10 * p.scale; ++i)
                if (s.at(i).gas.pressure > 1.05 * p0 && s.at(i).v(0) < 0) {
                    history.incoming = s.time;
                    break;
                }
        }
        if (!history.focus && history.incoming && center.gas.pressure > 2 * p0)
            history.focus = s.time;
        if (!history.focus)
            return -1;
        if (center.gas.pressure > history.peak) {
            history.peak = center.gas.pressure;
            history.peakTime = s.time;
        }
    }
    for (int i = s.size() - 2; i >= 0; --i) {
        auto const &a = s.at(i), &b = s.at(i + 1);
        double const l = a.gas.pressure, r = b.gas.pressure;
        if (!p.core && l > 2 * p0 && r <= 2 * p0) {
            position = std::lerp(s.col(i).center(), s.col(i + 1).center(), (l - 2 * p0) / (l - r));
            return i;
        }
        if (p.core && s.col(i).hi < 14 * p.scale && l > 1.10 * r && a.v(0) > b.v(0)) {
            position = s.col(i).hi;
            if (position <= 2 * p.scale)
                history.launched = true;
            if (history.launched && position <= history.reach + 4 * s.dx)
                return i;
        }
    }
    return -1;
}

Passage measure(Flow const &s, int front, double position, Passage const *prev, bool verbose) {
    auto const &p = s.p;
    auto const fuel = p.core ? detonation::isotope(6, 12) : detonation::isotope(2, 4);
    double const x0 = p.core ? 0.5 : p.helium;
    int upstream = front + 1;
    while (upstream + 1 < s.size() &&
        s.col(upstream).center() < position + std::min(p.n, 3) * s.dx)
        ++upstream;
    auto const &ahead = s.at(upstream);
    Passage out;
    out.centerPressure = s.at(0).gas.pressure;
    out.fresh = ahead.seed < 0.01 && ahead.x[fuel] > 0.95 * x0 && ahead.heat < 1.e16;
    double const metric = p.core ? 1 : s.layer(0).r / p.base;
    out.position = position * metric;
    out.upstream = ahead.v(0);
    out.sound = ahead.gas.sound;
    out.heat = s.source;
    auto &z = out.sample;
    z.time = s.time;
    z.front = out.position;
    z.lag = out.position;
    double mass = 0;
    for (int i = 0; i < s.size(); ++i) {
        auto const &a = s.at(i);
        double const behind = position - s.col(i).center();
        double const dm = s.volume(i, 0) * a.rho();
        if (p.core && i <= front)
            out.enclosed += dm;
        if (std::abs(behind) < 4 * s.dx && i + 1 < s.size()) {
            auto const &b = s.at(i + 1);
            z.compressed |= a.gas.pressure > b.gas.pressure &&
                detonation::shock(a.gas.pressure, b.gas.pressure, a.v(0), b.v(0));
        }
        if (behind < 0 || behind > 1.5 * p.scale)
            continue;
        if (a.seed < 0.01)
            out.rate = std::max(out.rate, a.rate);
        if (a.seed < 0.01 && a.heat > 1.e17 && a.x[fuel] < (p.core ? 0.5 : 0.75) * x0)
            z.lag = std::min(z.lag, behind * metric);
        if (behind < 0.5 * p.scale)
            continue;
        mass += dm;
        z.original += dm * a.seed;
        z.specific += dm * a.heat;
        for (std::size_t k = 0; k < a.x.size(); ++k)
            z.ash[k] += dm * a.x[k];
    }
    require(mass > 0, "No downstream band");
    z.specific /= mass;
    z.original /= mass;
    for (double &x : z.ash)
        x /= mass;
    if (!p.core)
        out.enclosed = s.columnMass * position;
    if (prev) {
        double const swept = out.enclosed - prev->enclosed;
        double const travel = out.position - prev->position -
            0.5 * (out.upstream + prev->upstream) * (s.time - prev->sample.time);
        if (swept > 0 && travel > 0) {
            // Convert each interval to an equivalent planar column. Thus
            // assess() tests exactly delta Q / delta M, also in spherical flow.
            z.front = prev->sample.front + travel;
            z.heat = prev->sample.heat + (out.heat - prev->heat) * p.rho * travel / swept;
        } else {
            out.fresh = false;
            z.front = prev->sample.front + out.position - prev->position;
            z.heat = prev->sample.heat;
        }
    }
    if (verbose)
        std::cout << "probe t=" << s.time << " x=" << out.position << " upstream=" << out.upstream
                  << " sound=" << out.sound << " M=" << out.enclosed << " heat=" << s.source
                  << " peak_rate=" << out.rate << " center_P=" << out.centerPressure
                  << " shock=" << z.compressed << " fresh=" << out.fresh << " Xu=" << ahead.x[fuel]
                  << " seed=" << z.original << " lag_R=" << z.lag / p.scale << " q=" << z.specific
                  << " He=" << z.ash[detonation::isotope(2, 4)] << " C=" << z.ash[detonation::isotope(6, 12)]
                  << " O=" << z.ash[detonation::isotope(8, 16)] << '\n';
    return out;
}

Record run(Controls const &p, bool verbose = true) {
    Flow s(p);
    if (verbose)
        std::cout << "case network=" << nuclear::name << " dx=" << s.dx << " dr=" << s.dr
                  << " rho_inner=" << s.layer(0).rho << " rho_outer=" << s.layer(s.rows - 1).rho
                  << " P0=" << s.layer(0).pressure << " sound=" << s.sound << '\n';
    Record h;
    double const stop = (p.core ? 40 : 12) * p.scale / s.sound;
    while (s.time < stop && h.count < 4) {
        s.step(p.burn != Burn::coast || !h.count);
        double position = 0;
        int const i = locate(s, h, position);
        if (verbose && p.core && (s.steps % p.n == 0 || h.focus == s.time)) {
            auto const &a = s.at(0);
            std::cout << "center t=" << s.time << " rho=" << a.rho() << " P=" << a.gas.pressure
                      << " T=" << a.temperature << " C=" << a.x[detonation::isotope(6, 12)]
                      << " q=" << a.heat << " reflected=" << (i < 0 ? 0 : position) << '\n';
        }
        if (verbose && s.steps % p.n == 0) {
            // Sample independently of shock tracking, even during a gap in the reflected wave.
            if (p.core)
                std::cout << "radial t=" << s.time;
            else
                std::cout << "basal t=" << s.time << " x=" << position << " heat=" << s.source;
            int k = 0;
            auto const fuel = p.core ? detonation::isotope(6, 12) : detonation::isotope(2, 4);
            for (int r : {2, 4, 6, 8, 10}) {
                while (s.col(k).index + s.col(k).width <= r * p.n)
                    ++k;
                auto const &a = s.at(k);
                std::cout << (p.core ? " C" : " He") << r << '=' << a.x[fuel] << " T" << r << '=' << a.temperature
                          << " P" << r << '=' << a.gas.pressure;
                if (p.core)
                    std::cout << " u" << r << '=' << a.v(0) << " q" << r << '=' << a.heat
                              << " rate" << r << '=' << a.rate << " seed" << r << '=' << a.seed;
            }
            std::cout << '\n';
        }
        if (i < 0)
            continue;
        h.reach = std::max(h.reach, position);
        if (position >= (4 + 2 * h.count) * p.scale) {
            h.probes[h.count] = measure(s, i, position, h.count ? &h.probes[h.count - 1] : nullptr, verbose);
            ++h.count;
        }
    }
    std::array<detonation::Probe, 4> samples;
    bool valid = !p.core || (h.launched && h.incoming && h.focus > h.incoming &&
        h.peakTime < h.probes[0].sample.time && h.peak > h.probes[0].centerPressure);
    double sound = s.sound;
    for (int i = 0; i < h.count; ++i) {
        samples[i] = h.probes[i].sample;
        valid &= h.probes[i].fresh && (!i || h.probes[i].rate > 0);
        sound = std::max(sound, h.probes[i].sound);
    }
    h.result = detonation::assess(std::span(samples).first(h.count), p.core, p.scale, p.rho, sound);
    h.result.sustained &= valid;
    double const error = s.balance();
    require(error < 1.e-9, "Mass, energy, heat or seed budget failed");
    if (verbose)
        std::cout << "result candidate=" << h.result.sustained << " probes=" << h.count << " t=" << s.time
                  << " reach_R=" << h.reach / p.scale << " D=" << h.result.speed
                  << " Dmin=" << h.result.lo << " Dmax=" << h.result.hi << " q=" << h.result.q
                  << " incoming=" << h.incoming << " focus=" << h.focus << " peak_t=" << h.peakTime
                  << " peak_P=" << h.peak << " heat=" << s.source << " balance=" << error
                  << " steps=" << s.steps << " splits=" << s.splits << " vetoes=" << s.vetoes
                  << " limited=" << s.limited << " min_clock=" << s.minClock << '\n';
    return h;
}

void checks() {
    Controls p;
    p.amplitude = p.temperature;
    p.mesh = Mesh::adaptive;
    Flow still(p);
    require(still.layer(0).rho > still.layer(still.rows - 1).rho, "No stratification");
    for (int i = 0; i < 20; ++i)
        still.step();
    for (int i = 0; i < still.size(); ++i)
        for (int j = 0; j < still.rows; ++j) {
            auto const &a = still.at(i, j);
            require(std::abs(a.v(0)) + std::abs(a.v(1)) < 1.e-10 * still.sound &&
                std::abs(a.rho() / still.layer(j).rho - 1) < 1.e-10, "Hydrostatic drift");
        }
    require(!still.source && still.balance() < 1.e-12, "Cold shell energy");
    p.amplitude = 2.e9;
    p.helium = 0.9;
    Flow hot(p);
    for (int i = 0; i < 6; ++i)
        hot.step();
    require(hot.source > 0 && hot.splits && hot.balance() < 1.e-10, "Reactive shell refinement");
    p.core = true;
    p.rho = 1.e7;
    p.scale = 1.e4;
    p.cfl = 0.15; // The cold degenerate center is sensitive to compression-step error.
    p.amplitude = 1.5;
    p.burn = Burn::inert;
    auto const implosion = run(p, false);
    require(implosion.incoming && implosion.focus > implosion.incoming && implosion.launched &&
        !implosion.result.sustained, "Inert converging shock");
    p.amplitude = 1;
    p.burn = Burn::live;
    auto const quiet = run(p, false);
    require(!quiet.incoming && !quiet.focus && !quiet.count && !quiet.result.sustained, "Spurious focus");
}

template <typename T>
T number(std::string_view text) {
    T x{};
    auto const end = text.data() + text.size();
    auto const [ptr, error] = std::from_chars(text.data(), end, x);
    require(error == std::errc{} && ptr == end, "Invalid number");
    return x;
}

}    // namespace shell

int main(int argc, char **argv) try {
    using namespace shell;
    using namespace std::literals;
    std::cout << std::setprecision(12);
    if (argc == 2 && argv[1] == "check"sv) {
        checks();
        return 0;
    }
    require(argc == 16 || argc == 12,
        "shell he|co n R rho T amplitude CFL cap uniform|amr|early|edge4|edge8 "
        "live|coast|inert mask|open [base height g Xhe]");
    Controls p;
    p.core = argv[1] == "co"sv;
    require((p.core && argc == 12) || (argv[1] == "he"sv && argc == 16), "Invalid geometry");
    p.n = number<int>(argv[2]);
    p.scale = number<double>(argv[3]);
    p.rho = number<double>(argv[4]);
    p.temperature = number<double>(argv[5]);
    p.amplitude = number<double>(argv[6]);
    p.cfl = number<double>(argv[7]);
    p.cap = number<double>(argv[8]);
    if (argv[9] == "amr"sv)
        p.mesh = Mesh::adaptive;
    else if (argv[9] == "early"sv)
        p.mesh = Mesh::early;
    else if (argv[9] == "edge4"sv)
        p.mesh = Mesh::edge4;
    else if (argv[9] == "edge8"sv)
        p.mesh = Mesh::edge8;
    else
        require(argv[9] == "uniform"sv, "Invalid mesh");
    require(argv[10] == "live"sv || argv[10] == "coast"sv || argv[10] == "inert"sv, "Invalid mode");
    p.burn = argv[10] == "live"sv ? Burn::live : argv[10] == "coast"sv ? Burn::coast : Burn::inert;
    require(argv[11] == "mask"sv || argv[11] == "open"sv, "Invalid mask");
    p.mask = argv[11] == "mask"sv;
    if (!p.core) {
        p.base = number<double>(argv[12]);
        p.height = number<double>(argv[13]);
        p.gravity = number<double>(argv[14]);
        p.helium = number<double>(argv[15]);
    }
    run(p);
} catch (std::exception const &e) {
    std::cerr << e.what() << '\n';
    return EXIT_FAILURE;
}
