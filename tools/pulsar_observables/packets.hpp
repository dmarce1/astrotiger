#pragma once

#include <array>
#include <charconv>
#include <cmath>
#include <stdexcept>
#include <string_view>

#include "observer.hpp"

namespace pulsar::observer {

constexpr std::string_view header =
    "schema,frame,t_s,phase_cycles,x_cm,y_cm,z_cm,nx,ny,nz,e1x,e1y,e1z,nu_hz,dnu_hz,"
    "I_erg,Q_erg,U_erg,V_erg,normalization,escape,provenance";

inline void require(bool ok, char const *why) {
    if (!ok) {
        throw std::invalid_argument(why);
    }
}

template <class T = double>
T number(std::string_view value) {
    T out{};
    auto const end = value.data() + value.size();
    auto const [ptr, ec] = std::from_chars(value.data(), end, out);
    require(ec == std::errc{} && ptr == end && std::isfinite(out), "Invalid numeric field");
    return out;
}

using Row = std::array<std::string_view, 22>;

inline Row split(std::string_view line) {
    Row row;
    for (size_t j = 0; j + 1 < row.size(); ++j) {
        auto const pos = line.find(',');
        require(pos != line.npos, "Short row");
        row[j] = line.substr(0, pos);
        line.remove_prefix(pos + 1);
    }
    require(line.find(',') == line.npos && !line.empty(), "Missing provenance or extra columns");
    row.back() = line;
    return row;
}

inline Packet parse(Row const &r, Geometry const &g, std::string_view approval) {
    bool const radio = r[0] == "radio_v1";
    if (radio) {
        require(r[20] == "verified" && r[21] == approval && !approval.starts_with("local_patch"),
            "Radio requires verified escape and explicitly reviewed matching provenance");
        require(r[1] == "local_static" && r[19] == "patch_energy" && number(r[14]) > 0,
            "Expected a static, finite-band radio patch");
    } else {
        require(r[0] == "gamma_v1" && r[19] == "packet_energy" && approval.empty(),
            "Expected gamma_v1 packet energy without a radio approval");
        require(r[20] == "escaped" || r[20] == "prescribed", "Missing photon escape classification");
        require(r[1] == "local_static" || r[1] == "corotating", "Unsupported frame");
    }
    auto const vector = [&](int i) { return Vec{number(r[i]), number(r[i + 1]), number(r[i + 2])}; };
    Packet p{vector(4), vector(7), {}, number(r[3]), number(r[13]), number(r[14]),
        {number(r[15]), 0, 0, 0}, r[1] == "corotating"};
    double const turns = number(r[2]) / g.period;
    require(p.phase >= 0 && p.phase < 1 && std::abs(std::remainder(turns - p.phase, 1.)) < 1.e-8,
        "Inconsistent crossing time and phase");
    require(p.hz > 0 && p.width >= 0 && .5 * p.width <= p.hz && std::isfinite(p.hz + .5 * p.width)
            && p.energy.i > 0, "Invalid frequency, width or energy");
    double const radius2 = dot(p.r, p.r);
    require(std::isfinite(radius2) && radius2 >= g.radius * g.radius * (1 - 1.e-13),
        "Event inside star or out of range");
    require(std::abs(dot(p.n, p.n) - 1) < 1.e-10, "Expected unit direction");
    if (r[16].empty()) {
        require(!radio && r[10].empty() && r[11].empty() && r[12].empty() && r[17].empty() && r[18].empty(),
            "Incomplete Stokes record");
        p.energy.unknown = true;
    } else {
        p.axis = vector(10);
        require(std::abs(dot(p.axis, p.axis) - 1) < 1.e-10 && std::abs(dot(p.axis, p.n)) < 1.e-10,
            "Expected unit transverse basis");
        auto &s = p.energy;
        s.q = number(r[16]);
        s.u = number(r[17]);
        s.v = number(r[18]);
        require(std::hypot(s.q, s.u, s.v) <= s.i * (1 + 1.e-10), "Unphysical polarization");
    }
    return p;
}

}    // namespace pulsar::observer
