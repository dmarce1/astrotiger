#pragma once

#include <algorithm>
#include <charconv>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>

namespace problems {

void printCatalog();

namespace catalog_detail {

using Modes = std::span<std::string_view const>;
inline constexpr std::string_view newtonian[]{"newtonian"};
inline constexpr std::string_view hydro[]{"newtonian", "srhd"};
inline constexpr std::string_view cosmology[]{"2lpt"};
inline constexpr std::string_view binary[]{"control", "driven"};
inline constexpr std::string_view stellar[]{"single", "binary"};
inline constexpr std::string_view particles[]{"sphere", "wave", "2lpt"};
inline constexpr std::string_view mms[]{"hydro", "radiation", "coupled"};
inline constexpr std::string_view mcfld[]{"interface", "sphere", "equilibrium", "diffusion", "streaming", "sod"};
inline constexpr std::string_view grrad[]{
    "m0", "m1", "m2", "m3", "m4", "p0", "p1", "p2", "p3", "p4", "p5", "p6", "p7", "p8",
    "groups_m0", "groups_m1", "groups_m2", "groups_m3", "groups_m4", "groups_p0", "groups_p1",
    "groups_p2", "groups_p3", "groups_p4", "groups_p5", "groups_p6", "groups_p7", "groups_p8",
    "fld", "packet", "mcfld"};

inline Modes radiationModes(std::string_view name) {
    static constexpr std::string_view beam[]{"one_beam"};
    static constexpr std::string_view sphere[]{"opaque"};
    static constexpr std::string_view pulse[]{"dynamic", "rest", "dynamic_rest"};
    static constexpr std::string_view wave[]{"thick"};
    if (name.starts_with("crossing_beams_"))
        return beam;
    if (name.starts_with("emitting_sphere_"))
        return sphere;
    if (name.starts_with("advected_pulse_"))
        return pulse;
    if (name.starts_with("radiative_acoustic_"))
        return wave;
    return {};
}

inline void checkMode(std::string const &name, std::string const &mode, Modes modes) {
    if (!mode.empty() && std::ranges::find(modes, mode) == modes.end())
        throw std::invalid_argument("Unsupported --run.mode=" + mode + " for " + name);
}

struct Alias {
    std::string_view alias;
    std::string_view name;
};

inline constexpr Alias aliases[]{
    {"blast", "sedov"}, {"blast_3d", "sedov_3d"}, {"gaussian", "gaussian_pulse"},
    {"gaussian_3d", "gaussian_pulse_3d_m1"}, {"marshak_m1", "marshak"}, {"fld", "radiation_fld"}};

inline bool graySuffix(std::string_view suffix) {
    return suffix == "_p0" || (suffix.size() == 3 && suffix.starts_with("_m") &&
        suffix.back() >= '0' && suffix.back() <= '4');
}

inline std::string normalize(std::string name) {
    std::replace(name.begin(), name.end(), '-', '_');
    for (auto const &entry : aliases)
        if (name == entry.alias)
            return std::string(entry.name);
    if (name.size() > 6 && name.ends_with("_3d") && graySuffix(name.substr(name.size() - 6, 3)))
        std::rotate(name.end() - 6, name.end() - 3, name.end());
    return name;
}

// _pN is a pattern, never a runnable name. _p0 and _m0 are separate entries.
inline bool matchesDegree(std::string_view key, std::string_view name) {
    if (!key.ends_with("_pN") || !name.starts_with(key.substr(0, key.size() - 1)))
        return false;
    auto const digits = name.substr(key.size() - 1);
    int degree = 0;
    auto const end = digits.data() + digits.size();
    auto const result = std::from_chars(digits.data(), end, degree);
    if (result.ec != std::errc{} || result.ptr != end || digits.front() == '0' ||
        degree <= 0 || degree == std::numeric_limits<int>::max())
        throw std::invalid_argument("Expected a positive P_N degree, for example radiation_p3");
    return true;
}

} // namespace catalog_detail
} // namespace problems
