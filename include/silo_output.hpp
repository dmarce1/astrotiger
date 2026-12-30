// Single-block Silo snapshots and their VisIt time series.
#pragma once

#include <array>
#include <charconv>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <memory>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <type_traits>
#include <valarray>
#include <vector>

#include <silo.h>

#include "amr_apex.hpp"
#include "options.hpp"
#include "pending_output.hpp"
#include "util.hpp"

namespace visualization {

inline void writeComposition(DBfile* file, std::size_t count, std::string const& filename) {
    auto const text = getOptions().hydro.composition.metadata(count);
    if (text.empty()) {
        return;
    }
    if (text.size() >= std::numeric_limits<int>::max()) {
        throw std::length_error("Species composition too long for Silo");
    }
    int const n = int(text.size()) + 1;
    if (DBWrite(file, "species_composition", text.c_str(), &n, 1, DB_CHAR) < 0) {
        throw std::runtime_error("Cannot write species_composition in " + filename);
    }
}

inline constexpr char kMolecularWeightName[] = "mean_molecular_weight";

inline constexpr char kH2FractionName[] = "equilibrium_h2_fraction";
inline constexpr char kHDFractionName[] = "equilibrium_hd_fraction";
inline constexpr char kD2FractionName[] = "equilibrium_d2_fraction";
inline constexpr char kHMinusFractionName[] = "equilibrium_h_minus_fraction";
inline constexpr char kH2PlusFractionName[] = "equilibrium_h2_plus_fraction";
inline constexpr char kH3PlusFractionName[] = "equilibrium_h3_plus_fraction";
inline constexpr std::array kDeuteriumIonNames{"equilibrium_d_minus_fraction",
    "equilibrium_hd_plus_fraction", "equilibrium_d2_plus_fraction", "equilibrium_h2d_plus_fraction",
    "equilibrium_hd2_plus_fraction", "equilibrium_d3_plus_fraction"};

inline constexpr char kHeHPlusFractionName[] = "equilibrium_heh_plus_fraction";
inline constexpr char kHeDPlusFractionName[] = "equilibrium_hed_plus_fraction";

inline constexpr std::array kLithiumHydrideNames{"equilibrium_lih_fraction", "equilibrium_lid_fraction",
    "equilibrium_lih_plus_fraction", "equilibrium_lid_plus_fraction"};

inline constexpr std::array kOxygenMoleculeNames{"equilibrium_co_fraction", "equilibrium_oh_fraction",
    "equilibrium_h2o_fraction"};

inline constexpr std::array kDeuteratedOxygenNames{"equilibrium_od_fraction", "equilibrium_hdo_fraction",
    "equilibrium_d2o_fraction"};

inline constexpr std::array kOxygenIonNames{"equilibrium_co_plus_fraction", "equilibrium_oh_plus_fraction",
    "equilibrium_h2o_plus_fraction", "equilibrium_h3o_plus_fraction"};

inline constexpr std::array kDeuteratedOxygenIonNames{"equilibrium_od_plus_fraction",
    "equilibrium_hdo_plus_fraction", "equilibrium_d2o_plus_fraction", "equilibrium_h2do_plus_fraction",
    "equilibrium_hd2o_plus_fraction", "equilibrium_d3o_plus_fraction"};

inline constexpr std::array kFormylIonNames{"equilibrium_hco_plus_fraction", "equilibrium_dco_plus_fraction"};
inline constexpr std::array kMethyleneNames{"equilibrium_ch2_fraction", "equilibrium_chd_fraction",
    "equilibrium_cd2_fraction", "equilibrium_ch2_plus_fraction", "equilibrium_chd_plus_fraction",
    "equilibrium_cd2_plus_fraction"};
inline constexpr std::array kCarbonHydrideNames{"equilibrium_ch_fraction", "equilibrium_cd_fraction",
    "equilibrium_ch_plus_fraction", "equilibrium_cd_plus_fraction"};
inline constexpr std::array kIsoformylIonNames{"equilibrium_hoc_plus_fraction", "equilibrium_doc_plus_fraction"};

inline bool hasMolecularWeight(std::size_t speciesCount) {
    auto const& hydro = getOptions().hydro;
    return hydro.sahaH2 || (speciesCount && !hydro.composition.empty() &&
        (hydro.eos == "ideal" || hydro.localPlasma()));
}

inline void writeMolecularWeight(DBfile* file, std::span<double const> species,
    std::span<double> values, std::span<int const> shape, DBoptlist* options,
    std::string const& filename, auto const& fields) {
    auto const& hydro = getOptions().hydro;
    auto const write = [&](char const* name, double const* data) {
        if (DBPutQuadvar1(file, name, "mesh", data, shape.data(), int(shape.size()), nullptr, 0,
                DB_DOUBLE, DB_ZONECENT, options) < 0)
            throw std::runtime_error("Cannot write " + std::string(name) + " in " + filename);
    };
    if constexpr (requires { fields.equilibriumGas(species, 0); }) {
        if (hydro.localSaha || hydro.sahaH2) {
            // One cell solve supplies all diagnostics. Keep just one
            // contiguous scratch allocation for the requested fractions.
            std::unique_ptr<double[]> fractions;
            auto const size = values.size();
            auto const ionStart = size * (hydro.sahaDeuterium ? 3 : 1);
            auto const dStart = ionStart + (hydro.sahaHydrogenIons ? 3 * size : 0);
            auto const heStart = dStart + (hydro.sahaDeuteriumIons ? kDeuteriumIonNames.size() * size : 0);
            auto const liStart = heStart + (hydro.sahaHeliumHydrides ? 2 * size : 0);
            auto const oStart = liStart + (hydro.sahaLithiumHydrides ? kLithiumHydrideNames.size() * size : 0);
            auto const odStart = oStart + (hydro.sahaOxygenMolecules ? kOxygenMoleculeNames.size() * size : 0);
            auto const oxygenIonStart = odStart + (hydro.sahaDeuteratedOxygen ? kDeuteratedOxygenNames.size() * size : 0);
            auto const heavyIonStart = oxygenIonStart + (hydro.sahaOxygenIons ? kOxygenIonNames.size() * size : 0);
            auto const formylStart = heavyIonStart +
                (hydro.sahaDeuteratedOxygenIons ? kDeuteratedOxygenIonNames.size() * size : 0);
            auto const isoformylStart = formylStart + (hydro.sahaFormylIons ? kFormylIonNames.size() * size : 0);
            auto const carbonStart = isoformylStart + (hydro.sahaIsoformylIons ? kIsoformylIonNames.size() * size : 0);
            if (hydro.sahaH2)
                fractions = std::make_unique_for_overwrite<double[]>(carbonStart +
                    (hydro.sahaCarbonHydrides ? kCarbonHydrideNames.size() * size : 0) +
                    (hydro.sahaMethylene ? kMethyleneNames.size() * size : 0));
            for (std::size_t i = 0; i < values.size(); ++i) {
                auto const gas = fields.equilibriumGas(species, i);
                values[i] = gas.molecularWeight;
                if (fractions)
                    fractions[i] = gas.h2Fraction;
                if (hydro.sahaDeuterium) {
                    fractions[size + i] = gas.hdFraction;
                    fractions[2 * size + i] = gas.d2Fraction;
                }
                if (hydro.sahaHydrogenIons) {
                    fractions[ionStart + i] = gas.hMinusFraction;
                    fractions[ionStart + size + i] = gas.h2PlusFraction;
                    fractions[ionStart + 2 * size + i] = gas.h3PlusFraction;
                }
                if (hydro.sahaHeliumHydrides) {
                    fractions[heStart + i] = gas.hehPlusFraction;
                    fractions[heStart + size + i] = gas.hedPlusFraction;
                }
                if (hydro.sahaLithiumHydrides) {
                    fractions[liStart + i] = gas.lihFraction;
                    fractions[liStart + size + i] = gas.lidFraction;
                    fractions[liStart + 2 * size + i] = gas.lihPlusFraction;
                    fractions[liStart + 3 * size + i] = gas.lidPlusFraction;
                }
                if (hydro.sahaOxygenMolecules) {
                    fractions[oStart + i] = gas.coFraction;
                    fractions[oStart + size + i] = gas.ohFraction;
                    fractions[oStart + 2 * size + i] = gas.h2oFraction;
                }
                if (hydro.sahaOxygenIons) {
                    fractions[oxygenIonStart + i] = gas.coPlusFraction;
                    fractions[oxygenIonStart + size + i] = gas.ohPlusFraction;
                    fractions[oxygenIonStart + 2 * size + i] = gas.h2oPlusFraction;
                    fractions[oxygenIonStart + 3 * size + i] = gas.h3oPlusFraction;
                }
                if (hydro.sahaFormylIons) {
                    fractions[formylStart + i] = gas.hcoPlusFraction;
                    fractions[formylStart + size + i] = gas.dcoPlusFraction;
                }
                if (hydro.sahaCarbonHydrides) {
                    fractions[carbonStart + i] = gas.chFraction;
                    fractions[carbonStart + size + i] = gas.cdFraction;
                    fractions[carbonStart + 2 * size + i] = gas.chPlusFraction;
                    fractions[carbonStart + 3 * size + i] = gas.cdPlusFraction;
                    if (hydro.sahaMethylene) {
                        auto const offset = carbonStart + kCarbonHydrideNames.size() * size + i;
                        fractions[offset] = gas.ch2Fraction;
                        fractions[offset + size] = gas.chdFraction;
                        fractions[offset + 2 * size] = gas.cd2Fraction;
                        fractions[offset + 3 * size] = gas.ch2PlusFraction;
                        fractions[offset + 4 * size] = gas.chdPlusFraction;
                        fractions[offset + 5 * size] = gas.cd2PlusFraction;
                    }
                }
                if (hydro.sahaIsoformylIons) {
                    fractions[isoformylStart + i] = gas.hocPlusFraction;
                    fractions[isoformylStart + size + i] = gas.docPlusFraction;
                }
                if (hydro.sahaDeuteratedOxygenIons) {
                    fractions[heavyIonStart + i] = gas.odPlusFraction;
                    fractions[heavyIonStart + size + i] = gas.hdoPlusFraction;
                    fractions[heavyIonStart + 2 * size + i] = gas.d2oPlusFraction;
                    fractions[heavyIonStart + 3 * size + i] = gas.h2doPlusFraction;
                    fractions[heavyIonStart + 4 * size + i] = gas.hd2oPlusFraction;
                    fractions[heavyIonStart + 5 * size + i] = gas.d3oPlusFraction;
                }
                if (hydro.sahaDeuteratedOxygen) {
                    fractions[odStart + i] = gas.odFraction;
                    fractions[odStart + size + i] = gas.hdoFraction;
                    fractions[odStart + 2 * size + i] = gas.d2oFraction;
                }
                if (hydro.sahaDeuteriumIons) {
                    auto const ions = std::array{gas.dMinusFraction, gas.hdPlusFraction,
                        gas.d2PlusFraction, gas.h2dPlusFraction, gas.hd2PlusFraction, gas.d3PlusFraction};
                    static_assert(ions.size() == kDeuteriumIonNames.size());
                    for (std::size_t j = 0; j < ions.size(); ++j)
                        fractions[dStart + j * size + i] = ions[j];
                }
            }
            write(kMolecularWeightName, values.data());
            if (fractions)
                write(kH2FractionName, fractions.get());
            if (hydro.sahaDeuterium) {
                write(kHDFractionName, fractions.get() + size);
                write(kD2FractionName, fractions.get() + 2 * size);
            }
            if (hydro.sahaHydrogenIons) {
                write(kHMinusFractionName, fractions.get() + ionStart);
                write(kH2PlusFractionName, fractions.get() + ionStart + size);
                write(kH3PlusFractionName, fractions.get() + ionStart + 2 * size);
            }
            if (hydro.sahaOxygenMolecules)
                for (std::size_t j = 0; j < kOxygenMoleculeNames.size(); ++j)
                    write(kOxygenMoleculeNames[j], fractions.get() + oStart + j * size);
            if (hydro.sahaOxygenIons)
                for (std::size_t j = 0; j < kOxygenIonNames.size(); ++j)
                    write(kOxygenIonNames[j], fractions.get() + oxygenIonStart + j * size);
            if (hydro.sahaFormylIons)
                for (std::size_t j = 0; j < kFormylIonNames.size(); ++j)
                    write(kFormylIonNames[j], fractions.get() + formylStart + j * size);
            if (hydro.sahaCarbonHydrides)
                for (std::size_t j = 0; j < kCarbonHydrideNames.size(); ++j)
                    write(kCarbonHydrideNames[j], fractions.get() + carbonStart + j * size);
            if (hydro.sahaMethylene)
                for (std::size_t j = 0; j < kMethyleneNames.size(); ++j)
                    write(kMethyleneNames[j], fractions.get() + carbonStart + (kCarbonHydrideNames.size() + j) * size);
            if (hydro.sahaIsoformylIons)
                for (std::size_t j = 0; j < kIsoformylIonNames.size(); ++j)
                    write(kIsoformylIonNames[j], fractions.get() + isoformylStart + j * size);
            if (hydro.sahaDeuteratedOxygenIons)
                for (std::size_t j = 0; j < kDeuteratedOxygenIonNames.size(); ++j)
                    write(kDeuteratedOxygenIonNames[j], fractions.get() + heavyIonStart + j * size);
            if (hydro.sahaDeuteratedOxygen)
                for (std::size_t j = 0; j < kDeuteratedOxygenNames.size(); ++j)
                    write(kDeuteratedOxygenNames[j], fractions.get() + odStart + j * size);
            if (hydro.sahaLithiumHydrides)
                for (std::size_t j = 0; j < kLithiumHydrideNames.size(); ++j)
                    write(kLithiumHydrideNames[j], fractions.get() + liStart + j * size);
            if (hydro.sahaDeuteriumIons)
                for (std::size_t j = 0; j < kDeuteriumIonNames.size(); ++j)
                    write(kDeuteriumIonNames[j], fractions.get() + dStart + j * size);
            if (hydro.sahaHeliumHydrides) {
                write(kHeHPlusFractionName, fractions.get() + heStart);
                write(kHeDPlusFractionName, fractions.get() + heStart + size);
            }
            return;
        }
    }
    for (std::size_t i = 0; i < values.size(); ++i)
        values[i] = hydro.composition.meanMolecularWeight(species, i, hydro.localPlasma());
    write(kMolecularWeightName, values.data());
}

inline void recordFrame(
    std::string const& index, std::string const& frame, int cycle, bool restart) {
    constexpr char kHeader[] = "!NBLOCKS 1";
    bool append = cycle != 0 && std::filesystem::exists(index);
    bool separator = false;
    if (append && restart) {
        // Keep complete frames preceding the checkpoint, even if its frame was never written.
        std::ifstream input(index);
        if (!input) {
            throw std::runtime_error("Cannot read VisIt series " + index);
        }
        std::string entry;
        std::streamoff keep = 0;
        auto const next = [&] {
            if (!std::getline(input, entry)) {
                return false;
            }
            if (entry.ends_with('\r')) {
                entry.pop_back();
            }
            return true;
        };
        if (next() && !input.eof() && entry == kHeader) {
            keep = input.tellg();
            auto const prefix = std::filesystem::path(index).stem().string() + ".";
            int last = -1;
            while (next() && entry.starts_with(prefix)) {
                int previous;
                auto const end = entry.data() + entry.size();
                auto const [suffix, error] =
                    std::from_chars(entry.data() + prefix.size(), end, previous);
                if (error != std::errc{} || previous <= last || previous >= cycle ||
                    std::string_view(suffix, end) != ".silo") {
                    break;
                }
                last = previous;
                // A complete filename at EOF may lack only the final newline.
                if (input.eof()) {
                    separator = true;
                    break;
                }
                keep = input.tellg();
            }
        }
        if (input.bad() || keep < 0) {
            throw std::runtime_error("Cannot read VisIt series " + index);
        }
        if (!separator) {
            std::filesystem::resize_file(index, keep);
        }
        append = keep != 0;
    }
    std::ofstream output(index, append ? std::ios::app : std::ios::trunc);
    if (!append) {
        output << kHeader << '\n';
    } else if (separator) {
        output << '\n';
    }
    output << frame << '\n';
    output.close();
    if (!output) {
        throw std::runtime_error("Cannot write VisIt series " + index);
    }
}

// The caller supplies coordinate storage for either a static or runtime mesh width.
template <int dimensions, typename T, std::size_t extent>
void writeSiloGrid(std::span<T, extent> first, std::string const &base, int cycle, double time,
    T h, auto const &fields,
    std::vector<std::string> const& names, bool restart = false,
    std::span<double const> species = {}, std::array<int, dimensions> const& origin = {}) {
    OCTOII_APEX_SCOPE(siloTime, "io.grid.silo");
    static_assert(dimensions >= 1 && dimensions <= 3);
    static_assert(std::is_same_v<T, float> || std::is_same_v<T, double>);
    using Value = std::iter_value_t<decltype(std::begin(fields[0][0]))>;
    static_assert(std::is_same_v<Value, float> || std::is_same_v<Value, double>);
    constexpr int kCoordinateType = std::is_same_v<T, float> ? DB_FLOAT : DB_DOUBLE;
    constexpr int kFieldType = std::is_same_v<Value, float> ? DB_FLOAT : DB_DOUBLE;
    if (first.size() < 2 || first.size() > std::numeric_limits<int>::max())
        throw std::invalid_argument("Invalid Silo axis size");
    int const width = int(first.size()) - 1;
    auto const kCells = ipow(std::size_t(width), dimensions);
    auto const filename = base + "." + std::to_string(cycle) + ".silo";
    output_detail::PendingOutput pending(filename + ".tmp");
    // Reserve the path ourselves. Some Silo HDF5 builds reject
    // DB_NOCLOBBER even when the file does not yet exist.
    if (!std::ofstream(pending.path, std::ios::noreplace)) {
        throw std::runtime_error("Cannot create temporary Silo output " + pending.path);
    }
    pending.owned = true;
    std::unique_ptr<DBfile, decltype(&DBClose)> file(
        DBCreate(pending.path.c_str(), DB_CLOBBER, DB_LOCAL, "OctoII", DB_HDF5), DBClose);
    std::unique_ptr<DBoptlist, decltype(&DBFreeOptlist)> options(DBMakeOptlist(3), DBFreeOptlist);
    // Silo's column-major convention puts the last physical axis at unit stride.
    int order = DB_COLMAJOR;
    if (!file || !options || DBAddOption(options.get(), DBOPT_MAJORORDER, &order) < 0 ||
        DBAddOption(options.get(), DBOPT_CYCLE, &cycle) < 0 ||
        DBAddOption(options.get(), DBOPT_DTIME, &time) < 0) {
        throw std::runtime_error("Cannot initialize Silo output " + filename);
    }

    std::array<std::vector<T>, dimensions - 1> shifted;
    std::array<void const*, dimensions> coordinates;
    auto const fillAxis = [&](auto& axis, int offset) {
        for (int i = 0; i <= width; ++i)
            axis[i] = (T(offset) + T(i)) * h;
    };
    fillAxis(first, origin[0]);
    coordinates.fill(first.data());
    for (int d = 1; d < dimensions; ++d) {
        if (origin[d] != origin[0]) {
            auto& axis = shifted[d - 1];
            axis.resize(width + 1);
            fillAxis(axis, origin[d]);
            coordinates[d] = axis.data();
        }
    }
    std::array<int, dimensions> shape;
    shape.fill(width + 1);
    if (DBPutQuadmesh(file.get(), "mesh", nullptr, coordinates.data(), shape.data(), dimensions,
            kCoordinateType, DB_COLLINEAR, options.get()) < 0) {
        throw std::runtime_error("Cannot write Silo mesh in " + filename);
    }

    shape.fill(width);
    for (size_t field = 0; field < fields.size(); ++field) {
        for (size_t mode = 0; mode < fields[field].size(); ++mode) {
            auto const name = names.at(field) + "_" + std::to_string(mode);
            auto const* values = output_detail::modeData(fields[field][mode], kCells);
            if (DBPutQuadvar1(file.get(), name.c_str(), "mesh", values, shape.data(), dimensions,
                    nullptr, 0, kFieldType, DB_ZONECENT, options.get()) < 0) {
                throw std::runtime_error("Cannot write " + name + " in " + filename);
            }
        }
    }
    if (species.size() % kCells) {
        throw std::runtime_error("Invalid species storage in " + filename);
    }
    writeComposition(file.get(), species.size() / kCells, filename);
    for (size_t s = 0; s < species.size() / kCells; ++s) {
        auto const name = "rho_species_" + std::to_string(s);
        if (DBPutQuadvar1(file.get(), name.c_str(), "mesh", species.data() + s * kCells,
                shape.data(), dimensions, nullptr, 0, DB_DOUBLE, DB_ZONECENT, options.get()) < 0) {
            throw std::runtime_error("Cannot write " + name + " in " + filename);
        }
    }
    if (hasMolecularWeight(species.size() / kCells)) {
        auto values = std::make_unique_for_overwrite<double[]>(kCells);
        writeMolecularWeight(
            file.get(), species, {values.get(), kCells}, shape, options.get(), filename, fields);
    }
    if (DBClose(file.release()) < 0) {
        throw std::runtime_error("Cannot close Silo output " + filename);
    }
    pending.publish(filename);
    recordFrame(base + ".visit", std::filesystem::path(filename).filename(), cycle, restart);
}

template <int dimensions, int width, typename T>
void writeSilo(std::string const &base, int cycle, double time, T h, auto const &fields,
    std::vector<std::string> const &names, bool restart = false,
    std::span<double const> species = {}, std::array<int, dimensions> const &origin = {}) {
    std::array<T, width + 1> first;
    writeSiloGrid<dimensions>(std::span(first), base, cycle, time, h, fields, names, restart,
        species, origin);
}

}    // namespace visualization
