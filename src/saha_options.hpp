// Parse and validate the fixed or locally projected Saha mixture.
#pragma once

#include <charconv>
#include <cmath>
#include <stdexcept>
#include <string_view>
#include <system_error>

#include "options.hpp"

static void parseSahaMixture(std::string_view text, Options::Hydro& hydro) {
    auto const read = [&](auto& value, char delimiter) {
        auto const end = text.data() + text.size();
        auto const [next, error] = std::from_chars(text.data(), end, value);
        if (error != std::errc{} || (next == end ? delimiter != ',' : *next != delimiter)) {
            throw std::invalid_argument("Expected --hydro.sahaMixture=X:A:Z[,X:A:Z,...]");
        }
        text.remove_prefix(next - text.data());
    };
    double sum = 0, ions = 0, electrons = 0;
    for (;;) {
        Options::Hydro::Nucleus n;
        read(n.fraction, ':');
        text.remove_prefix(1);
        read(n.mass, ':');
        text.remove_prefix(1);
        read(n.charge, ',');
        if (!(n.fraction > 0 && n.fraction <= 1 && n.charge >= 1 && n.charge <= 30 &&
                n.mass >= n.charge && std::isfinite(n.mass))) {
            throw std::invalid_argument("Saha mixture requires 0 < X <= 1, 1 <= Z <= 30 and finite A >= Z");
        }
        if (hydro.sahaDeuterium && n.charge == 1 && n.mass >= 2.5)
            throw std::invalid_argument("hydro.sahaDeuterium supports only H and D for Z=1");
        hydro.sahaMixture.push_back(n);
        sum += n.fraction;
        double const abundance = n.fraction / n.mass;
        ions += abundance;
        electrons += n.charge * abundance;
        if (text.empty()) {
            break;
        }
        text.remove_prefix(1);
    }
    if (std::abs(sum - 1) > 1e-12 || !std::isnormal(ions)) {
        throw std::invalid_argument("Saha mixture needs finite abundances and mass fractions summing to 1");
    }
    hydro.abar = 1 / ions;
    hydro.zbar = electrons / ions;
}

static void configureSaha(Options::Hydro& hydro, auto const& values, std::string_view sahaMixture) {
    if (hydro.sahaDeuteratedOxygenIons && !(hydro.sahaOxygenIons && hydro.sahaDeuteratedOxygen))
        throw std::invalid_argument("--hydro.sahaDeuteratedOxygenIons requires --hydro.sahaOxygenIons=true "
            "and --hydro.sahaDeuteratedOxygen=true");
    if (hydro.sahaIsoformylIons && !hydro.sahaFormylIons)
        throw std::invalid_argument("--hydro.sahaIsoformylIons requires --hydro.sahaFormylIons=true");
    if (hydro.sahaFormylIons && !hydro.sahaOxygenMolecules)
        throw std::invalid_argument("--hydro.sahaFormylIons requires --hydro.sahaOxygenMolecules=true");
    if (hydro.sahaOxygenIons && !hydro.sahaOxygenMolecules)
        throw std::invalid_argument("--hydro.sahaOxygenIons requires --hydro.sahaOxygenMolecules=true");
    if (hydro.sahaDeuteratedOxygen && !hydro.sahaOxygenMolecules)
        throw std::invalid_argument("--hydro.sahaDeuteratedOxygen requires --hydro.sahaOxygenMolecules=true");
    if (hydro.sahaOxygenMolecules && !hydro.sahaDeuterium)
        throw std::invalid_argument("--hydro.sahaOxygenMolecules requires --hydro.sahaDeuterium=true");
    if (hydro.sahaMethylene && !hydro.sahaCarbonHydrides)
        throw std::invalid_argument("--hydro.sahaMethylene requires --hydro.sahaCarbonHydrides=true");
    if (hydro.sahaCarbonHydrides && !hydro.sahaDeuterium)
        throw std::invalid_argument("--hydro.sahaCarbonHydrides requires --hydro.sahaDeuterium=true");
    if (hydro.sahaLithiumHydrides && !hydro.sahaDeuterium)
        throw std::invalid_argument("--hydro.sahaLithiumHydrides requires --hydro.sahaDeuterium=true");
    if (hydro.sahaHeliumHydrides && !hydro.sahaDeuterium)
        throw std::invalid_argument("--hydro.sahaHeliumHydrides requires --hydro.sahaDeuterium=true");
    if (hydro.sahaDeuteriumIons && !(hydro.sahaHydrogenIons && hydro.sahaDeuterium))
        throw std::invalid_argument("--hydro.sahaDeuteriumIons requires --hydro.sahaHydrogenIons=true "
            "and --hydro.sahaDeuterium=true");
    if (hydro.sahaHydrogenIons && !hydro.sahaH2)
        throw std::invalid_argument("--hydro.sahaHydrogenIons requires --hydro.sahaH2=true");
    if (hydro.sahaDeuterium && !hydro.sahaH2)
        throw std::invalid_argument("--hydro.sahaDeuterium requires --hydro.sahaH2=true");
    if (values.count("hydro.sahaMixture")) {
        if (hydro.eos != "helmholtz" || !values["hydro.abar"].defaulted() ||
            !values["hydro.zbar"].defaulted()) {
            throw std::invalid_argument("--hydro.sahaMixture requires --hydro.eos=helmholtz "
                                        "without explicit hydro.abar or hydro.zbar");
        }
        if (sahaMixture == "local")
            hydro.useLocalSaha();
        else
            parseSahaMixture(sahaMixture, hydro);
    } else if (hydro.sahaH2) {
        throw std::invalid_argument("--hydro.sahaH2 requires --hydro.sahaMixture");
    }
}
