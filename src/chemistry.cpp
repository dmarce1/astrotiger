#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <vector>

#include <mathlib/physics/periodic_table.hpp>

#include "physical_constants.hpp"
#include "chemistry.hpp"

namespace chemistry {
namespace {

    using mathlib::physics::PeriodicTable;

    [[noreturn]] void invalid(std::string const& reason) {
        throw std::invalid_argument("Chemical composition " + reason);
    }

    unsigned atomicNumber(std::string_view name) {
        auto const* element = PeriodicTable::find(name);
        if (!element) {
            invalid("contains an unknown element '" + std::string(name) + "'");
        }
        return element->atomicNumber;
    }

    // Each atom in a formula contributes one mass, including repeated nuclei.
    // Explicit isotope masses use A u except for hydrogen (NIST isotopic masses).
    constexpr Nuclide H{1, 0}, D{1, 2}, He{2, 0}, Li{3, 0}, C{6, 0}, O{8, 0};
    struct Formula {
        std::string_view symbol;
        int charge;
        std::array<Nuclide, 4> atoms;
    };

    constexpr Formula formulas[] = {{"H+", 1, {H}}, {"H-", -1, {H}}, {"D+", 1, {D}},
        {"He+", 1, {He}}, {"He++", 2, {He}}, {"H2", 0, {H, H}}, {"H2+", 1, {H, H}},
        {"HD", 0, {H, D}}, {"D2", 0, {D, D}}, {"H3+", 1, {H, H, H}}, {"HeH+", 1, {He, H}},
        {"LiH", 0, {Li, H}}, {"CO", 0, {C, O}}, {"OH", 0, {O, H}}, {"H2O", 0, {H, H, O}},
        {"D-", -1, {D}}, {"HD+", 1, {H, D}}, {"D2+", 1, {D, D}}, {"H2D+", 1, {H, H, D}},
        {"HD2+", 1, {H, D, D}}, {"D3+", 1, {D, D, D}}, {"HeD+", 1, {He, D}},
        {"LiD", 0, {Li, D}}, {"LiH+", 1, {Li, H}}, {"LiD+", 1, {Li, D}},
        {"OD", 0, {O, D}}, {"HDO", 0, {H, D, O}}, {"D2O", 0, {D, D, O}},
        {"CO+", 1, {C, O}}, {"OH+", 1, {O, H}}, {"H2O+", 1, {H, H, O}}, {"H3O+", 1, {H, H, H, O}},
        {"OD+", 1, {O, D}}, {"HDO+", 1, {H, D, O}}, {"D2O+", 1, {D, D, O}},
        {"H2DO+", 1, {H, H, D, O}}, {"HD2O+", 1, {H, D, D, O}}, {"D3O+", 1, {D, D, D, O}},
        {"HCO+", 1, {H, C, O}}, {"DCO+", 1, {D, C, O}},
        {"HOC+", 1, {H, O, C}}, {"DOC+", 1, {D, O, C}},
        {"CH", 0, {C, H}}, {"CD", 0, {C, D}}, {"CH+", 1, {C, H}}, {"CD+", 1, {C, D}},
        {"CH2", 0, {C, H, H}}, {"CHD", 0, {C, H, D}}, {"CD2", 0, {C, D, D}},
        {"CH2+", 1, {C, H, H}}, {"CHD+", 1, {C, H, D}}, {"CD2+", 1, {C, D, D}}};

    double atomMass(Nuclide atom) {
        if (atom.A == 0) {
            return PeriodicTable::find(atom.Z)->atomicMass;
        }
        if (atom.Z == 1 && atom.A == 1) {
            return PhysicalConstants::hydrogenRelativeMass<double>();
        }
        if (atom == D) {
            return PhysicalConstants::deuteriumRelativeMass<double>();
        }
        return atom.A;
    }

    // A list of species, each a name or a list of {mass fraction, name} pairs.
    // Use views so a long list needs no auxiliary syntax tree.
    std::string_view trim(std::string_view text) {
        constexpr auto space = " \t\r\n";
        auto const first = text.find_first_not_of(space);
        if (first == text.npos) {
            invalid("contains an empty entry");
        }
        return text.substr(first, text.find_last_not_of(space) - first + 1);
    }

    std::string_view next(std::string_view& list) {
        int depth = 0;
        for (std::size_t i = 0; i < list.size(); ++i) {
            if (list[i] == ',' && depth == 0) {
                auto const token = trim(list.substr(0, i));
                list = trim(list.substr(i + 1));
                return token;
            }
            if (list[i] == '{') {
                ++depth;
            } else if (list[i] == '}') {
                --depth;
            }
            if (depth < 0 || depth > 3) {
                invalid("has invalid brace nesting");
            }
        }
        if (depth != 0) {
            invalid("has an unmatched brace");
        }
        auto const token = trim(list);
        list = {};
        return token;
    }

    std::string_view inside(std::string_view text) {
        if (!text.starts_with('{') || !text.ends_with('}')) {
            invalid("requires {mass fraction, name} pairs");
        }
        return trim(text.substr(1, text.size() - 2));
    }

    double fraction(std::string_view text) {
        double value;
        auto const end = text.data() + text.size();
        auto const result = std::from_chars(text.data(), end, value);
        if (result.ec != std::errc{} || result.ptr != end || !(value >= 0 && value <= 1)) {
            invalid("requires finite mass fractions between zero and one");
        }
        return value;
    }

    void appendMixture(std::string_view item, std::vector<Component>& parts) {
        if (item.starts_with('{')) {
            item = inside(item);
        }
        if (!item.starts_with('{')) {
            parts.push_back({1., Particle::parse(item)});
            return;
        }
        auto const start = parts.size();
        while (!item.empty()) {
            auto pair = inside(next(item));
            double const x = fraction(next(pair));
            auto const p = Particle::parse(next(pair));
            if (!pair.empty()) {
                invalid("requires {mass fraction, name} pairs");
            }
            if (x > 0) {
                parts.push_back({x, p});
            }
        }
        // Sort before summation so reordering the input cannot change
        // roundoff in the restart metadata. Preserve transported field order.
        std::sort(parts.begin() + start, parts.end(), [](auto a, auto b) {
            return a.particle == b.particle ? a.massFraction < b.massFraction :
                                              a.particle < b.particle;
        });
        std::size_t end = start;
        long double sum = 0;
        long double largest = 0;
        for (std::size_t i = start; i < parts.size();) {
            auto const p = parts[i].particle;
            long double x = 0;
            do {
                x += parts[i++].massFraction;
            } while (i < parts.size() && parts[i].particle == p);
            parts[end++] = {double(x), p};
            largest = std::max(largest, x);
            sum += x;
        }
        parts.resize(end);
        if (std::abs(sum - 1.L) > 1.e-12L) {
            invalid("requires the mass fractions of each species to sum to one");
        }
        // Correct only the accepted roundoff, without discarding trace amounts.
        if (end == start + 1) {
            parts[start].massFraction = 1.;
        } else if (largest > 1.L || std::abs(sum - 1.L) > 1.e-15L) {
            for (std::size_t i = start; i < end; ++i) {
                parts[i].massFraction = double(parts[i].massFraction / sum);
            }
        }
    }

}    // namespace

Particle Particle::parse(std::string_view name) {
    Particle p;
    // Formulae are case sensitive. CO and CD differ from cobalt (Co) and cadmium (Cd).
    for (std::size_t i = 0; i < std::size(formulas); ++i) {
        if (name == formulas[i].symbol) {
            p.formula_ = i + 1;
            return p;
        }
    }
    if (name == "neutron") {
        p.Z_ = 0;
        p.A_ = 1;
        return p;
    }
    if (name == "D") {
        name = "H-2";
    }
    auto const dash = name.find('-');
    p.Z_ = atomicNumber(name.substr(0, dash));
    if (dash != name.npos) {
        auto const end = name.data() + name.size();
        auto const result = std::from_chars(name.data() + dash + 1, end, p.A_);
        if (result.ec != std::errc{} || result.ptr != end || p.A_ < p.Z_) {
            invalid("contains an invalid isotope '" + std::string(name) + "'");
        }
    }
    return p;
}

std::string Particle::symbol() const {
    if (formula_) {
        return std::string(formulas[formula_ - 1].symbol);
    }
    if (!Z_) {
        return "neutron";
    }
    if (Z_ == 1 && A_ == 2) {
        return "D";
    }
    std::string name(PeriodicTable::find(Z_)->symbol);
    if (A_) {
        name += "-" + std::to_string(A_);
    }
    return name;
}

int Particle::charge() const {
    return formula_ ? formulas[formula_ - 1].charge : 0;
}

double Particle::mass() const {
    if (!formula_) {
        return atomMass({Z_, A_});
    }
    double total = 0;
    for (auto atom : formulas[formula_ - 1].atoms) {
        if (atom.Z) {
            total += atomMass(atom);
        }
    }
    return total;
}

double Particle::elementFraction(unsigned number) const {
    if (!formula_) {
        return Z_ == number && number != 0 ? 1. : 0.;
    }
    double part = 0;
    for (auto atom : formulas[formula_ - 1].atoms) {
        if (atom.Z && atom.Z == number) {
            part += atomMass(atom);
        }
    }
    return part / mass();
}

Composition Composition::parse(std::string_view text) {
    Composition result;
    // Allow mathlib's optional outer braces. A single list of pairs is one
    // mixture, while a list of pure or nested mixtures is the species list.
    auto rest = text;
    auto const first = next(rest);
    if (rest.empty() && first.starts_with('{')) {
        auto inner = inside(first);
        auto const child = next(inner);
        if (!child.starts_with('{') || child.find(',') == child.npos ||
            inside(child).starts_with('{')) {
            text = inside(first);
        }
    }
    while (!text.empty()) {
        appendMixture(next(text), result.components_);
        result.ends_.push_back(result.components_.size());
    }
    result.buildWeights();
    return result;
}

void Composition::useMassNumbers() {
    for (std::size_t s = 0; s < size(); ++s) {
        auto const parts = (*this)[s];
        auto const id = parts.size() == 1 ? parts[0].particle.nuclide() : std::nullopt;
        if (!id || !id->A || parts[0].massFraction != 1) {
            throw std::invalid_argument("Mass-number weights require pure isotope slots");
        }
    }
    // Every slot now corresponds to exactly one component. No validation
    // can fail after the first weight is changed.
    for (std::size_t s = 0; s < size(); ++s) {
        auto const& particle = components_[s].particle;
        double const y = 1. / particle.A_;
        weights_[s] = {y, 0, y, y * particle.Z_};
    }
}

void Composition::buildWeights() {
    weights_.assign(size(), {});
    for (std::size_t s = 0; s < size(); ++s) {
        auto& w = weights_[s];
        for (auto const& [x, particle] : (*this)[s]) {
            double const y = x / particle.mass();
            w.particles += y;
            w.charge += y * particle.charge();
            if (particle.formula_) {
                for (auto atom : formulas[particle.formula_ - 1].atoms) {
                    if (atom.Z) {
                        w.nuclei += y;
                        w.protons += y * atom.Z;
                    }
                }
            } else {
                w.nuclei += y;
                w.protons += y * particle.Z_;
            }
        }
    }
}

// Build only for local Saha. Isotopes share an ionization ladder but
// contribute different numbers of nuclei per unit mass. Repeated atoms
// in a molecule each contribute once, using the mass of the molecule.
Composition::Ionization Composition::ionization(bool separateDeuterium) const {
    Ionization map;
    for (std::size_t s = 0; s < size(); ++s) {
        auto const begin = map.weights.size();
        for (auto const& [x, particle] : (*this)[s]) {
            double const number = x / particle.mass();
            auto const add = [&](Nuclide atom) {
                int const z = int(atom.Z);
                if (z < 1 || z > 30)
                    invalid("local Saha requires nuclei from H through Zn");
                if (separateDeuterium && z == 1 && atom.A > 2)
                    invalid("hydro.sahaDeuterium supports only H and D for Z=1");
                // Separate slots avoid reconstructing trace D by subtraction.
                bool const d = separateDeuterium && atom == D;
                std::size_t slot = 0;
                while (slot < map.charges.size() &&
                    (map.charges[slot] != z || (slot == map.deuterium) != d))
                    ++slot;
                if (slot == map.charges.size()) {
                    if (d)
                        map.deuterium = slot;
                    map.charges.push_back(z);
                }
                for (auto i = begin; i < map.weights.size(); ++i) {
                    if (map.weights[i].element == slot) {
                        map.weights[i].number += number;
                        return;
                    }
                }
                map.weights.push_back({s, slot, number});
            };
            if (particle.formula_) {
                for (auto atom : formulas[particle.formula_ - 1].atoms)
                    if (atom.Z)
                        add(atom);
            } else {
                add({particle.Z_, particle.A_});
            }
        }
    }
    return map;
}

Abundances Composition::mixture(std::span<double const> species, std::size_t cell) const {
    if (empty() || species.size() % size() != 0 || cell >= species.size() / size()) {
        throw std::invalid_argument("Invalid species storage for molecular weight");
    }
    auto const cells = species.size() / size();
    double scale = 0;
    for (std::size_t s = 0; s < size(); ++s) {
        double const x = species[s * cells + cell];
        if (!(x >= 0 && std::isfinite(x))) {
            invalid("requires finite nonnegative partial densities");
        }
        scale = std::max(scale, x);
    }
    if (scale == 0) {
        invalid("requires positive total density");
    }
    // Scaling first also handles subnormal partial densities and arbitrary units.
    Abundances result;
    double mass = 0;
    for (std::size_t s = 0; s < size(); ++s) {
        double const x = species[s * cells + cell] / scale;
        mass += x;
        auto const& w = weights_[s];
        result.particles = std::fma(x, w.particles, result.particles);
        // Preserve exact cancellation of opposite charges.
        result.charge += x * w.charge;
        result.nuclei = std::fma(x, w.nuclei, result.nuclei);
        result.protons = std::fma(x, w.protons, result.protons);
    }
    return {result.particles / mass, result.charge / mass,
        result.nuclei / mass, result.protons / mass};
}

Plasma<double> Composition::plasma(std::span<double const> species, std::size_t cell) const {
    auto const y = mixture(species, cell);
    return {1. / y.nuclei, y.protons / y.nuclei};
}

double Composition::meanMolecularWeight(
    std::span<double const> species, std::size_t cell, bool fullyIonized) const {
    auto const y = mixture(species, cell);
    // Bound electrons in negative ions reduce the net free electron count.
    return fullyIonized ? 1. / (y.nuclei + y.protons) :
                          1. / (y.particles + std::max(0., y.charge));
}

std::string Composition::format() const {
    std::string text;
    for (std::size_t s = 0; s < size(); ++s) {
        if (s) {
            text += ',';
        }
        auto const mixture = (*this)[s];
        if (mixture.size() == 1 && mixture.front().massFraction == 1.) {
            text += mixture.front().particle.symbol();
            continue;
        }
        text += '{';
        for (auto const& c : mixture) {
            char buffer[32];
            auto const number = std::to_chars(buffer, buffer + sizeof(buffer), c.massFraction);
            text += '{';
            text.append(buffer, number.ptr);
            text += ',';
            text += c.particle.symbol();
            text += "},";
        }
        text.back() = '}';
    }
    return text;
}

std::string Composition::metadata(std::size_t speciesCount) const {
    if (!empty() && size() != speciesCount) {
        invalid("must have one entry per evolved species");
    }
    return format();
}

Projection Composition::project(auto fraction) const {
    if (empty()) {
        invalid("is required to project chemical abundances");
    }
    Projection result;
    result.count_ = size();
    for (std::size_t s = 0; s < size(); ++s) {
        double weight = 0;
        for (auto const& c : (*this)[s]) {
            weight += c.massFraction * fraction(c.particle);
        }
        if (weight) {
            result.weights_.push_back({s, weight});
        }
    }
    return result;
}

Projection Composition::particle(std::string_view name) const {
    auto const target = Particle::parse(name);
    return project([=](Particle p) { return p == target; });
}

Projection Composition::element(std::string_view name) const {
    auto const target = Particle::parse(name).nuclide();
    if (!target || target->A != 0) {
        invalid("requires an element name for elemental totals");
    }
    return project([=](Particle p) { return p.elementFraction(target->Z); });
}

double Projection::operator()(std::span<double const> species, std::size_t cell) const {
    if (!count_ || species.size() % count_ != 0) {
        throw std::invalid_argument("Incompatible species storage for chemical projection");
    }
    auto const cells = species.size() / count_;
    if (cell >= cells) {
        throw std::out_of_range("Invalid cell for chemical projection");
    }
    double result = 0;
    for (auto const& [s, weight] : weights_) {
        result += species[s * cells + cell] * weight;
    }
    return result;
}

}    // namespace chemistry
