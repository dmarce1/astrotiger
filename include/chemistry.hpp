// A run-wide, sparse map from transported mass densities to chemical constituents.
#pragma once

#include <compare>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace chemistry {

struct Nuclide {
    unsigned Z, A;    // A = 0 denotes an element with unspecified isotope.
    bool operator==(Nuclide const&) const = default;
};

class Particle {
public:
    static Particle parse(std::string_view name);
    std::string symbol() const;
    double mass() const;    // In u, neglecting binding and ionization corrections.
    double elementFraction(unsigned atomicNumber) const;
    int charge() const;    // In units of the proton charge.

    // Molecules and charged species must never alias nuclear network entries.
    std::optional<Nuclide> nuclide() const {
        if (formula_ != 0) {
            return std::nullopt;
        }
        return Nuclide{Z_, A_};
    }

    auto operator<=>(Particle const&) const = default;

    void serialize(auto& ar, unsigned) {
        ar & Z_ & A_ & formula_;
    }

private:
    friend class Composition;
    std::uint8_t Z_ = 1;
    std::uint8_t formula_ = 0;
    std::uint16_t A_ = 0;
};

struct Component {
    double massFraction;
    Particle particle;

    bool operator==(Component const&) const = default;

    void serialize(auto& ar, unsigned) {
        ar & massFraction & particle;
    }
};

// Compute weights once, then reuse them for every cell and patch. The result
// is in the same units as the input (rho X, D X or mass fractions).
class Projection {
public:
    double operator()(std::span<double const> species, std::size_t cell) const;

private:
    friend class Composition;
    struct Weight {
        std::size_t index;
        double fraction;
    };
    std::size_t count_ = 0;
    std::vector<Weight> weights_;
};

// Number abundances per atomic mass unit of transported material.
struct Abundances {
    double particles = 0, charge = 0;    // As specified, before adding free electrons.
    double nuclei = 0, protons = 0;      // Dissociated and fully ionized.
    bool operator==(Abundances const&) const = default;
};

struct IonAbundance {
    double number;    // Nuclei of this element per unit mass in u.
    int charge;
    bool deuterium = false;    // Separate Z=1 slot for isotope-resolved Saha.
    bool operator==(IonAbundance const&) const = default;
};

template <typename T>
struct Plasma {
    T abar, zbar;
    // Local Saha only. A SIMD pack holds one contiguous list per lane.
    std::span<IonAbundance const> elements{};
    T molecularWeight() const {
        return abar / (1. + zbar);
    }
};

class Composition {
public:
    // For example "{{0.75,H},{0.25,He}},H2". Empty by default for anonymous tracers.
    static Composition parse(std::string_view text);
    std::string format() const;
    std::string metadata(std::size_t speciesCount) const;
    std::size_t size() const {
        return ends_.size();
    }
    bool empty() const {
        return ends_.empty();
    }
    std::span<Component const> operator[](std::size_t index) const {
        auto const end = ends_.at(index);
        auto const start = index == 0 ? 0 : ends_[index - 1];
        return std::span(components_).subspan(start, end - start);
    }

    // particle("H") selects neutral atomic H alone. element("H") also
    // counts hydrogen bound in H2, HD, ions and explicit isotopes.
    Projection particle(std::string_view name) const;
    Projection element(std::string_view name) const;
    struct NuclearWeight {
        std::size_t species, element;
        double number;
        bool operator==(NuclearWeight const&) const = default;
    };
    struct Ionization {
        std::vector<int> charges;
        std::vector<NuclearWeight> weights;
        std::size_t deuterium = std::size_t(-1);
    };
    Ionization ionization(bool separateDeuterium = false) const;
    Abundances const& abundances(std::size_t s) const {
        return weights_.at(s);
    }
    Plasma<double> plasma(std::span<double const> species, std::size_t cell) const;
    double meanMolecularWeight(std::span<double const> species, std::size_t cell,
        bool fullyIonized = false) const;
    // For a reacting inventory, X is a baryon fraction. In particular the
    // free-proton slot has A = 1, independent of the atomic mass of H.
    void useMassNumbers();
    bool operator==(Composition const&) const = default;

    void serialize(auto& ar, unsigned) {
        ar & ends_ & components_;
        // Regenerate derived weights on receipt instead of sending them over HPX.
        if constexpr (requires { ar >> ends_; }) {
            buildWeights();
        }
    }

private:
    void buildWeights();
    Abundances mixture(std::span<double const> species, std::size_t cell) const;
    std::vector<Abundances> weights_;
    Projection project(auto fraction) const;
    std::vector<std::size_t> ends_;
    std::vector<Component> components_;
};

}    // namespace chemistry
