// Past light-cone maps for a comoving observer at the origin of a periodic box.
#pragma once

#include <array>
#include <cstddef>
#include <map>
#include <optional>
#include <ostream>
#include <vector>

#include "cosmology.hpp"
#include "lightcone_parameters.hpp"

namespace lightcone {

using Vector = std::array<double, 3>;

int resolution(int requested, std::size_t particles);
int nestedPixel(int nside, Vector const &direction);

class Map {
    int nside_;
    int first_ = 0, last_ = -1;
    std::vector<double> dense_;
    std::map<int, double> sparse_;

public:
    explicit Map(int nside);
    void add(Vector const &direction, double weight);
    void write(std::ostream &out) const;
    void clear();
};

// For a subluminal, straight drift in conformal time there is at most one
// crossing per periodic image. Distances are comoving in code length units.
class Shell {
    Map &map_;
    double length_, outer_, inner_;

public:
    Shell(Map &map, double length, double outer, double inner);
    void observe(Vector const &position, Vector const &displacement, double mass) const;
    // Use the drift's stored endpoint when it is available, including any
    // rounding from a fused update and wrapping into the periodic box.
    void observe(Vector const &position, Vector const &displacement, double mass,
        Vector const &wrapped) const;
};

// One instance per evolving ID block. Completed shells are independent
// of the next interval and can be summed even across a change of owners.
class View {
    Parameters const &settings_;
    cosmology::ScaleFactor const &scale_;
    double length_, end_, observer_, time_, radius_;
    int epoch_;
    std::size_t rank_;
    Map map_;

public:
    View(Parameters const &settings, cosmology::ScaleFactor const &scale, double length,
        double end, std::size_t count, int cycle, double time, cosmology::State state,
        std::size_t rank = 0);
    std::optional<Shell> begin(cosmology::Interval const &step);
    bool due(int cycle, bool checkpoint) const;
    void finish(int cycle, bool checkpoint);
};

}    // namespace lightcone
