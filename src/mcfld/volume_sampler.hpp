#pragma once

#include <array>

#include <boost/container/small_vector.hpp>

#include "mcfld/cut_cell.hpp"

namespace mcfld::cut_cell {

// Borrows vertices from an unchanged region for one emission or census batch.
class VolumeSampler {
    struct Tetrahedron {
        Position const *first;
        Position const *edge; // Two successive face vertices.
        Volume cumulative;
    };

    Position origin;
    // A box contributes two triangles per face. More complex clips may grow.
    boost::container::small_vector<Tetrahedron, 12> tetrahedra;

public:
    explicit VolumeSampler(Polyhedron const &region);
    VolumeSampler(Polyhedron const &&) = delete;
    Position draw(std::array<double, 4> const &random) const;
};

}    // namespace mcfld::cut_cell
