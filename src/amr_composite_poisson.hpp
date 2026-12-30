#pragma once

#include <array>
#include <cstddef>
#include <memory>
#include <span>

namespace amr::distributed {
struct Result;

// Isolated cell-centred FAC solve on the static two-level mesh. Base
// indices are in [0,W). The refined cube uses global level-one indices
// [W/2,3W/2). Covered parents are not independent unknowns.
class CompositePoisson {
public:
    CompositePoisson(int width, double length, double constant, int degree, bool refined);
    ~CompositePoisson();
    // Base slab cuts are always on parent faces, including with odd site counts.
    int firstPlane() const;
    int planeCount() const;
    std::size_t owner(int basePlane) const;
    double spacing() const;
    std::span<double> scalarSource();
    std::span<double> fineSource();
    std::size_t index(int level, int i, int j, int k) const;
    double solve(Result &traffic);
    bool outsideExpansion() const;
    double potential(int level, int i, int j, int k) const;
    std::array<double, 3> acceleration(int level, int i, int j, int k) const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}    // namespace amr::distributed
