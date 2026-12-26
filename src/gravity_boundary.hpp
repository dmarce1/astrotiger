#pragma once

#include <array>
#include <cstddef>
#include <memory>
#include <span>
#include <vector>

#include "gravity.hpp"

namespace gravity::detail {

// Padded cell centers 1..n, plus one or two ghost layers. Faces use
// cyclic axes (normal, row, column), e.g. (y,z,x) for a y face.
struct Mesh {
    int n, layers, pitch;
    std::array<std::size_t, 3> stride;
    std::vector<double> phi;

    Mesh(int width, int ghosts)
      : n(width)
      , layers(ghosts)
      , pitch(n + 2 * layers)
      , stride{std::size_t(pitch) * pitch, std::size_t(pitch), 1}
      , phi(stride[0] * pitch) {}

    std::size_t index(int i, int j, int k) const {
        return (i + layers - 1) * stride[0] + (j + layers - 1) * stride[1] + (k + layers - 1);
    }

    std::size_t face(int f, int row, int col, int depth = 0) const {
        int const axis = f / 2;
        return (f % 2 ? n + layers - depth : layers - 1 + depth) * stride[axis] +
            (row + layers) * stride[(axis + 1) % 3] + (col + layers) * stride[(axis + 2) % 3];
    }
};

// Fold the scaled density moments once. Each field differentiates the same
// truncated exterior potential with respect to physical target coordinates.
class Multipoles {
public:
    static double peak(MultipoleMoments const &raw);
    Multipoles(int width, std::span<double const> source, int degree);
    Multipoles(int width, MultipoleMoments &&raw, int degree, double scale);
    bool outside() const {
        return outside_;
    }
    void fill(Mesh &mesh, std::array<int, 3> derivative, double length) const;

private:
    static MultipoleMoments gridMoments(int n, std::span<double const> source, int degree);
    int width_, degree_;
    bool outside_ = false;
    std::vector<std::array<double, 2>> moments_;
    friend bool multipole(Mesh &mesh, std::span<double const> source, int degree);
};

// The scalar stencil needs face ghosts only.
bool multipole(Mesh &mesh, std::span<double const> source, int degree);

#ifdef ASTROTIGER_JAMES
class James {
public:
    James(int n, int layers);
    ~James();
    void apply(Mesh& mesh);

private:
    struct Data;
    std::unique_ptr<Data> data_;
};
#endif

}    // namespace gravity::detail
