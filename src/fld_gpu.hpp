// Keep the CUDA interface independent of HPX headers and C++20 host mesh types.
#pragma once

#include <cstddef>
#include <memory>
#include <vector>

#include "fld_graph.hpp"
#include "fld_material.hpp"

namespace fld {

class Composite;

namespace gpu {

struct Topology {
    std::size_t rows;
    std::vector<detail::Edge> const &edges;
    std::vector<detail::Index> const &parent;
    std::vector<detail::Index> const &coarseFace;
};

struct Controls {
    double dx, tolerance, maxDiffusionLength;
    int maxCycles;
};

struct Stats {
    std::size_t cycles = 0;
    double relativeResidual = 0;
};

// One owner, one CUDA stream. Upload and download once per interval.
class Engine {
public:
    Engine(std::vector<Topology> const &, std::vector<detail::Peer> const &,
        std::vector<detail::Width> const &side,
        std::vector<detail::Edge> const &boundary, std::vector<unsigned char> const &axes,
        std::vector<unsigned char> const &borderAxes, Controls controls);
    ~Engine();

    // Only a caller that votes on construction and upload together may
    // request local error reporting. All other loads vote internally.
    enum class LoadCheck { collective, local };
    void load(double const *values, std::size_t groups, bool interleaved,
        double const *spatial = nullptr, MaterialBand const *bands = nullptr, MaterialUnits units = {},
        LoadCheck checkMode = LoadCheck::collective);
    Stats step(double const *extinction, double travel);
    void store(double *values);
    Stats transport(double *values, double const *extinction, double travel);
    // Moving Euler pack. The first two arrays are inverse density and
    // heat. The remaining rows hold velocity and the band energies.
    // Replace only on collective success with [bands, heat] then [dv, work].
    Stats moving(double *pack, std::vector<MaterialBand> const &bands, double const *extinction,
        MaterialUnits units, double dt, double travel, bool fixed, bool absorbs);
    std::size_t bytes() const;
    std::size_t packets() const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

struct Access {
    static Engine &get(Composite &);
};

bool available() noexcept;

}    // namespace gpu
}    // namespace fld
