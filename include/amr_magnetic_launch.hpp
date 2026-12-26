#pragma once

#include <array>
#include <cstddef>
#include <functional>
#include <vector>

namespace amr::distributed {

// A batch contains only independent patch interiors. Widths and levels
// suffice because no worker samples beyond its local rectangular boxes.
struct MagneticJob {
    int dimensions, order, width, finest, fineSteps, tick;
    double fineDt, cleaningSpeed;
    std::array<double, 3> background{};
    std::vector<int> shape;
    std::vector<double> data;

    void serialize(auto &ar, unsigned) {
        ar & dimensions & order & width & finest & fineSteps & tick & fineDt & cleaningSpeed &
            background & shape & data;
    }

    size_t bytes() const {
        return (6 + shape.size()) * sizeof(int) + (5 + data.size()) * sizeof(double);
    }
};

struct MagneticTraffic {
    size_t bytes = 0, buffers = 0, cells = 0;
};

std::vector<std::vector<double>> magneticBatches(std::vector<MagneticJob> jobs,
    MagneticTraffic &traffic, std::function<void()> const &local);

}    // namespace amr::distributed
