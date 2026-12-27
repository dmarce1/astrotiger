#pragma once

#include <cstddef>
#include <span>
#include <string>
#include <string_view>
#include <vector>

#include "spacetime.hpp"

namespace manufactured {

struct Block {
    std::string_view name;
    std::size_t start{}, size{};

    explicit operator bool() const {
        return size != 0;
    }
    template <class T>
    auto operator()(std::span<T> row) const {
        return row.subspan(start, size);
    }
};

// Only active fields occupy rows. Each block owns its conserved quantities,
// while local interactions may add rates to several blocks.
struct Physics {
    std::size_t fields = 0;
    Block gas, metric, light, fuel, heat;
    bool poisson = false, magnetic = false;

    explicit Physics(std::string const& selection);
    std::vector<Block> blocks() const;
    double density(In state, double phase) const;
    void exact(double phase, double acceleration, Out state, Out flux, Out source) const;
    void volume(In state, In gradient, double phase, double acceleration, Out rate) const;
    void face(In left, In right, double invDx, Out dl, Out dr) const;
};

inline constexpr double densityAmplitude = 0.08;
inline constexpr double gravitationalConstant = 1.0;

}    // namespace manufactured
