// Compile against each revision. Compare --check dumps with cmp before running --time.
#include <algorithm>
#include <charconv>
#include <chrono>
#include <cstddef>
#include <exception>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

#include "amr_layout.hpp"

namespace {

using amr::LayoutMode;
using Clock = std::chrono::steady_clock;

template <int D>
using Tags = std::vector<std::vector<amr::PointD<D>>>;

template <int D>
void run(int pair, int repetitions) {
    int const width = D == 1 ? 2048 : D == 2 ? 128 : 32;
    for (auto const mode : {LayoutMode::patch, LayoutMode::octree}) {
        auto const sample = [&](std::string_view name, Tags<D> const& tags, int n, int block) {
            auto const expected = amr::makeLayout<D>(n, tags, mode, block);
            auto const same = [&](auto const& layout) {
                if (!std::ranges::equal(expected, layout, [](auto const& a, auto const& b) {
                        return a.level == b.level && a.box == b.box;
                    })) {
                    throw std::runtime_error("Changed patch order or geometry");
                }
            };
            auto const label = mode == LayoutMode::patch ? "patch" : "octree";
            if (!repetitions) {
                amr::validateLayout(expected, n, int(tags.size()));
                // A sorted list with one representative per tile must give the same layout.
                auto canonical = tags;
                for (auto& level : canonical) {
                    for (auto& x : level)
                        for (int& i : x)
                            i = i / block * block;
                    std::ranges::sort(level);
                    level.erase(std::unique(level.begin(), level.end()), level.end());
                }
                same(amr::makeLayout<D>(n, std::move(canonical), mode, block));
                std::cout << D << ' ' << label << ' ' << name << ' ' << n << ' ' << block
                          << ' ' << expected.size() << '\n';
                for (auto const& [level, box] : expected) {
                    std::cout << level;
                    for (int d = 0; d < D; ++d)
                        std::cout << ' ' << box.lowerBound(d) << ' ' << box.upperBound(d);
                    std::cout << '\n';
                }
                return;
            }
            std::size_t count = 0, runs = 0;
            for (auto const& level : tags) {
                count += level.size();
                amr::PointD<D> previous;
                previous.fill(-1);
                for (auto x : level) {
                    for (int& i : x)
                        i /= block;
                    runs += x != previous;
                    previous = x;
                }
            }
            // Exclude input generation/copy and output verification from each measurement.
            Clock::duration elapsed{};
            for (int k = 0; k < repetitions; ++k) {
                auto copy = tags;
                auto const start = Clock::now();
                auto const layout = amr::makeLayout<D>(n, std::move(copy), mode, block);
                elapsed += Clock::now() - start;
                same(layout);
            }
            auto const ns = std::chrono::duration_cast<std::chrono::nanoseconds>(elapsed).count();
            std::cout << pair << ',' << D << ',' << label << ',' << name << ',' << n << ','
                      << block << ',' << count << ',' << runs << ',' << expected.size() << ','
                      << repetitions << ',' << ns << '\n';
        };

        sample("smooth", Tags<D>(1), width, 4);
        Tags<D> sparse(2);
        amr::PointD<D> corner{};
        sparse[0].push_back(corner);
        corner.fill(2 * width - 1);
        sparse[1].push_back(corner);
        sample("sparse", sparse, width, 4);

        Tags<D> shock(1), aligned(1), grouped(1), random(1);
        std::mt19937 rng(30239 + D);
        forEach(amr::Region<D>(width), [&](auto x) {
            // Tag both cells of each crossing face. Move the shock by one cell to
            // distinguish a jump inside a tile from one crossing a tile boundary.
            if (x[0] == width / 2) {
                shock[0].push_back(x);
                aligned[0].push_back(x);
                auto y = x;
                ++y[0];
                shock[0].push_back(y);
                --x[0];
                aligned[0].push_back(x);
                ++x[0];
            }
            if (x[0] < width / 4)
                grouped[0].insert(grouped[0].end(), 2 * D, x);
            for (int& i : x)
                i = int(rng() % width);
            random[0].push_back(x);
        });
        sample("shock", shock, width, 4);
        sample("aligned", aligned, width, 4);
        sample("grouped", grouped, width, 4);
        sample("random", random, width, 4);

        if (repetitions)
            continue;
        for (int count : {63, 64, 65}) {
            Tags<D> repeated(2);
            repeated[1].resize(count);
            repeated[1].back()[0] = 1;
            sample("boundary", repeated, 12, 6);
            for (int d = 0; d < D; ++d) {
                for (int invalid : {-1, 24}) {
                    repeated[1].back() = {};
                    repeated[1].back()[d] = invalid;
                    try {
                        amr::makeLayout<D>(12, repeated, mode, 6);
                    } catch (std::invalid_argument const& error) {
                        std::cout << "rejected " << count << ' ' << d << ' ' << invalid << ' '
                                  << error.what() << '\n';
                        continue;
                    }
                    throw std::runtime_error("Out-of-range tag accepted");
                }
            }
        }
        if (mode == LayoutMode::patch)
            sample("wide", sparse, 8192, 2);
    }
}

int number(std::string_view text) {
    int value = 0;
    auto const end = text.data() + text.size();
    auto const result = std::from_chars(text.data(), end, value);
    if (result.ec != std::errc{} || result.ptr != end || value < 0)
        throw std::invalid_argument("Expected a nonnegative integer");
    return value;
}

}    // namespace

int main(int argc, char** argv) try {
    int pair = 0, repetitions = 0;
    if (argc == 4 && std::string_view(argv[1]) == "--time" && (repetitions = number(argv[3]))) {
        pair = number(argv[2]);
        std::cout << "pair,dim,layout,case,width,block,tags,tile_runs,patches,repetitions,total_ns\n";
    } else if (argc != 2 || std::string_view(argv[1]) != "--check") {
        throw std::invalid_argument("Usage: layout_tags --check | --time PAIR REPETITIONS");
    }
    run<1>(pair, repetitions);
    run<2>(pair, repetitions);
    run<3>(pair, repetitions);
    return std::cout.flush() ? 0 : 1;
} catch (std::exception const& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
