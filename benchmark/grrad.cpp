#include <charconv>
#include <exception>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string_view>

#include "grrad_run.hpp"

namespace {
template <class T>
T parse(std::string_view arg) {
    T value{};
    auto const end = arg.data() + arg.size();
    auto const result = std::from_chars(arg.data(), end, value);
    if (result.ec != std::errc{} || result.ptr != end) {
        throw std::invalid_argument("Invalid grrad numeric argument");
    }
    return value;
}
} // namespace

int main(int argc, char **argv) {
    try {
        if (argc < 2 || argc > 5) {
            throw std::invalid_argument("Usage: grrad <mode> [cells [finalTime [profile.csv]]]");
        }
        auto const cells = argc > 2 ? parse<std::size_t>(argv[2]) : 32;
        double const time = argc > 3 ? parse<double>(argv[3]) : 0.05;
        std::ofstream file;
        if (argc == 5) {
            file.exceptions(std::ios::badbit | std::ios::failbit);
            file.open(argv[4]);
        }
        grrad::run(argv[1], cells, time, std::cout, argc == 5 ? &file : nullptr);
        if (file.is_open()) {
            file.close();
        }
        return 0;
    } catch (std::exception const &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
