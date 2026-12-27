// Same 3D finite-volume solver as the CLI, with compact movie output.
#include <bit>
#include <cstdio>
#include <string>

#include "problems.hpp"

int main(int argc, char **argv) {
    static_assert(std::endian::native == std::endian::little);
    std::string const name = argc >= 2 ? argv[1] : "";
    bool const preview = argc == 3 && std::string(argv[2]) == "--preview";
    if (name.size() < 7 || name.substr(name.size() - 6, 5) != "_3d_m" ||
        name.back() < '1' || name.back() > '4' || (argc != 2 && !preview)) {
        std::fprintf(stderr, "Expected problem_3d_mN [--preview] with N from 1 to 4\n");
        return 2;
    }
    auto const problem = name.substr(0, name.size() - 6);
    std::string const restart;
    auto const record = [&](int width, double end, int interval) {
        problems::Run run{name, end, preview ? 8 : width, 1, true, preview ? 1 : interval, restart, 0};
        run.movieSlice = true;
        problems::runVolumeRadiation(run);
    };
    if (problem == "crossing_beams") {
        record(64, 6, 24);
    } else if (problem == "double_shadow") {
        record(60, 1.2, 5);
    } else if (problem == "emitting_sphere") {
        record(48, 5, 4);
    } else if (problem == "point_source") {
        record(48, 1, 1);
    } else {
        std::fprintf(stderr, "Unknown movie case\n");
        return 2;
    }
}
