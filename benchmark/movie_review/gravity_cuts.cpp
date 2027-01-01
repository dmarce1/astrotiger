// Private benchmark driver, compiled with the generated stage hooks.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "amr_layout.hpp"
#include "gravity_cuts.inc"

int main(int argc, char **argv) try {
    if (argc != 6) throw std::invalid_argument("mode width intervals end fixed|amr|full");
    std::string const mode(argv[1]), mesh(argv[5]);
    int const width = std::stoi(argv[2]);
    problems::frames = std::stoi(argv[3]);
    double const end = std::stod(argv[4]);
    bool const binary = mode == "control" || mode == "driven";
    problems::allFine = mesh == "full";
    problems::adaptive = mesh == "amr" || problems::allFine;
    if ((!binary && mode != "jeans_stable" && mode != "jeans_unstable") ||
        (problems::adaptive ? !binary : mesh != "fixed") || problems::frames < 1 ||
        !(end > 0 && end <= 2) || width < 32 || width % 4 || width > 128)
        throw std::invalid_argument("Invalid gravity movie inputs");
    std::string const blank;
    std::string const name = binary ? "synchronized_binary" : mode;
    problems::Run const run{name, end, width, 2, false, 0, blank, 0};
    problems::Evolution sim(run);
    sim.evolve(end, mode == "driven", false);
} catch (std::exception const &e) {
    std::fprintf(stderr, "%s\n", e.what());
    return 1;
}
