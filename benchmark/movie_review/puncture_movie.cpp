// Record every epoch of OctoII's moving-puncture test, including t = 0.
#include <cstdio>
#include <exception>
#include <fstream>
#include <string>

#include "schwarzschild_puncture.hpp"

int main(int argc, char **argv) try {
    if (argc != 4) {
        std::fprintf(stderr, "Usage: puncture_movie ELEMENTS_PER_AXIS END CFL\n");
        return 2;
    }
    std::ofstream out;
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.open("puncture.csv");
    fo_ccz4::puncture::evolve(std::stoi(argv[1]), std::stod(argv[2]), 12., std::stod(argv[3]), &out, 1);
    out.close();
    return 0;
} catch (std::exception const &e) {
    std::fprintf(stderr, "%s\n", e.what());
    return 1;
}
