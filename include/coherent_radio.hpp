// A local, strongly magnetized 2D experiment. See docs/coherent_radio.md.
#pragma once

#include <iosfwd>
#include <vector>

namespace radiation::radio {

enum class Front { ordered, uniform, scrambled, noise, localized, empty };

struct Case {
    Front front = Front::ordered;
    int resolution = 16;    // cells per gap height h
    int subcycles = 2;      // steps per cell light crossing
    int sampling = 4;       // pairs per occupied cell
    int width = 4;          // transverse period in h
    double layer = 6;       // overlying pair frequency in c/h, zero for vacuum
    unsigned seed = 42;
    int padding = 0;    // extra longitudinal vacuum on each side, in h
};

struct Mode {
    int order, bin;
    double nx, nz, outward, inward;    // energy in units F^2 h^3/(4 pi)
};

struct Result {
    double initial, fields, kinetic, restAdded, gauss, netCharge;
    double longitudinal, transverse;    // final electric energy along and across the guide
    double nearFlux, farFlux;           // signed fluence integrated over width and one h in y
    double outward, inward, rejected, phaseError, correlation, halfLag, fullLag, fundamental;
    std::vector<double> voltage;    // x-mean, in F h
    std::vector<Mode> spectrum;
};

// Fixed h = 100 cm, E = F * code field, F = m_e c^2 / (e h).
// Run for 10 h/c. Plan creation for local FFTW is serial.
Result run(Case const &problem);

// Independent one-dimensional polar_cap_gap discharge, from pair release.
struct Reference {
    std::vector<double> voltage;
    double transportedDrop = 0;    // independent integral of signed link transport
    int bisections = 0;
};
Reference tubeReference(Case const &problem);

// Only synthetic control packets, never verified magnetospheric escape.
void writePackets(std::ostream &output, Case const &problem, Result const &result);

}    // namespace radiation::radio
