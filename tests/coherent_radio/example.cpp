#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>

#include "coherent_radio.hpp"

namespace {
using namespace radiation::radio;

void row(char const *label, Case const &p, Result const &r) {
    double const e = r.initial;
    double const excess = (r.fields + r.kinetic - e) / e;
    double const scale = 1. / (e * 6);
    auto const peak = std::max_element(r.spectrum.begin(), r.spectrum.end(),
        [](Mode const &a, Mode const &b) { return a.outward < b.outward; });
    std::cout << label << ',' << p.resolution << ',' << p.subcycles << ',' << p.sampling << ','
              << p.width << ',' << p.layer << ',' << p.seed << ',' << e << ',' << r.restAdded << ','
              << excess << ',' << r.gauss << ',' << r.netCharge << ',' << r.longitudinal / e << ','
              << r.transverse / e << ',' << r.kinetic / e << ',' << r.nearFlux / e << ','
              << r.farFlux / e << ',' << r.outward / e << ',' << r.inward / e << ','
              << r.rejected / e << ',' << r.outward * scale << ',' << r.fundamental / e << ','
              << r.correlation << ',' << r.halfLag << ',' << r.fullLag << ',' << r.phaseError << ','
              << (peak == r.spectrum.end() ? 0 : peak->bin) << '\n';
}

void sweep() {
    for (int r : {8, 16, 24, 32}) {
        for (double layer : {0., 6.}) {
            Case const p{.resolution = r, .layer = layer};
            row("mesh", p, run(p));
        }
    }
    for (int sub : {2, 4, 8}) {
        Case const p{.subcycles = sub};
        row("time", p, run(p));
    }
    for (int n : {1, 2, 4, 8, 16}) {
        Case const p{.sampling = n};
        row("sampling", p, run(p));
        Case const noise{.front = Front::noise, .sampling = n};
        row("noise", noise, run(noise));
    }
    for (int w : {2, 4, 6, 8}) {
        Case const p{.width = w};
        row("width", p, run(p));
        Case const bump{.front = Front::localized, .width = w};
        row("localized", bump, run(bump));
        for (unsigned seed : {42u, 56u, 138u, 397u}) {
            Case const shuffled{.front = Front::scrambled, .width = w, .seed = seed};
            row("scrambled", shuffled, run(shuffled));
        }
    }
    for (double layer : {3., 8., 9., 12.}) {
        Case const p{.layer = layer};
        row("slab", p, run(p));
    }
    Case const wide{.padding = 4};
    row("padded", wide, run(wide));
}
}    // namespace

int main(int argc, char **argv) {
    if (argc > 3 || (argc == 3 && std::string_view(argv[2]) != "--sweep")) {
        throw std::invalid_argument("radio_example [packets.csv [--sweep]]");
    }
    std::cout << std::setprecision(10)
              << "case,r,steps_per_cell,ppc,width,layer,seed,E0,rest,energy_error,gauss,charge,"
                 "Ez_energy,Ex_energy,kinetic,flux4,flux5,out,in,rejected,mean_power,"
                 "fundamental,corr_quarter,corr_half,corr_full,propagation_error,peak_bin\n";
    Case const p;
    auto const result = run(p);
    row("ordered", p, result);
    if (argc > 1) {
        std::ofstream output;
        output.exceptions(std::ios::badbit | std::ios::failbit);
        output.open(argv[1]);
        writePackets(output, p, result);
        output.close();
    }
    for (auto const front : {Front::uniform, Front::empty, Front::noise, Front::scrambled}) {
        Case const control{.front = front};
        row(front == Front::uniform   ? "uniform" :
                front == Front::empty ? "empty" :
                front == Front::noise ? "noise" :
                                        "scrambled",
            control, run(control));
    }
    if (argc == 3) {
        sweep();
    }
}
