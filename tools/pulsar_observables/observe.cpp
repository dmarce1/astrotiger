#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <string_view>

#include "packets.hpp"

namespace {

using namespace pulsar::observer;
namespace fs = std::filesystem;

Geometry arguments(char **a) {
    Geometry g{number(a[3]), number(a[4]), number(a[5]), number(a[6]), number(a[7]),
        number<int>(a[8]), number<int>(a[9]), number<int>(a[10]), number(a[11]), number(a[12])};
    require(g.period > 0 && g.exposure > 0 && g.radius > 0 && g.distance > g.radius &&
            g.inclination >= 0 && g.inclination <= 180 && g.low > 0 && g.high > g.low,
        "Invalid geometry, exposure or frequency bounds");
    require(g.angles > 0 && g.phases > 0 && g.bands > 0 &&
            (static_cast<long long>(g.angles) + g.bands) * g.phases <= 4'000'000,
        "Expected positive grid sizes and at most four million total bins");
    return g;
}

std::ofstream output(fs::path const &file) {
    std::ofstream out;
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.open(file);
    out << std::setprecision(17);
    return out;
}

void append(std::ostream &out, Stokes const &s, double factor) {
    out << ',' << s.i << ',' << s.i * factor;
    if (s.unknown || s.i == 0) {
        out << ",,,,,\n";
        return;
    }
    double const linear = std::hypot(s.q, s.u);
    out << ',' << s.q * factor << ',' << s.u * factor << ',' << s.v * factor << ',' << linear / s.i << ',';
    if (linear > 0) {
        out << std::atan2(s.u, s.q) * 180 / tau;
    }
    out << '\n';
}

void writeProducts(fs::path const &dir, Projection const &p, std::string const &first, size_t rows) {
    auto const &g = p.grid;
    auto const &b = p.budget;
    double const factor = p.fluxFactor();
    require(std::isfinite(b.input) && std::isfinite(b.lab) && std::isfinite(factor) && factor > 0,
        "Out of range normalization or energy");
    require(fs::create_directory(dir), "Output directory already exists");
    auto sky = output(dir / "sky.csv");
    auto curve = output(dir / "light_curve.csv");
    auto spectrum = output(dir / "spectrum.csv");
    char const *fields = "phase,energy_erg,I,Q,U,V,linear_fraction,pa_deg\n";
    sky << "mu_lo,mu_hi," << fields;
    curve << fields;
    spectrum << "lo_hz,hi_hz," << fields;
    auto const mu = [&](int j) { return 2. * j / g.angles - 1; };
    for (int j = 0; j < g.angles; ++j) {
        for (int k = 0; k < g.phases; ++k) {
            double const phase = (k + .5) / g.phases;
            auto const &s = p.sky[j * g.phases + k];
            sky << mu(j) << ',' << mu(j + 1) << ',' << phase;
            append(sky, s, factor);
            if (j == p.view) {
                curve << phase;
                append(curve, s, factor);
                for (int l = 0; l < g.bands; ++l) {
                    spectrum << p.edges[l] << ',' << p.edges[l + 1] << ',' << phase;
                    append(spectrum, p.spectra[k * g.bands + l], factor / (p.edges[l + 1] - p.edges[l]));
                }
            }
        }
    }
    sky.close();
    curve.close();
    spectrum.close();
    auto const r = split(first);
    auto budget = output(dir / "budget.csv");
    budget << "schema,frame,escape,provenance,rows,period_s,exposure_s,distance_cm,radius_cm,"
              "inclination_deg,mu_lo,mu_hi,solid_angle_sr,input_erg,lab_erg,blocked_erg,sky_erg,"
              "selected_erg,below_erg,band_erg,above_erg,sky_residual_erg,spectrum_residual_erg\n"
           << r[0] << ',' << r[1] << ',' << r[20] << ',' << r[21] << ',' << rows << ',' << g.period
           << ',' << g.exposure << ',' << g.distance << ',' << g.radius << ',' << g.inclination
           << ',' << mu(p.view) << ',' << mu(p.view + 1) << ',' << p.solidAngle() << ',' << b.input
           << ',' << b.lab << ',' << b.blocked << ',' << b.sky << ',' << b.selected << ',' << b.below
           << ',' << b.band << ',' << b.above << ',' << b.lab - b.blocked - b.sky << ','
           << b.selected - b.below - b.band - b.above << '\n';
    budget.close();
}

bool readLine(std::istream &in, std::string &line) {
    if (!std::getline(in, line)) {
        require(in.eof() && !in.bad(), "Input read failed");
        return false;
    }
    if (line.ends_with('\r')) {
        line.pop_back();
    }
    return true;
}

}    // namespace

int main(int argc, char **argv) {
    size_t line = 0;
    try {
        require(argc == 13 || argc == 14,
            "Usage: observe input.csv new_directory period_s exposure_s distance_cm radius_cm "
            "inclination_deg angles phases bands min_hz max_hz [reviewed_radio_provenance]");
        std::string_view const approval = argc == 14 ? argv[13] : "";
        Projection p(arguments(argv));
        std::ifstream input(argv[1]);
        std::string text, first;
        require(readLine(input, text) && text == header, "Cannot read expected packet header");
        line = 1;
        Row reference{};
        while (readLine(input, text)) {
            ++line;
            Row const row = split(text);
            if (line == 2) {
                first = text;
                reference = split(first);
            }
            require(row[0] == reference[0] && row[1] == reference[1] && row[20] == reference[20] &&
                    row[21] == reference[21], "Mixed source, frame, escape or provenance");
            p.observe(parse(row, p.grid, approval));
        }
        require(line > 1, "No outgoing packets");
        writeProducts(argv[2], p, first, line - 1);
        return 0;
    } catch (std::exception const &e) {
        std::cerr << "observe (after line " << line << ") " << e.what() << '\n';
        return 1;
    }
}
