// Spherical mean of the total-degree quadratic DG density on OctoII leaf patches.
// Compile with h5c++ -O3 -std=c++20 radial.cpp -o radial
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

#include <H5Cpp.h>

void require(bool ok) {
    if (!ok) {
        throw std::runtime_error("Invalid Sedov checkpoint or inconsistent comparison");
    }
}

using Point = std::array<double, 3>;
struct Cell {
    int width;
    std::array<double, 10> rho;
};
struct Snapshot {
    double time;
    int maxWidth;
    std::vector<int> owners;
    std::vector<Cell> cells;
    Snapshot(char const *path, bool spin) {
        H5::H5File file(path, H5F_ACC_RDONLY);
        auto const read = [&](char const *key) {
            double value;
            file.openAttribute(key).read(H5::PredType::NATIVE_DOUBLE, &value);
            return value;
        };
        require(read("dimensions") == 3 && read("order") == 3);
        time = read("time");
        require(time == 0.01 && read("base_width") == 16);
        // The pinned Sedov runs predate the OctoII checkpoint name.
        char const *versionKey = "octoII_amr_version";
        if (!file.attrExists(versionKey)) {
            versionKey = "astro" "tiger_amr_version";
        }
        require(read(versionKey) == (spin ? 3 : 2));
        if (spin) {
            for (auto const axis : {"omega_x", "omega_y", "omega_z"}) {
                require(std::abs(read(axis) * time * std::sqrt(3.) - std::numbers::pi / 2) < 1.e-14);
            }
        }
        int const base = int(read("base_width"));
        maxWidth = base << int(read("max_level"));
        owners.assign(maxWidth * maxWidth * maxWidth, -1);
        auto layout = file.openDataSet("patches");
        std::vector<std::array<int, 7>> boxes(int(read("patch_count")));
        require(layout.getSpace().getSimpleExtentNpoints() == 7 * int(boxes.size()));
        layout.read(boxes.data(), H5::PredType::NATIVE_INT);
        auto density = file.openDataSet("rho");
        hsize_t dims[2];
        require(density.getSpace().getSimpleExtentNdims() == 2);
        density.getSpace().getSimpleExtentDims(dims);
        require(dims[0] == 10);
        std::vector<double> modes(10 * dims[1]);
        density.read(modes.data(), H5::PredType::NATIVE_DOUBLE);
        long double mass = 0;
        double minimum = 1e100, maximum = 0;
        for (auto const &box : boxes) {
            int const width = base << box[0];
            int const span = maxWidth / width;
            for (int i = box[1]; i < box[4]; ++i)
            for (int j = box[2]; j < box[5]; ++j)
            for (int k = box[3]; k < box[6]; ++k) {
                int const index = int(cells.size());
                Cell c{width, {}};
                for (int m = 0; m < 10; ++m) {
                    c.rho[m] = modes.at(m * dims[1] + index);
                    require(std::isfinite(c.rho[m]));
                }
                minimum = std::min(minimum, c.rho[0]);
                maximum = std::max(maximum, c.rho[0]);
                mass += c.rho[0] / (width * width * width);
                cells.push_back(c);
                for (int x = i * span; x < (i + 1) * span; ++x)
                for (int y = j * span; y < (j + 1) * span; ++y)
                for (int z = k * span; z < (k + 1) * span; ++z) {
                    int &owner = owners.at((x * maxWidth + y) * maxWidth + z);
                    require(owner == -1);
                    owner = index;
                }
            }
        }
        require(cells.size() == dims[1] && std::ranges::min(owners) >= 0);
        require(std::abs(mass - 1) < 1e-10 && minimum > 0);
        std::cerr << path << " time " << read("time") << " leaf cells " << cells.size()
                  << " mass " << double(mass) << " means " << minimum << " .. " << maximum << '\n';
    }
    double sample(Point const &p) const {
        int const idx = (int(p[0] * maxWidth) * maxWidth + int(p[1] * maxWidth)) * maxWidth
                      + int(p[2] * maxWidth);
        Cell const &c = cells[owners[idx]];
        auto const local = [&](double x) {
            double const u = x * c.width;
            return 2 * (u - int(u)) - 1;
        };
        double const x = local(p[0]), y = local(p[1]), z = local(p[2]);
        auto const p2 = [](double u) { return (3 * u * u - 1) / 2; };
        auto const &a = c.rho;
        // Graded lexicographic ordering from dg/dg_tables.hpp, last index fastest.
        return a[0] + a[1]*z + a[2]*y + a[3]*x + a[4]*p2(z) + a[5]*y*z
             + a[6]*p2(y) + a[7]*x*z + a[8]*x*y + a[9]*p2(x);
    }
};

int main(int argc, char **argv) {
    if (argc != 4) return 2;
    Snapshot const fixed(argv[1], false), rotating(argv[2], true);
    require(fixed.time == rotating.time && fixed.maxWidth == rotating.maxWidth);
    int const n = std::stoi(argv[3]);
    require(n > 0);
    std::vector<Point> dirs(n);
    for (int i = 0; i < n; ++i) {
        double const z = 1.0 - (2.0 * i + 1) / n;
        double const phi = (i + 0.5) * std::numbers::pi * (3 - std::sqrt(5.0));
        double const r = std::sqrt(1 - z*z);
        dirs[i] = {r * std::cos(phi), r * std::sin(phi), z};
    }
    std::cout << std::setprecision(16)
              << "radius,rho_fixed,rho_rotating,rotating_minus_fixed\n";
    // Use the same directions in each mesh basis. Rotation preserves radius and area.
    for (int i = 1; i <= 200; ++i) {
        double const radius = i / 400.;
        double sumA = 0, sumB = 0;
        for (auto const &u : dirs) {
            Point const p{0.5 + radius*u[0], 0.5 + radius*u[1], 0.5 + radius*u[2]};
            sumA += fixed.sample(p);
            sumB += rotating.sample(p);
        }
        std::cout << radius << ',' << sumA/n << ',' << sumB/n << ',' << (sumB-sumA)/n << '\n';
    }
}
