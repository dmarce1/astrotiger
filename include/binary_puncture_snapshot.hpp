// Stream an inscribed Cartesian octant for the existing offline horizon
// solver in benchmark/movie_review/mergers. No 3D volume is retained.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <ostream>
#include <stdexcept>
#include <vector>

#include "binary_puncture.hpp"

namespace fo_ccz4::binary {

inline void writeOctant(std::ostream &out, Frame const &frame) {
    auto const x = frame.axis;
    int const n = int(x.size());
    if (n < 16 || n > 4096 || frame.values.size() != x.size() * x.size() ||
        !std::is_sorted(x.begin(), x.end()) || !(x.front() > 0) || !std::isfinite(x.back()) ||
        std::adjacent_find(x.begin(), x.end()) != x.end()) {
        throw std::invalid_argument("Invalid binary snapshot");
    }
    // Crop all axes equally so the largest cylindrical radius has a full
    // six-point interpolant. Cropping preserves the ninth-power mapping.
    int m = n;
    while (m && std::sqrt(2.) * x[m - 1] > x[n - 3])
        --m;
    if (!m)
        throw std::invalid_argument("Empty binary snapshot");
    double const h = frame.centralSpacing;
    double const f = double(m) / n, f2 = f * f, f4 = f2 * f2;
    double const edge = m * h + (frame.edge - n * h) * (f4 * f4 * f);
    auto const &a = frame.diagnostics;
    double const header[]{double(m), 0., h, edge, a.time, 0.5 * a.separation, 0.};
    out.write(reinterpret_cast<char const *>(header), sizeof header);
    std::vector<std::array<float, 15>> row(m);
    for (int k = 0; k < m; ++k) {
        for (int j = 0; j < m; ++j) {
            double const rho = std::hypot(x[j], x[k]);
            double const c = x[j] / rho, s = x[k] / rho;
            int const start = int(std::lower_bound(x.begin(), x.end(), rho) - x.begin()) - 3;
            if (start + 6 > n)
                throw std::invalid_argument("Snapshot radius outside cylindrical mesh");
            auto radius = [&](int l) { return l < 0 ? -x[-l - 1] : x[l]; };
            std::array<double, 6> weights{};
            for (int l = start; l < start + 6; ++l) {
                double w = 1;
                for (int b = start; b < start + 6; ++b) {
                    if (l != b)
                        w *= (rho - radius(b)) / (radius(l) - radius(b));
                }
                weights[l - start] = w;
            }
            for (int i = 0; i < m; ++i) {
                std::array<double, 15> v{};
                for (int b = 0; b < 6; ++b) {
                    int const l = start + b;
                    double const w = weights[b];
                    auto const &u = frame.values[(l < 0 ? -l - 1 : l) * n + i];
                    v[0] += w * std::exp(u[logPhi]);
                    v[1] += w * u[K];
                    v[14] += w * std::exp(u[logAlpha]);
                    for (int q : {2, 8}) {
                        int const base = q == 2 ? 0 : firstPde;
                        v[q] += w * u[base];
                        v[q + 1] += (l < 0 ? -w : w) * u[base + 1];
                        v[q + 3] += w * u[base + 3];
                        v[q + 5] += w * u[base + 5];
                    }
                }
                // Rotate both symmetric tensors from (x,rho,0) to (x,y,z).
                for (int q : {2, 8}) {
                    double const r = v[q + 1], yy = v[q + 3], zz = v[q + 5];
                    v[q + 1] = c * r;
                    v[q + 2] = s * r;
                    v[q + 3] = c * c * yy + s * s * zz;
                    v[q + 4] = c * s * (yy - zz);
                    v[q + 5] = s * s * yy + c * c * zz;
                }
                for (int q = 0; q < 15; ++q)
                    row[i][q] = float(v[q]);
                if (!(row[i][0] > 0 && row[i][14] > 0) ||
                    !std::all_of(
                        row[i].begin(), row[i].end(), [](float y) { return std::isfinite(y); })) {
                    throw std::domain_error("Invalid interpolated binary sample");
                }
            }
            out.write(reinterpret_cast<char const *>(row.data()), m * 15 * sizeof(float));
        }
    }
    if (!out)
        throw std::runtime_error("Failed binary snapshot write");
}

}    // namespace fo_ccz4::binary
