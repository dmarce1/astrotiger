#pragma once

#include <cstddef>

#ifdef __CUDACC__
#define GRRAD_INLINE __host__ __device__ inline
#else
#define GRRAD_INLINE inline
#endif

namespace grrad::detail {

using std::size_t;

// Geometry used to map frequency-edge transfers back to densitized fields.
struct Projection {
    double volume, lower[3][3];
};

struct EdgeWeights {
    double left, right;
};

struct Grid {
    size_t cells[3], order[3], stride[3], step[3], nodes, points, fields, bands;
    double derivative[3][4][4], lift[3][4], speed[3], dt;
    bool split, pn, nodal;

    GRRAD_INLINE size_t width() const { return fields * bands; }
    GRRAD_INLINE size_t plane() const { return points / cells[0] / order[0]; }
    GRRAD_INLINE size_t trace(size_t i) const {
        return (i / step[0] / cells[0]) * (nodes / order[0]) + i % nodes / order[0];
    }
    GRRAD_INLINE size_t tracePoint(size_t i) const {
        auto const face = plane(), across = nodes / order[0], side = i / face;
        auto const cell = (i % face / across) * cells[0] + side * (cells[0] - 1);
        return cell * nodes + (i % across) * order[0] + side * (order[0] - 1);
    }
    GRRAD_INLINE size_t neighbor(size_t i, int d, bool plus) const {
        size_t const s = step[d], n = cells[d], x = (i / s) % n;
        size_t const across = (order[d] - 1) * stride[d];
        if (plus) {
            return (x + 1 < n ? i + s : i - (n - 1) * s) - across;
        }
        return (x ? i - s : i + (n - 1) * s) + across;
    }
};

struct Fields {
    double const *u, *flux, *rhs, *halo;
    double const *blue, *red;
    Projection const *projection;
    EdgeWeights const *edge;

    GRRAD_INLINE double drift(Grid const &g, size_t point, size_t band, size_t k) const {
        auto const f = g.fields, index = (point * g.bands + band) * f + k;
        double value = 0;
        if (band) {
            auto const &w = edge[band - 1];
            value = w.left * blue[index - f] + w.right * red[index];
        }
        if (band + 1 < g.bands) {
            auto const &w = edge[band];
            value -= w.left * blue[index] + w.right * red[index + f];
        }
        return value;
    }

    GRRAD_INLINE double rate(Grid const &g, size_t flat) const {
        auto const f = g.fields, width = g.width(), point = flat / width;
        auto const b = flat / f % g.bands, k = flat % f;
        size_t const offset = point * width;
        double value = rhs[flat];
        if (g.bands > 1) {
            auto const &p = projection[point];
            double local = 0;
            if (k == 0 || k >= 4) {
                local = drift(g, point, b, k);
            } else {
                for (size_t a = 0; a < 3; ++a) {
                    double const v = g.pn ? drift(g, point, b, (a + 2) % 3 + 1)
                        / 1.73205080756887729353 : drift(g, point, b, a + 1);
                    local += p.lower[k - 1][a] * v;
                }
            }
            value += p.volume * local;
        }
        for (int d = 0; d < 3; ++d) {
            auto const n = g.order[d], h = g.stride[d], j = point / h % n;
            if (g.cells[d] == 1 && n == 1 && !(d == 0 && g.split)) {
                continue;
            }
            auto const fi = (3 * b + d) * f + k;
            if (n > 1) {
                auto const row = point - j * h;
                for (size_t col = 0; col < n; ++col) {
                    value -= g.derivative[d][j][col] * flux[3 * width * (row + col * h) + fi];
                }
            }
            auto const cell = point / g.step[d] % g.cells[d];
            for (int side = 0; side < 2; ++side) {
                bool const plus = side == 1;
                if (j != (plus ? n - 1 : 0)) {
                    continue;
                }
                double other, opposite;
                if (g.split && d == 0 && cell == (plus ? g.cells[0] - 1 : 0)) {
                    size_t const start = 2 * width * (side * g.plane() + g.trace(point));
                    other = halo[start + b * f + k];
                    opposite = halo[start + width + b * f + k];
                } else {
                    auto const q = g.neighbor(point, d, plus);
                    other = u[q * width + b * f + k];
                    opposite = flux[3 * q * width + fi];
                }
                double const diff = flux[3 * offset + fi] - opposite;
                value += g.lift[d][j] * ((plus ? diff : -diff) + g.speed[d] * (other - u[flat]));
            }
        }
        return g.nodal ? value : u[flat] + g.dt * value;
    }
};

void launchStencil(Grid const &grid, Fields const &fields, double *result);

} // namespace grrad::detail

#undef GRRAD_INLINE
