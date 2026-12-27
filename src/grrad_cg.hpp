#pragma once

#include <cstddef>
#include <memory>

namespace grrad::detail {

// A stencil stores no column indices. X halo entries are appended in
// low/high order, one value per transverse line.
struct DiffusionGrid {
    std::size_t n[3], step[3], count;
    bool split;
#ifdef __CUDACC__
    __host__ __device__
#endif
    std::size_t adjacent(std::size_t i, int d, bool plus) const {
        auto const s = step[d], x = (i / s) % n[d];
        if (split && !d && x == (plus ? n[0] - 1 : 0)) {
            return count + (plus ? count / n[0] : 0) + i / n[0];
        }
        if (plus) return x + 1 < n[d] ? i + s : i - (n[d] - 1) * s;
        return x ? i - s : i + (n[d] - 1) * s;
    }
};

struct Row {
    double mass, diagonal, c[6];
#ifdef __CUDACC__
    __host__ __device__
#endif
    double apply(DiffusionGrid const &grid, std::size_t i, double const *p) const {
        double y = mass * p[i];
        for (int k = 0; k < 6; ++k) {
            if (c[k] != 0) y += c[k] * (p[i] - p[grid.adjacent(i, k / 2, k % 2)]);
        }
        return y;
    }
};

struct Norm {
    double residual, product;
};

// One persistent device workspace for the entire solve.
class DeviceCG {
    struct Storage;
    std::unique_ptr<Storage> data;
public:
    DeviceCG(DiffusionGrid grid, Row const *rows, double const *x, double const *r);
    ~DeviceCG();
    Norm norm();
    void search(double beta, double *traces);
    double apply(double const *halo);
    void update(double alpha);
    void finish(double *x);
};

} // namespace grrad::detail
