// Identical preorder walk on host and device. The pair interaction takes
// distances in mesh units. Positions and node bounds are physical.
#pragma once

#include <cmath>

#ifdef __CUDACC__
#define OCTOII_TREEPM_HD __host__ __device__
#else
#define OCTOII_TREEPM_HD
#endif

namespace treepm {

inline constexpr double maxHalf = .125;
inline constexpr unsigned leafSize = 16;
inline constexpr int cutoff = 5, refinement = 4;

struct alignas(16) Body {
    double x[3], mass;    // Negative for a source-only halo.
};

struct Node {
    double mid[3], half;
    Body monopole;
    unsigned begin, end, next;    // Row range and index past this subtree.
};

OCTOII_TREEPM_HD inline double square(double x) {
#ifdef __CUDA_ARCH__
    return __dmul_rn(x, x);    // Preserve the host cutoff predicate.
#else
    return x * x;
#endif
}

template <class Visit>
OCTOII_TREEPM_HD inline void walk(Node const *nodes, Body const *rows, unsigned i,
    double length, double inverse, Visit &&visit) {
    auto const &target = rows[i];
    // Small periodic boxes may contribute several images of one source.
    int lo[3], hi[3];
    double const width = length * inverse;
    double const margin = 64. * 2.220446049250313e-16 * width;
    double const reach = (cutoff + margin) / width;
    for (int d = 0; d < 3; ++d) {
        double const u = target.x[d] / length;
        lo[d] = int(floor(u - reach));
        hi[d] = int(floor(u + reach));
    }
    for (int x = lo[0]; x <= hi[0]; ++x)
        for (int y = lo[1]; y <= hi[1]; ++y)
            for (int z = lo[2]; z <= hi[2]; ++z) {
                int const image[3] = {x, y, z};
                double shift[3], origin[3];
                for (int d = 0; d < 3; ++d) {
                    shift[d] = image[d] < 0 ? image[d] * length : 0.;
                    origin[d] = image[d] > 0 ? target.x[d] - image[d] * length : target.x[d];
                }
                for (unsigned p = 0; p < nodes[0].next;) {
                    auto const &node = nodes[p];
                    double const half = node.half * inverse;
                    double near2 = 0., far2 = 0.;
                    for (int d = 0; d < 3; ++d) {
                        double const delta = fabs((node.mid[d] + shift[d] - origin[d]) * inverse);
                        near2 += square(fmax(0., delta - half));
                        far2 += square(delta + half);
                    }
                    constexpr double limit = double(cutoff * cutoff);
                    // Allow for rounding the box faces. Individual pairs
                    // below always use the exact cutoff.
                    if (near2 > square(cutoff + margin)) {
                        p = node.next;
                        continue;
                    }
                    // Barnes-Hut monopole: side / closest distance < 1/8.
                    // The complete octant must be in the owner's halo and
                    // outside the softened core. Never group a self image.
                    bool const accept = node.end - node.begin > leafSize &&
                        (i < node.begin || i >= node.end) && half <= maxHalf &&
                        near2 > 1. / (refinement * refinement) && 256. * square(half) < near2 &&
                        far2 < square(cutoff - margin);
                    if (!accept && node.next != p + 1) {
                        ++p;
                        continue;
                    }
                    unsigned const end = accept ? node.begin + 1 : node.end;
                    for (unsigned j = node.begin; j < end; ++j) {
                        if (j == i) continue;
                        auto const &source = accept ? node.monopole : rows[j];
                        double dx[3];
                        for (int d = 0; d < 3; ++d)
                            dx[d] = (source.x[d] + shift[d] - origin[d]) * inverse;
                        double const r2 = square(dx[0]) + square(dx[1]) + square(dx[2]);
                        if (r2 < limit) visit(dx, r2, fabs(source.mass));
                    }
                    p = node.next;
                }
            }
}

}    // namespace treepm

#undef OCTOII_TREEPM_HD
