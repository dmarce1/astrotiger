// The bounded Cartesian specialization of cut_cell.cpp keeps its corner,
// plane, triangulation and first-seen vertex order. See docs/MCFLD.md.
#include <algorithm>
#include <cmath>
#include <cstddef>

#include <cuda_runtime.h>

#include "../cuda_common.cuh"
#include "cuda_geometry.hpp"

namespace mcfld::cuda_geometry {
namespace {

constexpr double roundoff = 0x1p-48;    // 16 binary64 epsilons

__device__ Point sub(Point a, Point b) {
    return {{a.v[0] - b.v[0], a.v[1] - b.v[1], a.v[2] - b.v[2]}};
}

__device__ double dot(Point a, Point b) {
    return a.v[0] * b.v[0] + a.v[1] * b.v[1] + a.v[2] * b.v[2];
}

__device__ Point cross(Point a, Point b) {
    return {{a.v[1] * b.v[2] - a.v[2] * b.v[1],
        a.v[2] * b.v[0] - a.v[0] * b.v[2], a.v[0] * b.v[1] - a.v[1] * b.v[0]}};
}

// Match the scaled three-argument hypot used by the host.
__device__ double norm(Point p) {
    double const m = fmax(fabs(p.v[0]), fmax(fabs(p.v[1]), fabs(p.v[2])));
    if (!m)
        return 0.;
    for (int d = 0; d < 3; ++d)
        p.v[d] /= m;
    return m * sqrt(dot(p, p));
}

__device__ Plane flip(Plane plane) {
    for (int d = 0; d < 3; ++d)
        plane.normal.v[d] = -plane.normal.v[d];
    plane.offset = -plane.offset;
    return plane;
}

__device__ double distance(Plane const &plane, Point const &p, double tol) {
    double s = -plane.offset, c = 0.;
    for (int d = 0; d < 3; ++d) {
        double const term = plane.normal.v[d] * p.v[d];
        double const next = s + term;
        c += fabs(s) >= fabs(term) ? (s - next) + term : (term - next) + s;
        s = next;
    }
    return fabs(s + c) <= tol ? 0. : s + c;
}

__device__ Point intersect(Point a, Point b, double da, double db) {
    bool reverse = fabs(db) < fabs(da);
    if (fabs(db) == fabs(da)) {
        for (int d = 0; d < 3; ++d) {
            if (a.v[d] != b.v[d]) {
                reverse = b.v[d] < a.v[d];
                break;
            }
        }
    }
    Point const start = reverse ? b : a;
    Point const delta = reverse ? sub(a, b) : sub(b, a);
    double const f = reverse ? db / (db - da) : da / (da - db);
    Point p;
    for (int d = 0; d < 3; ++d)
        p.v[d] = fma(f, delta.v[d], start.v[d]);
    return p;
}

__device__ bool nearPoint(Point a, Point b, double tol) {
    return fabs(a.v[0] - b.v[0]) <= tol && fabs(a.v[1] - b.v[1]) <= tol &&
        fabs(a.v[2] - b.v[2]) <= tol;
}

__device__ double scale(Point const *p, int n) {
    double width = 0.;
    for (int d = 0; d < 3; ++d) {
        double lo = p[0].v[d], hi = lo;
        for (int i = 1; i < n; ++i) {
            lo = fmin(lo, p[i].v[d]);
            hi = fmax(hi, p[i].v[d]);
        }
        width = fmax(width, hi - lo);
    }
    return width;
}

__device__ Point average(Point const *p, int n) {
    Point center = p[0];
    for (int d = 0; d < 3; ++d) {
        double sum = 0.;
        for (int i = 1; i < n; ++i)
            sum += p[i].v[d] - center.v[d];
        center.v[d] += sum / n;
    }
    return center;
}

struct Loop {
    Point p[12];
    int n;

    __device__ bool append(Point x, double tol) {
        for (int i = 0; i < n; ++i)
            if (nearPoint(p[i], x, tol))
                return true;
        if (n == 12)
            return false;
        p[n++] = x;
        return true;
    }

    __device__ void face(Point lo, double h, int axis, int sign) {
        n = 4;
        if (sign > 0)
            lo.v[axis] += h;
        for (int i = 0; i < 4; ++i) {
            Point &v = p[sign > 0 ? i : 3 - i];
            v = lo;
            if (i == 1 || i == 2)
                v.v[(axis + 1) % 3] += h;
            if (i >= 2)
                v.v[(axis + 2) % 3] += h;
        }
    }

    __device__ double area(Point *center = nullptr) const {
        double total = 0.;
        Point sum{};
        for (int i = 1; i + 1 < n; ++i) {
            Point const a = sub(p[i], p[0]), b = sub(p[i + 1], p[0]);
            double const w = .5 * norm(cross(a, b));
            total += w;
            if (center)
                for (int d = 0; d < 3; ++d)
                    sum.v[d] += w * (a.v[d] + b.v[d]) / 3.;
        }
        if (center && total > 0.)
            for (int d = 0; d < 3; ++d)
                center->v[d] = p[0].v[d] + sum.v[d] / total;
        return total;
    }

    __device__ void clean(double tol) {
        for (int i = 0; n > 3 && i < n;) {
            Point const a = sub(p[i], p[i ? i - 1 : n - 1]);
            Point const b = sub(p[i + 1 == n ? 0 : i + 1], p[i]);
            if (norm(cross(a, b)) <= tol * (norm(a) + norm(b))) {
                --n;
                for (int j = i; j < n; ++j)
                    p[j] = p[j + 1];
                i = 0;
            } else {
                ++i;
            }
        }
        if (n < 3 || area() == 0.)
            n = 0;
    }

    __device__ void order(Point normal, double extent, double tol) {
        if (n < 3) {
            n = 0;
            return;
        }
        Point const center = average(p, n);
        int k = 0;
        for (int d = 1; d < 3; ++d)
            if (fabs(normal.v[d]) < fabs(normal.v[k]))
                k = d;
        Point axis{};
        axis.v[k] = 1.;
        Point tangent = cross(axis, normal);
        double const size = norm(tangent);
        for (int d = 0; d < 3; ++d)
            tangent.v[d] /= size;
        Point const other = cross(normal, tangent);
        double angles[12];
        for (int i = 0; i < n; ++i) {
            Point const value = p[i], r = sub(value, center);
            double const key = atan2(dot(r, other) / extent, dot(r, tangent) / extent);
            int j = i;
            while (j && key < angles[j - 1]) {
                p[j] = p[j - 1];
                angles[j] = angles[j - 1];
                --j;
            }
            angles[j] = key;
            p[j] = value;
        }
        clean(tol);
    }
};

__device__ bool clip(Loop const &src, Plane const &plane, double tol, Loop &out,
    Loop *cap = nullptr) {
    out.n = 0;
    if (!src.n)
        return true;
    double da = distance(plane, src.p[src.n - 1], tol);
    Point first{};
    bool wrap = false;
    for (int i = 0; i < src.n; ++i) {
        Point const b = src.p[i];
        double const db = distance(plane, b, tol);
        if ((da < 0.) != (db < 0.)) {
            Point const hit = intersect(src.p[i ? i - 1 : src.n - 1], b, da, db);
            if (!out.append(hit, tol))
                return false;
            if (cap) {
                // The cap walks the closing edge last, the clipped face first.
                if (!i) {
                    wrap = true;
                    first = hit;
                } else if (!cap->append(hit, tol)) {
                    return false;
                }
            }
        }
        if (db >= 0. && !out.append(b, tol))
            return false;
        da = db;
    }
    out.clean(tol);
    return !wrap || cap->append(first, tol);
}

__device__ bool extentOfBox(Point lo, double h, double &extent) {
    extent = 0.;
    for (int d = 0; d < 3; ++d) {
        double const hi = lo.v[d] + h;
        if (!isfinite(hi) || !(hi > lo.v[d]))
            return false;
        extent = fmax(extent, hi - lo.v[d]);
    }
    return true;
}

// One plane through a cube has eight candidate corners and twelve edges.
// Keep triangle order independently of tolerance-based origin selection.
struct Solid {
    Point p[20];
    unsigned char indices[7][12], lengths[7];
    int n, faces;

    __device__ bool add(Loop const &loop) {
        if (!loop.n)
            return true;
        if (faces == 7)
            return false;
        lengths[faces] = loop.n;
        for (int i = 0; i < loop.n; ++i) {
            int j = 0;
            while (j < n && !nearPoint(p[j], loop.p[i], 0.))
                ++j;
            if (j == n) {
                if (n == 20)
                    return false;
                p[n++] = loop.p[i];
            }
            indices[faces][i] = j;
        }
        ++faces;
        return true;
    }

    __device__ double measure(Point *center) const {
        if (!n)
            return 0.;
        double const tol = roundoff * scale(p, n);
        unsigned char unique[20];
        int count = 0;
        Point sum{};
        for (int i = 0; i < n; ++i) {
            int j = 0;
            while (j < count && !nearPoint(p[unique[j]], p[i], tol))
                ++j;
            if (j == count) {
                unique[count++] = i;
                for (int d = 0; d < 3; ++d)
                    sum.v[d] += p[i].v[d] - p[0].v[d];
            }
        }
        Point origin = p[0];
        for (int d = 0; d < 3; ++d)
            origin.v[d] += sum.v[d] / count;
        double total = 0.;
        Point moment{};
        for (int f = 0; f < faces; ++f) {
            auto const *ids = indices[f];
            Point const a = sub(p[ids[0]], origin);
            for (int j = 1; j + 1 < lengths[f]; ++j) {
                Point const b = sub(p[ids[j]], origin), c = sub(p[ids[j + 1]], origin);
                double const w = dot(a, cross(b, c)) / 6.;
                total += w;
                if (center)
                    for (int d = 0; d < 3; ++d)
                        moment.v[d] += w * (a.v[d] + b.v[d] + c.v[d]) / 4.;
            }
        }
        if (center && total != 0.)
            for (int d = 0; d < 3; ++d)
                center->v[d] = origin.v[d] + moment.v[d] / total;
        return fabs(total);
    }
};

__device__ double volume(Point lo, double h, double extent, Plane const &plane, Point *center) {
    double const tol = roundoff * extent;
    bool pos = false, neg = false;
    for (int i = 0; i < 8; ++i) {
        Point p = lo;
        for (int d = 0; d < 3; ++d)
            if (i & (1 << d))
                p.v[d] += h;
        double const s = distance(plane, p, tol);
        pos |= s > 0.;
        neg |= s < 0.;
    }
    if (neg && !pos)
        return 0.;
    Solid solid;
    solid.n = solid.faces = 0;
    Loop cap, face, part;
    cap.n = 0;
    for (int f = 0; f < 6; ++f) {
        face.face(lo, h, f / 2, 2 * (f % 2) - 1);
        if (neg && !clip(face, plane, tol, part, &cap))
            return -1.;
        if (!solid.add(neg ? part : face))
            return -1.;
    }
    cap.order(flip(plane).normal, extent, tol);
    return solid.add(cap) ? solid.measure(center) : -1.;
}

__device__ bool split(Cell const &cell, double threshold, double minimum, int fixed, Region &r) {
    r.center = cell.center;
    r.plane.normal.v[0] = 1.;
    if (fixed >= 0) {
        r.fraction = fixed;
        return true;
    }
    double const h = cell.width;
    double const tau = cell.mean * h;
    double excursion = 0.;
    Point gradient;
    for (int d = 0; d < 3; ++d) {
        double const change = cell.slope.v[d] * h;
        gradient.v[d] = change / h;
        excursion += .5 * fabs(change);
    }
    if (tau - excursion >= threshold) {
        r.fraction = 1.;
        return true;
    }
    if (tau + excursion <= threshold)
        return true;
    double const size = norm(gradient);
    if (!(size > 0.)) {
        r.fraction = tau >= threshold;
        return true;
    }
    Plane &p = r.plane;
    p.offset = (threshold - tau) / size;
    Point lower;
    for (int d = 0; d < 3; ++d) {
        p.normal.v[d] = gradient.v[d] / size;
        p.offset += p.normal.v[d] * cell.center.v[d];
        lower.v[d] = cell.center.v[d] - .5 * h;
    }
    // Plane construction in the CPU reference normalizes a second time.
    double const length = norm(p.normal);
    double extent;
    if (!(length > 0.) || !isfinite(length) || !isfinite(p.offset) ||
        !extentOfBox(lower, h, extent))
        return false;
    for (int d = 0; d < 3; ++d)
        p.normal.v[d] /= length;
    p.offset /= length;
    Point centroid;
    double const a = volume(lower, h, extent, p, &centroid);
    if (a == 0.)
        return true;
    double const b = volume(lower, h, extent, flip(p), nullptr);
    if (!(a > 0.) || !(b >= 0.) || !(cell.volume > 0.))
        return false;
    double const stream = b / cell.volume;
    double const fraction = a <= b ? a / cell.volume : 1. - stream;
    if (!(fraction >= 0. && fraction <= 1. + 0x1p-46))
        return false;
    if (fraction >= 1. || b == 0.) {
        r.fraction = 1.;
    } else if (minimum > 0. && stream <= minimum) {
        r.fraction = 1.;
        r.regularized = stream;
    } else {
        r.cut = 1;
        r.fraction = fraction;
        r.center = centroid;
    }
    return true;
}

__device__ bool section(Aperture const &job, double extent, Loop &out) {
    Plane const &plane = job.planes[0];
    double const tol = roundoff * extent;
    out.n = 0;
    Loop face;
    for (int f = 0; f < 6; ++f) {
        face.face(job.lower, job.width, f / 2, 2 * (f % 2) - 1);
        double da = distance(plane, face.p[0], tol);
        for (int i = 0; i < 4; ++i) {
            Point const a = face.p[i], b = face.p[(i + 1) % 4];
            double const db = distance(plane, b, tol);
            if (da == 0. && !out.append(a, tol))
                return false;
            if (da != 0. && db != 0. && (da < 0.) != (db < 0.) &&
                !out.append(intersect(a, b, da, db), tol))
                return false;
            da = db;
        }
    }
    out.order(flip(plane).normal, extent, tol);
    return true;
}

__device__ bool surface(Aperture const &job, Surface &out) {
    double extent;
    if (!extentOfBox(job.lower, job.width, extent))
        return false;
    Loop a, b;
    if (job.axis < 0) {
        if (!section(job, extent, a))
            return false;
    } else {
        a.face(job.lower, job.width, job.axis, job.side);
        if (job.count && !clip(a, job.planes[0], roundoff * scale(a.p, a.n), b))
            return false;
        if (job.count == 2 && b.n && !clip(b, job.planes[1], roundoff * scale(b.p, b.n), a))
            return false;
        if (job.count == 2 && !b.n)
            a.n = 0;
    }
    Loop &poly = job.axis >= 0 && job.count == 1 ? b : a;
    if (poly.n > 9)
        return false;
    out.count = poly.n;
    if (!poly.n)
        return true;
    if (job.image != 1) {
        out.area = poly.area(&out.center);
        for (int i = 0; i < poly.n; ++i)
            out.vertices[i] = poly.p[i];
    }
    if (job.image) {
        // Recompute the reciprocal moment after translation and winding
        // reversal. Coupled faces share the first area exactly.
        Loop &rev = &poly == &a ? b : a;
        rev.n = poly.n;
        for (int i = 0; i < poly.n; ++i) {
            rev.p[i] = poly.p[poly.n - 1 - i];
            rev.p[i].v[job.axis] -= job.shift;
        }
        if (job.image == 1) {
            out.area = rev.area(&out.center);
            for (int i = 0; i < rev.n; ++i)
                out.vertices[i] = rev.p[i];
        } else if (!(rev.area(&out.reciprocalCenter) > 0.)) {
            return false;
        }
    }
    return isfinite(out.area);
}

__global__ void classifyCells(Cell const *cells, Region *result, int n,
    double threshold, double minimum, int fixed) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) {
        Region r{};
        if (!split(cells[i], threshold, minimum, fixed, r))
            r.cut = -1;
        result[i] = r;
    }
}

__global__ void clipFaces(Aperture const *faces, Surface *result, int n) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) {
        Surface s{};
        if (!surface(faces[i], s))
            s.count = -1;
        result[i] = s;
    }
}

}    // namespace

void reconstruct(Cell const *cells, Region *regions, std::size_t count, double threshold,
    double minimum, int fixed) {
    astro_cuda::Buffer<Cell> in;
    astro_cuda::Buffer<Region> out(count);
    in.upload(cells, count);
    classifyCells<<<(count + 63) / 64, 64>>>(in.data(), out.data(), int(count),
        threshold, minimum, fixed);
    astro_cuda::check(cudaGetLastError(), "MCFLD reconstruct CUDA cut regions");
    out.download(regions, count);
}

void apertures(Aperture const *faces, Surface *surfaces, std::size_t count) {
    astro_cuda::Buffer<Aperture> in;
    astro_cuda::Buffer<Surface> out(count);
    in.upload(faces, count);
    clipFaces<<<(count + 63) / 64, 64>>>(in.data(), out.data(), int(count));
    astro_cuda::check(cudaGetLastError(), "MCFLD clip CUDA apertures");
    out.download(surfaces, count);
}

}    // namespace mcfld::cuda_geometry
