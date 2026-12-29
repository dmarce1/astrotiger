#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace scf::detail {
using Vec = std::vector<double>;
inline double dot(Vec const& x, Vec const& y) {
    return std::inner_product(x.begin(), x.end(), y.begin(), 0.);
}
inline double norm(Vec const& x) {
    return std::sqrt(dot(x, x));
}
inline void axpy(Vec& x, double s, Vec const& y) {
    for (std::size_t i = 0; i < x.size(); ++i)
        x[i] += s * y[i];
}

// Matrix-free GMRES on J dx = -r. Scale the perturbation in RMS units.
// Keep only a short Arnoldi basis, with a second orthogonalization pass
// for the nearly neutral, antisymmetric mode at deep contact.
inline Vec correction(Vec const& x, Vec const& r, double scale, auto const& residual) {
    constexpr int dim = 14;
    double const eps = scale * 1.e-7;
    double const rho = norm(r);
    if (!(rho > 0 && std::isfinite(rho)))
        throw std::runtime_error("Invalid SCF Newton residual");
    std::vector<Vec> basis;
    basis.reserve(dim);
    basis.push_back(r);
    for (double& t : basis.front())
        t /= -rho;
    std::vector<Vec> h(dim + 1, Vec(dim));
    Vec cs(dim), sn(dim), rhs(dim + 1);
    rhs[0] = rho;
    int used = 0;
    for (int j = 0; j < dim; ++j) {
        Vec z = x;
        axpy(z, eps, basis[j]);
        Vec w = residual(z);
        for (std::size_t i = 0; i < w.size(); ++i)
            w[i] = (w[i] - r[i]) / eps;
        for (int pass = 0; pass < 2; ++pass)
            for (int i = 0; i <= j; ++i) {
                double const a = dot(w, basis[i]);
                axpy(w, -a, basis[i]);
                h[i][j] += a;
            }
        double const length = norm(w);
        h[j + 1][j] = length;
        for (int i = 0; i < j; ++i) {
            double const a = h[i][j], b = h[i + 1][j];
            h[i][j] = cs[i] * a + sn[i] * b;
            h[i + 1][j] = -sn[i] * a + cs[i] * b;
        }
        double const d = std::hypot(h[j][j], length);
        if (d == 0)
            throw std::runtime_error("zero GMRES pivot");
        cs[j] = h[j][j] / d;
        sn[j] = length / d;
        h[j][j] = d;
        rhs[j + 1] = -sn[j] * rhs[j];
        rhs[j] *= cs[j];
        used = j + 1;
        if (used == dim || std::abs(rhs[used]) < rho * .001 || length < 1e-12)
            break;
        for (double& t : w)
            t /= length;
        basis.push_back(std::move(w));
    }
    Vec dx(x.size());
    for (int i = used - 1; i >= 0; --i) {
        for (int j = i + 1; j < used; ++j)
            rhs[i] -= h[i][j] * rhs[j];
        rhs[i] /= h[i][i];
        axpy(dx, rhs[i], basis[i]);
    }

    return dx;
}
}    // namespace scf::detail
