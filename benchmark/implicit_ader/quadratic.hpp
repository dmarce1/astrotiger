// A nonlinear test of the endpoint equation, with exact characteristics.
#pragma once

#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "implicit_ader.hpp"
#include "matrix.hpp"

namespace experiment {

struct Advection : std::array<double, 1> {
    static constexpr int fieldCount() {
        return 1;
    }

    Advection flux(int) const {
        return *this;
    }

    friend Advection solveRiemannProblem(Advection const& left, Advection const&, int) {
        return left;
    }
};

// u_t + u_x = -chi*u^2, z = chi*dt. Restrict the experiment to positive smooth data.
template <int N>
struct QuadraticLoss {
    using DG = DgNodal<double, 1, N>;
    using Row = typename DG::Volume;
    using Series = std::array<Row, N>;
    double z;

    void predict(auto const& initial, double scale, auto& endpoint, auto& mean) const {
        // W(t) is the pure translation, computed at the old endpoint.
        // Re-expand W(1-s) to combine it with the backward source series.
        Series pure{};
        Row w = initial[0];
        for (int m = 0; m < N; ++m) {
            for (int j = 0; j <= m; ++j) {
                int const shift = implicit_ader::shiftFactor(m, j);
                for (int i = 0; i < N; ++i) {
                    pure[j][i] += shift * w[i];
                }
            }
            for (int i = 0; i < N; ++i) {
                mean[0][i] += w[i] / (m + 1);
            }
            if (m + 1 < N) {
                w = DG::strongDerivative(0, w);
                for (double& x : w) {
                    x *= -scale / (m + 1);
                }
            }
        }

        // Solve for the correction itself so small source increments are
        // represented accurately. R(1)=0 imposes the initial condition.
        Row correction{};
        for (int iteration = 0; iteration < 16; ++iteration) {
            Series v;
            Row r = correction, residual = r, integral{};
            for (int j = 0; j < N; ++j) {
                auto const grad = DG::strongDerivative(0, r);
                for (int i = 0; i < N; ++i) {
                    integral[i] += r[i] / (j + 1);
                    v[j][i] = pure[j][i] + r[i];
                    double square = 0;
                    for (int k = 0; k <= j; ++k) {
                        square = std::fma(v[k][i], v[j - k][i], square);
                    }
                    r[i] = (scale * grad[i] + z * square) / (j + 1);
                    residual[i] += r[i];
                }
            }
            bool done = true;
            for (int i = 0; i < N; ++i) {
                done &= std::abs(residual[i]) <=
                    8 * std::numeric_limits<double>::epsilon() * std::abs(v[0][i]);
            }
            if (done) {
                endpoint[0] = v[0];
                for (int i = 0; i < N; ++i) {
                    mean[0][i] += integral[i];
                }
                return;
            }

            // Tangent CK recurrence, one column per spatial Gauss node.
            SquareMatrix<double, N> jacobian;
            for (int a = 0; a < N; ++a) {
                Series dv{};
                dv[0][a] = 1;
                Row column = dv[0];
                for (int j = 0; j < N; ++j) {
                    auto const grad = DG::strongDerivative(0, dv[j]);
                    for (int i = 0; i < N; ++i) {
                        double product = 0;
                        for (int k = 0; k <= j; ++k) {
                            product = std::fma(v[k][i], dv[j - k][i], product);
                        }
                        double const next = (scale * grad[i] + 2 * z * product) / (j + 1);
                        column[i] += next;
                        if (j + 1 < N) {
                            dv[j + 1][i] = next;
                        }
                    }
                }
                for (int i = 0; i < N; ++i) {
                    jacobian(i, a) = column[i];
                }
            }
            auto const inverse = matrixInverse(jacobian);
            for (int i = 0; i < N; ++i) {
                for (int j = 0; j < N; ++j) {
                    correction[i] -= inverse(i, j) * residual[j];
                }
            }
        }
        throw std::runtime_error("Quadratic cell-local endpoint solve failed");
    }

    // Freeze the mixed correction once the face flux is known. The pure
    // backward reaction polynomial is g(x)=sum_{j=0}^N z^j x^(j+1).
    double correct(int, double local, double lift) const {
        if (lift == 0) {
            return local;
        }
        double x = local;
        double const base = z * local;
        for (int k = 0; k < 16; ++k) {
            // Accumulate g(x)-g(local) without subtracting near-equal states.
            double const zx = z * x;
            double slope = 1, divided = 1, power = 1;
            for (int j = 1; j <= N; ++j) {
                power *= base;
                divided = std::fma(zx, divided, power);
                slope += divided;
            }
            double derivative = N + 1;
            for (int j = N; j > 0; --j) {
                derivative = std::fma(zx, derivative, j);
            }
            double const step = ((x - local) * slope - lift) / derivative;
            x -= step;
            if (std::abs(step) <= 4 * std::numeric_limits<double>::epsilon() * x) {
                return x;
            }
        }
        throw std::runtime_error("Quadratic face correction failed");
    }
};

}    // namespace experiment
