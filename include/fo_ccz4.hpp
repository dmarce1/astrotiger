#pragma once

#include <array>

// Vacuum FO-CCZ4, Dumbser et al., Phys. Rev. D 97, 084053 (2018), Eqs. (6)-(28).
// Units G=c=1. Tensor indices run from 0 to 2 even for a dimensionally reduced grid.
// The first 11 entries have no principal part. The other 47 evolve by PDEs.
namespace fo_ccz4 {

using State = std::array<double, 58>;
using Gradient = std::array<State, 3>; // [physical derivative direction][field]

constexpr int metric(int i, int j) {
    // Symmetric conformal metric, packed xx, xy, xz, yy, yz, zz.
    if (i > j) {
        return metric(j, i);
    }
    return (i == 2 ? 3 : 2 * i) + j;
}

inline constexpr int logAlpha = 6, beta = 7, logPhi = 10, firstPde = 11;
constexpr int at(int i, int j) {
    return firstPde + metric(i, j); // trace-free conformal extrinsic curvature
}

inline constexpr int K = 17, theta = 18, gammaHat = 19, driver = 22, A = 25;
constexpr int B(int k, int i) {
    return 28 + 3 * k + i; // derivative k of shift i
}
constexpr int D(int k, int i, int j) {
    return 37 + 6 * k + metric(i, j); // half derivative k of conformal metric ij
}
inline constexpr int P = 55; // A and P are gradients of logAlpha and logPhi
static_assert(P + 3 == State{}.size());

struct Parameters {
    bool harmonic = true;    // false selects 1+log
    bool frozenShift = true; // constant shift, otherwise advective Gamma driver
    double k1 = 0.1, k2 = 0, k3 = 1; // Z4 damping and covariance
    double eta = 1, f = 1, mu = 0.2; // driver damping, speed parameter, curl coupling
    double e = 1; // Hamiltonian cleaning speed, c of Eq. (12) fixed to one
    double invTau = 0, k0 = 0; // optional algebraic damping and constant reference K
    bool advectShift = true; // false selects the simplified driver of Sec. IV.D
    void validate() const;
};

constexpr State minkowski() {
    State u{};
    u[metric(0, 0)] = u[metric(1, 1)] = u[metric(2, 2)] = 1;
    return u;
}

// Physical ADM data. Use metric(i,j) for each packed symmetric tensor.
// The first index of each derivative array is the coordinate direction.
struct AdmData {
    using Symmetric = std::array<double, 6>;
    Symmetric spatial{1, 0, 0, 1, 0, 1}, extrinsic{};
    double lapse = 1;
    std::array<double, 3> shift{}, dLapse{};
    std::array<std::array<double, 3>, 3> dShift{};
    std::array<Symmetric, 3> dSpatial{};
};

// Initialize Theta, Z_i and b^i to zero. The caller supplies constraint-satisfying data.
State fromAdm(AdmData const &data);

// Set det(gamma tilde)=1, tr(A tilde)=0 and tr(D_k)=0 at step boundaries.
void project(State &u);

struct Constraints {
    double hamiltonian;
    std::array<double, 3> momentum;
};

Constraints constraints(State const &u, Gradient const &du);

// Eq. (11): rhs = S(u) - sum_i A^i(u) du[i]. The second call returns +A^axis(u) jump.
State rhs(State const &u, Gradient const &du, Parameters const &p = {});
State normalProduct(State const &u, State const &jump, int axis, Parameters const &p = {});
double maxSpeed(State const &u, int axis, Parameters const &p = {});

struct Fluctuations {
    State left, right;
};

enum class Viscosity { hllem, rusanov };

// For a face oriented from left to right (+axis), subtract each fluctuation
// from its corresponding cell, scaled by the endpoint lift and inverse size.
Fluctuations fluctuations(State const &left, State const &right, int axis,
    Parameters const &p = {}, Viscosity viscosity = Viscosity::hllem);

} // namespace fo_ccz4
