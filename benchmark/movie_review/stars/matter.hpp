// Eulerian matter on the same stretched Cartesian mesh as the puncture films.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "../mergers/mesh.hpp"
#include "valencia.hpp"
#include "valencia_stress.hpp"

namespace stars {

using namespace movie;
using U = valencia::Conserved;
using Gas = std::vector<U>;
using valencia::mass;
using valencia::tau;
constexpr valencia::Eos eos{1.75, true};
constexpr double floorRho = 1.e-10;

inline double power9(double x) {
    double const xx = x*x, fourth = xx*xx;
    return x*fourth*fourth;
}

inline double face(Mesh const &m, int i) {
    return m.h*i+(m.edge-m.n*m.h)*power9(double(i)/m.n);
}

inline double width(Mesh const &m, int i) {
    return face(m,i+1)-face(m,i);
}

inline State geometry(Cell const &c) {
    State g{};
    std::copy(c.begin(), c.end(), g.begin());
    g[lapse] = std::log(c[lapse]);
    g[W] = std::log(c[W]);
    return g;
}

inline U air(State const &g) {
    return valencia::fromPrimitive(g, {floorRho, {}, std::max(1.e-18,
        valencia::cold(floorRho).pressure)}, eos);
}

// q is the three Eulerian velocities, rest density and thermal pressure.
inline void recoverFloor(State const &g, U &u) {
    // Find the cold branch at unchanged D and S_i when the explicit
    // update falls below even the pressureless kinetic energy.
    fo_ccz4::Metric const geom(g);
    double const phi = std::exp(g[logPhi]);
    double const vol = std::sqrt(geom.det)/(phi*phi*phi);
    double s2 = 0;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) s2 += geom.inv[i][j]*u[i]*u[j];
    s2 *= phi*phi/(u[mass]*u[mass]);
    if (!std::isfinite(s2) || s2 < 0) throw std::domain_error("invalid momentum");
    double lo = 1, hi = std::sqrt(1+s2);
    for (int it = 0; it < 52; ++it) {
        double const w = .5*(lo+hi);
        double const rho = u[mass]/(vol*w);
        if (rho > valencia::maxDensity()) {
            lo = w;
            continue;
        }
        auto const c = valencia::cold(rho);
        double const hc = 1+c.epsilon+c.pressure/rho;
        if ((w*w-1)*hc*hc < s2) lo = w;
        else hi = w;
    }
    double const density = u[mass]/(vol*hi);
    auto const c = valencia::cold(density);
    double const tauMin = u[mass]*(hi-1+hi*c.epsilon)+vol*c.pressure*(hi*hi-1);
    if (!(tauMin > u[tau])) throw std::domain_error("non-cold recovery failure");
    u[tau] = tauMin+2.e-14*u[mass];
}

inline valencia::Point recover(State const &g, U &u) {
    try {
        return valencia::Point(g,u,eos,&u[tau]);
    } catch (std::domain_error const &) {
        recoverFloor(g,u);
        return valencia::Point(g,u,eos,&u[tau]);
    }
}

struct Source {
    U &fluid, &q, &rate;
    double &massChange, &energyChange;

    void operator()(State &r, State const &g, Gradient const &dg,
                    Parameters const &p, Constraints *diag) const {
        double const phi = std::exp(g[logPhi]);
        double const d = fluid[mass], t = fluid[tau];
        if (!(std::isfinite(d) && std::isfinite(t)) || d < -1.e-13)
            throw std::domain_error("invalid conserved mass or energy");
        if (d*(phi*phi*phi) < 1.01*floorRho) {
            fluid = air(g);
        }
        auto const a = recover(g,fluid);
        massChange = fluid[mass]-d;
        energyChange = fluid[tau]-t;
        auto const &v = a.primitive;
        q = {v.velocity[0],v.velocity[1],v.velocity[2],v.rho,
             std::max(0., v.pressure-valencia::cold(v.rho).pressure)};
        rate = valencia::detail::geometricSources<U>(g,a);
        if (diag)
            *diag = valencia::detail::residuals(g,dg,a);
        else
            valencia::detail::matterTerms(r,a,p);
    }
};

inline void mirror(Mesh const &m, Gas &q) {
    for (int k = -2; k < m.n+2; ++k)
        for (int j = -2; j < m.n+2; ++j)
            for (int i = m.lo-2; i < m.n+2; ++i) {
                if (i >= m.lo && i < m.n && j >= 0 && j < m.n && k >= 0 && k < m.n) continue;
                bool const fx = m.lo ? j < 0 : i < 0;
                int const a = std::clamp(fx ? -1-i : i, m.lo,m.n-1);
                int const b = std::min(j < 0 ? -1-j : j,m.n-1);
                int const c = std::min(k < 0 ? -1-k : k,m.n-1);
                auto &w = q[m.id(i,j,k)];
                w = q[m.id(a,b,c)];
                if (fx) w[0] = -w[0];
                if (j < 0) w[1] = -w[1];
                if (k < 0) w[2] = -w[2];
            }
}

inline double limited(double a, double b) {
    if (a*b <= 0) return 0;
    return std::copysign(std::min({1.5*std::abs(a), 1.5*std::abs(b), .5*std::abs(a+b)}),a);
}

// Pointwise slopes in physical coordinates, clipped at the neighbor values.
inline U reconstruct(Mesh const &m, U const *q, int stride, int i, int side) {
    double const delta = face(m,i+side)-m.x(i);
    double const l = 1/(m.x(i)-m.x(i-1)), r = 1/(m.x(i+1)-m.x(i));
    U u{};
    for (int f = 0; f < 5; ++f) {
        double const a = q[-stride][f], b = q[0][f], c = q[stride][f];
        double const grad = limited((b-a)*l,(c-b)*r);
        double const adjacent = side ? c : a;
        u[f] = std::clamp(std::fma(delta,grad,b), std::min(b,adjacent), std::max(b,adjacent));
    }
    return u;
}

// HLL using a common metric at each face. The reconstructed thermal pressure
// and the cold EOS determine all fluxes without a second pressure recovery.
struct Face {
    U state{}, flux{};
    double lower, upper;
    Face(U const &q, int axis, fo_ccz4::Metric const &m, double phi, double alpha, double shift) {
        double const rho = q[mass];
        auto const c = valencia::cold(rho);
        double const p = c.pressure + q[tau];
        double const e = rho*(1+c.epsilon) + q[tau]/(eos.gamma-1);
        double const cs2 = (rho*c.derivative + eos.gamma*q[tau])/(e+p);
        double const vol = std::sqrt(m.det)/(phi*phi*phi);
        double v2 = 0;
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) state[i] += m.g[i][j]*q[j];
            state[i] /= phi*phi;
            v2 += q[i]*state[i];
        }
        if (!(v2 < 1 && cs2 >= 0 && cs2 <= 1 && rho > 0))
            throw std::domain_error("inadmissible face");
        double const w = 1/std::sqrt(1-v2), inertia = vol*(e+p)*w*w;
        for (int i = 0; i < 3; ++i) state[i] *= inertia;
        state[mass] = vol*rho*w;
        state[tau] = vol*(rho*(c.epsilon+w*w*w*v2/(w+1))+q[tau]/(eos.gamma-1)
                            +(e-rho+p)*w*w*v2);
        double const velocity = alpha*q[axis]-shift;
        for (int f = 0; f < 5; ++f) flux[f] = state[f]*velocity;
        flux[axis] += alpha*vol*p;
        flux[tau] += alpha*vol*p*q[axis];
        double const center = q[axis]*(1-cs2)/(1-v2*cs2);
        double const spread = std::sqrt(std::max(0., (m.inv[axis][axis]*phi*phi-q[axis]*center)
                                                        *cs2*(1-v2)/(1-v2*cs2)));
        lower = alpha*(center-spread)-shift;
        upper = alpha*(center+spread)-shift;
    }
};

inline U flux(Mesh const &m, Grid const &g, Gas const &q, int id, int d, int i) {
    int const s = m.stride[d];
    auto const &l = g[id-s], &r = g[id];
    U const left = reconstruct(m,&q[id-s],s,i-1,1);
    U const right = reconstruct(m,&q[id],s,i,0);
    double const b = (face(m,i)-m.x(i-1))/(m.x(i)-m.x(i-1));
    auto const atFace = [&](int f) { return std::fma(b,r[f]-l[f],l[f]); };
    State u{};
    for (int f = 0; f < 6; ++f) u[f] = atFace(f);
    fo_ccz4::Metric const metricFace(u);
    double const phi = atFace(W), alpha = atFace(lapse), shift = atFace(beta+d);
    Face const a(left,d,metricFace,phi,alpha,shift), z(right,d,metricFace,phi,alpha,shift);
    return valencia::hll(a.state,z.state,a.flux,z.flux,std::min(a.lower,z.lower),
                         std::max(a.upper,z.upper));
}
} // namespace stars
