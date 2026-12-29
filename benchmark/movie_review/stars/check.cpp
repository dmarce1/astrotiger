#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>

#include "initial.hpp"

namespace stars {

void check(double a, double b, double tol) {
    if (!(std::abs(a-b) <= tol)) {
        std::cerr << a << " expected " << b << " tolerance " << tol << '\n';
        throw std::runtime_error("reference mismatch");
    }
}

void extrema() {
    Mesh const m(16,.8,48,false);
    U q[3]{};
    for (double const value : {-1., 1.}) {
        q[1].fill(value);
        for (int side : {0, 1}) {
            auto const v = reconstruct(m,q+1,1,3,side);
            for (double const z : v) check(z,value,0.);
        }
    }
}

void faces() {
    State g{};
    g[0] = 1.1;
    g[1] = -.035;
    g[3] = .95;
    g[4] = .017;
    g[5] = 1.04;
    g[logAlpha] = -.42;
    g[logPhi] = -.18;
    g[beta] = .03;
    g[beta+2] = -.05;
    for (double const rho : {2.e-10, 3.e-6, .0004, .0011}) {
        for (double const heat : {0., .003, .08}) {
            double const pt = rho*heat;
            U const q{.21,-.095,.033,rho,pt};
            valencia::Primitive const v{rho,{q[0],q[1],q[2]},pt+valencia::cold(rho).pressure};
            auto u = valencia::fromPrimitive(g,v,eos);
            auto const gas = recover(g,u);
            for (int axis = 0; axis < 3; ++axis) {
                auto const f = gas.flux(g,u,axis);
                auto const speeds = gas.eigenvalues(g,axis);
                Face const face(q,axis,gas.metric,std::exp(g[logPhi]),gas.lapse,g[beta+axis]);
                for (int i = 0; i < 5; ++i) {
                    check(face.state[i],u[i],2.e-11*rho);
                    check(face.flux[i],f[i],2.e-11*rho);
                }
                check(face.lower,speeds.lower(),2.e-10);
                check(face.upper,speeds.upper(),2.e-10);
            }
        }
    }
}

void seed() {
    Star const s(valencia::bsk24CentralDensity);
    check(s.mass,1.4,.0001);
    check(s.radius,7.04666,.0002);
    constexpr int ix[3][3] = {{0,1,2},{1,3,4},{2,4,5}};
    for (double const x : {.2,1.7,3.9,8.,12.}) {
        std::array<double,3> p{x,1.,.5};
        auto const at = [&] { return s(p[0],p[1],p[2],0,.29); };
        auto const a = at();
        check(a.A[0]+a.A[3]+a.A[5],0.,1.e-16);
        for (int i = 0; i < 3; ++i) {
            double div = 0;
            double const h = 1.e-5;
            for (int j = 0; j < 3; ++j) {
                double const old = p[j];
                p[j] = old+h;
                auto const plus = at();
                p[j] = old-h;
                auto const minus = at();
                p[j] = old;
                div += (plus.A[ix[i][j]]-minus.A[ix[i][j]])/(2*h);
            }
            check(div,8*std::numbers::pi*a.S[i],5.e-10);
        }
    }
    std::cout << "TOV mass " << s.mass << " Riso " << s.radius << " baryons " << s.baryons << '\n';
}
} // namespace stars

int main() {
    stars::extrema();
    stars::faces();
    stars::seed();
    std::cout << "BSk24 face and momentum constraint checks passed\n";
}
