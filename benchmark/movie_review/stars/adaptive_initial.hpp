// Coupled BSk24 binary data on the native, dynamically changing AMR leaves.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>

#include "initial.hpp"
#include "relativistic_amr.hpp"

namespace stars::adaptive {

constexpr int order = BSK24_ORDER;
static_assert(order == 1 || order == 3);
constexpr int nodes = order*order*order;
using Solver = amr::relativistic::Grid<3, valencia::Coupled, order>;
using Box = amr::relativistic::Mesh;
using Position = Solver::Position;
constexpr double separation = 20., momentum = .29;

inline valencia::Parameters parameters() {
    valencia::Parameters p;
    p.gamma = eos.gamma;
    p.hybrid = true;
    p.limiter = true;
    p.atmosphere = {floorRho, 1.e-18};
    p.gravity.harmonic = p.gravity.frozenShift = false;
    p.gravity.k3 = .5;
    p.gravity.f = .75;
    p.gravity.eta = 1/2.8;
    p.gravity.k1 = .1*p.gravity.eta;
    return p;
}

// Differentiate the same four-point interpolant used for psi. The CTT
// solve is octant symmetric. Continue it evenly through each origin.
struct Stencil {
    std::array<int, 4> index;
    std::array<double, 4> value{}, slope{};

    Stencil(movie::Mesh const &mesh, double x) {
        double const r = std::abs(x);
        int lo = 0, hi = mesh.n;
        while (lo < hi) {
            int const mid = (lo+hi)/2;
            if (mesh.x(mid) < r) lo = mid+1;
            else hi = mid;
        }
        int const first = std::min(lo-2, mesh.n-4);
        for (int i = 0; i < 4; ++i) {
            index[i] = reflect(first+i);
            double v = 1., d = 0.;
            for (int j = 0; j < 4; ++j) {
                if (j == i) continue;
                double const dx = r-mesh.x(first+j);
                double const inv = 1/(mesh.x(first+i)-mesh.x(first+j));
                d = (d*dx+v)*inv;
                v *= dx*inv;
            }
            value[i] = v;
            slope[i] = x < 0 ? -d : d;
        }
    }
};

inline std::array<double, 4> conformal(Initial const &data, Position const &x) {
    Stencil const a(data.m,x[0]), b(data.m,x[1]), c(data.m,x[2]);
    std::array<double, 4> result{};
    for (int k = 0; k < 4; ++k)
        for (int j = 0; j < 4; ++j) {
            double v = 0., dx = 0.;
            for (int i = 0; i < 4; ++i) {
                double const f = data.psi[data.idx(a.index[i],b.index[j],c.index[k])];
                v += a.value[i]*f;
                dx += a.slope[i]*f;
            }
            double const weight = b.value[j]*c.value[k];
            result[0] += weight*v;
            result[1] += weight*dx;
            result[2] += b.slope[j]*c.value[k]*v;
            result[3] += b.value[j]*c.slope[k]*v;
        }
    return result;
}

struct Binary {
    Initial const &data;
    Star const &star;
    tov::Profile const &profile;

    valencia::State operator()(Position x) const {
        for (auto &v : x) v -= data.m.edge;
        auto const psi = conformal(data,x);
        if (!(psi[0] > 0)) throw std::domain_error("invalid initial conformal factor");
        double const w = 1/(psi[0]*psi[0]);
        auto const l = profile.sample({x[0]+data.offset,x[1],x[2]}).geometry;
        auto const r = profile.sample({x[0]-data.offset,x[1],x[2]}).geometry;
        auto g = fo_ccz4::minkowski();
        g[logAlpha] = l[logAlpha]+r[logAlpha];
        g[logPhi] = std::log(w);
        for (int d = 0; d < 3; ++d) {
            g[A+d] = l[A+d]+r[A+d];
            g[P+d] = -2*psi[d+1]/psi[0];
        }
        auto const s = data.atPoint(star,x[0],x[1],x[2]);
        for (int f = 0; f < 6; ++f) g[firstPde+f] = s.A[f]*w*w*w;
        auto const q = Initial::coldState(s,w);
        return {g, q.rho <= floorRho ? air(g) : valencia::fromPrimitive(g,q,eos)};
    }
};

// The initial radius test encloses all material even if a coarse center
// misses a star. After t=0 only the evolved field drives refinement.
inline void initialize(Solver &grid, Box const &box, int n, bool padded) {
    double const half = box.length/2;
    movie::Mesh const mesh(n,std::min(half,28.)/n,half,true);
    Initial data(mesh,separation,momentum);
    double rho = valencia::bsk24CentralDensity, oldDensity = 0., oldError = 0.;
    double const target = 2*Star(rho).baryons;
    for (int pass = 0; pass < 10; ++pass) {
        Star const star(rho);
        tov::Profile const profile(eos,rho);
        if (star.radius >= data.offset || star.radius+data.offset >= half)
            throw std::invalid_argument("unresolved initial binary");
        data.solve(star);
        auto tag = [&](Position const &x, auto const &, int level) {
            double const h = box.length/(box.width << level);
            double const dx = std::abs(x[0]-half)-data.offset;
            double const dy = x[1]-half, dz = x[2]-half;
            if (order == 3 && !padded) {
                // Lobatto nodes include faces. Apply the sphere vs box
                // test just at the cell center, not once at every corner.
                for (double v : x) {
                    double const i = v/h;
                    if (std::abs(i-std::round(i)) < .25) return 0;
                }
                auto gap2 = [h](double d) {
                    double const gap = std::max(0.,std::abs(d)-.5*h);
                    return gap*gap;
                };
                return gap2(dx)+gap2(dy)+gap2(dz) <= star.radius*star.radius ? box.levels : 0;
            }
            double const radius = star.radius+std::sqrt(.75)*h;
            return dx*dx+dy*dy+dz*dz <= radius*radius ? box.levels : 0;
        };
        grid.initialize(Binary{data,star,profile},tag);
        double baryons = 0;
        grid.visit([&](auto const &, auto const &u, double dv, int level) {
            if (u.fluid[mass] <= 1.01*floorRho*std::exp(-3*u.geometry[logPhi])) return;
            if (level != box.levels) throw std::runtime_error("unrefined initial matter");
            baryons += dv*u.fluid[mass];
        });
        double const err = baryons-target;
        std::cerr << " seed rho " << rho << " binary baryons " << baryons
                  << " target " << target << '\n';
        if (std::abs(err) < 1.e-5*target) {
            std::cerr << "initial radius " << star.radius << '\n';
            return;
        }
        double const next = pass && err != oldError
            ? rho-err*(rho-oldDensity)/(err-oldError) : rho*(1-err/target);
        oldDensity = rho;
        oldError = err;
        rho = std::clamp(next,.9*rho,1.1*rho);
    }
    throw std::runtime_error("AMR binary baryon tuning failed");
}

} // namespace stars::adaptive
