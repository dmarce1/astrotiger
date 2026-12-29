// Isolated equilibrium or conformally flat two-star initial data.
#pragma once

#include <array>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "matter.hpp"
#include "star.hpp"

namespace stars {

inline int reflect(int i) { return i >= 0 ? i : -1-i; }

struct Initial {
    Mesh const &m;
    int n;
    double offset, py;
    std::vector<double> psi;
    struct Equation {
        double diagonal, energy, square;
    };
    int idx(int i, int j, int k) const {
        return (k*n+j)*n+reflect(i);
    }

    Initial(Mesh const &mesh, double sep, double momentum)
        : m(mesh), n(m.n), offset(sep/2), py(momentum), psi(n*n*n,1.) {}

    // Both fields have octant symmetry in the Hamiltonian source even
    // though the orbit only has half-turn symmetry during evolution.
    Seed atPoint(Star const &star, double x, double y, double z) const {
        auto seed = star(x-offset,y,z,0,py);
        auto const other = star(x+offset,y,z,0,-py);
        seed.energy += other.energy;
        for (int f = 0; f < 3; ++f) seed.S[f] += other.S[f];
        for (int f = 0; f < 6; ++f) seed.A[f] += other.A[f];
        return seed;
    }

    void solve(Star const &star) {
        // Flux differences on nonuniform cells. Solve for psi-1, imposing
        // a monopole Robin condition on each outer face. Reuse the previous
        // iterate when tuning the central density.
        std::vector<Equation> eq(psi.size());
        std::vector<double> l(n), r(n);
        double invsum = 0;
        for (int i = 0; i < n; ++i) {
            double const dx = width(m,i);
            if (i) l[i] = 1/((m.x(i)-m.x(i-1))*dx);
            if (i+1<n) r[i] = 1/((m.x(i+1)-m.x(i))*dx);
            invsum += l[i]*dx;
        }
        auto const diag = [&](int i, int j, int k) {
            double value = l[i]+r[i];
            if (i == n-1) {
                double const rr = m.edge*m.edge+m.x(j)*m.x(j)+m.x(k)*m.x(k);
                value += m.edge/(width(m,i)*(rr+m.edge*(m.edge-m.x(i))));
            }
            return value;
        };
        for (int k = 0; k < n; ++k)
            for (int j = 0; j < n; ++j)
                for (int i = 0; i < n; ++i) {
                    Seed const s = atPoint(star,m.x(i),m.x(j),m.x(k));
                    double a2 = 0;
                    for (int f = 0; f < 6; ++f)
                        a2 += s.A[f]*s.A[f]*((f == 0 || f == 3 || f == 5) ? 1. : 2.);
                    eq[idx(i,j,k)] = {diag(i,j,k)+diag(j,i,k)+diag(k,i,j),
                                      2*std::numbers::pi*s.energy,a2/8};
                }
        for (auto &p : psi) p -= 1;
        double const omega = 2/(1+std::sqrt(1/(m.edge*invsum)));
        for (int sweep = 1; sweep <= 20000; ++sweep) {
            bool const audit = sweep%32 == 0;
            double residual = 0, change = 0;
            for (int k = 0; k < n; ++k)
                for (int j = 0; j < n; ++j)
                    for (int i = 0; i < n; ++i) {
                        int const t = idx(i,j,k);
                        auto const &a = eq[t];
                        double sum = 0;
                        if (i) sum += l[i]*psi[t-1];
                        if (j) sum += l[j]*psi[t-n];
                        if (k) sum += l[k]*psi[t-n*n];
                        if (i+1<n) sum += r[i]*psi[t+1];
                        if (j+1<n) sum += r[j]*psi[t+n];
                        if (k+1<n) sum += r[k]*psi[t+n*n];
                        double const inv = 1/(1+psi[t]);
                        double const b = a.energy*inv*inv*inv;
                        double const c = a.square*inv*inv*inv*inv*inv*inv*inv;
                        double const defect = (sum-a.diagonal*psi[t])+b+c;
                        double const du = defect/(a.diagonal+(3*b+7*c)*inv);
                        if (!std::isfinite(du)) throw std::runtime_error("invalid CTT iterate");
                        if (!audit) psi[t] += omega*du;
                        else {
                            residual = std::max(residual,std::abs(defect));
                            change = std::max(change,std::abs(du));
                        }
                    }
            if (audit && residual < 1.e-9 && change < 1.e-10) {
                std::cerr << "sweeps " << sweep << " defect " << residual;
                for (auto &p : psi) p += 1;
                return;
            }
        }
        throw std::runtime_error("CTT iteration limit");
    }

    // Cold EOS after the elliptic solve. Energy and momentum are prescribed,
    // so the new rest density cannot be obtained by just rescaling pressure.
    static valencia::Primitive coldState(Seed const &s, double phi) {
        if (s.energy == 0.) return {0., {}, 0.};
        double const phi4 = phi*phi*phi*phi;
        double const energy = s.energy*phi4;
        double const s2 = s.S[1]*s.S[1]*phi4*phi4;
        double a = 0, b = std::min(energy,valencia::maxDensity());
        for (int it = 0; it < 54; ++it) {
            double const rho = .5*(a+b);
            auto const c = valencia::cold(rho);
            if (rho*(1+c.epsilon)+s2/(energy+c.pressure) > energy) b = rho;
            else a = rho;
        }
        auto const c = valencia::cold(b);
        if (std::abs(b*(1+c.epsilon)+s2/(energy+c.pressure)-energy) > energy*1.e-10)
            throw std::runtime_error("incompatible cold energy");
        return {b,{0., phi*phi4*s.S[1]/(energy+c.pressure),0.},c.pressure};
    }

    void prepare(Grid &g, Gas &fluid) {
        double rhoC = valencia::bsk24CentralDensity;
        double const target = Star(rhoC).baryons;
        double previous = 0., previousRho = 0.;
        for (int pass = 0; pass < 10; ++pass) {
            Star const star(rhoC);
            tov::Profile const profile(eos,rhoC);
            if (offset > 0) {
                if (offset <= star.radius) throw std::invalid_argument("overlapping seed stars");
                solve(star);
            }
            double total = 0.;
            for (int k = 0; k < n; ++k)
                for (int j = 0; j < n; ++j)
                    for (int i = m.lo; i < n; ++i) {
                        int const t = m.id(i,j,k);
                        double const x = m.x(i), y = m.x(j), z = m.x(k);
                        auto const ref = profile.sample({x-offset,y,z});
                        auto &u = g[t];
                        u[0] = u[3] = u[5] = 1;
                        u[lapse] = std::exp(ref.geometry[logAlpha]);
                        u[W] = std::exp(ref.geometry[logPhi]);
                        valencia::Primitive q{ref.rho, {}, ref.pressure};
                        if (offset > 0.) {
                            double const p = psi[idx(i,j,k)];
                            auto const s = atPoint(star,x,y,z);
                            u[W] = 1/(p*p);
                            u[lapse] *= std::exp(profile.sample({x+offset,y,z}).geometry[logAlpha]);
                            for (int f = 0; f < 6; ++f)
                                u[firstPde+f] = s.A[f]*u[W]*u[W]*u[W];
                            q = coldState(s,u[W]);
                        }
                        auto const state = geometry(u);
                        if (q.rho <= floorRho) fluid[t] = air(state);
                        else {
                            fluid[t] = valencia::fromPrimitive(state,q,eos);
                            total += fluid[t][mass]*width(m,i)*width(m,j)*width(m,k);
                        }
                    }
            total *= (m.lo ? 4. : 8.)/(offset > 0 ? 2 : 1);
            double const err = total-target;
            std::cerr << " seed rho " << rhoC << " Riso " << star.radius
                      << " baryons " << total << " goal " << target << '\n';
            if (!offset || std::abs(err) < target*1.e-5) {
                for (int k = 0; k < n+pad; ++k)
                    for (int j = 0; j < n+pad; ++j)
                        for (int i = m.lo ? m.lo-pad : 0; i < n+pad; ++i)
                            if (i < m.lo || i >= n || j >= n || k >= n)
                                g[m.id(i,j,k)] = g[m.id(std::clamp(i,m.lo,n-1),
                                    std::min(j,n-1),std::min(k,n-1))];
                m.mirror(g);
                return;
            }
            double const next = pass ? rhoC-err*(rhoC-previousRho)/(err-previous)
                                     : rhoC*(1-err/target);
            previous = err;
            previousRho = rhoC;
            rhoC = std::clamp(next,.9*rhoC,1.1*rhoC);
        }
        throw std::runtime_error("baryon tuning failed");
    }
};

} // namespace stars
