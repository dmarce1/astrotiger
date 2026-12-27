// General relativistic radiation on physical ADM slices, G = c = 1.
// Local spatial components use the Eulerian orthonormal frame throughout.
#pragma once

#include <array>

#include "fo_ccz4.hpp"
#include "grmhd.hpp"
#include "valencia.hpp"

namespace grrad {

using Vec = std::array<double, 3>;
using Mat = std::array<Vec, 3>;
using State = std::array<double, 4>; // sqrt(gamma) (E,F_i), not four-vector components

struct Moments {
    double energy{};
    Vec flux{};
    Mat pressure{};
};

struct Force {
    double energy{};
    Vec momentum{};
};

double dot(Vec const &a, Vec const &b);
double lorentz(Vec const &v);
// Active boosts. Pass -v to transform Eulerian moments to the fluid frame.
Force boost(Force const &f, Vec const &v);
Moments boost(Moments const &m, Vec const &v);

struct Ray {
    Vec velocity{}; // dx^i/dt
    Vec angular{};  // dn^a/dt on the local unit sphere
    double drift{}; // d log(Eulerian photon frequency)/dt
};

struct Frame {
    explicit Frame(fo_ccz4::State const &g);
    explicit Frame(fo_ccz4::AdmData const &data);

    fo_ccz4::AdmData adm;
    Mat metric{}, inverse{};
    double volume;
    Vec toLocal(Vec const &contravariant) const;
    Vec toCoord(Vec const &local) const;
    Vec lower(Vec const &local) const;
    Vec fromCov(Vec const &covariant) const;
    double speed(int axis) const;
    Ray ray(Vec const &n) const;
    State pack(double energy, Vec const &flux) const;
    State flux(Moments const &m, int axis) const;
    State geometry(Moments const &m) const;
    State source(Force const &f) const;
    Moments m1(State const &u) const;

private:
    Mat L{}, invL{}; // gamma = L L^T
};

// Optically thick M0 with a prescribed fluid velocity, and Levermore M1.
Moments m0(double energy, Vec const &v);
Moments m1(double energy, Vec const &flux);
struct Material {
    Vec velocity{};
    double absorption{}, scattering{}, equilibrium{}; // proper inverse lengths, a T^4
    void validate() const;
};

// Per proper Eulerian time, positive into radiation. Apply opposite changes
// to Valencia S_i and tau, leaving baryon mass and magnetic fields untouched.
Force interaction(Moments const &m, Material const &matter);
void addMatter(fo_ccz4::State &rhs, fo_ccz4::State const &g, Frame const &frame,
    Moments const &m, fo_ccz4::Parameters const &p = {});

struct Opacity {
    double absorption{}, scattering{}, radiationConstant = 1, gamma = 5.0 / 3;
    // T = p/rho in code temperature units.
    Material at(Frame const &frame, valencia::Primitive const &gas) const;
};

// Fully implicit thermal and momentum exchange at fixed densitized baryon
// mass and fixed metric. Commit only a converged, admissible state.
int exchange(fo_ccz4::State const &g, State &u, valencia::Conserved &gas,
    Opacity const &opacity, double dt);
int exchange(fo_ccz4::State const &g, State &u, grmhd::Conserved &gas,
    Opacity const &opacity, double dt);

} // namespace grrad
