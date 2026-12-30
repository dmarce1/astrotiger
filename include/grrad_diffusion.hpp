#pragma once

#include <cstddef>
#include <functional>
#include <random>
#include <span>
#include <vector>

#include "grrad.hpp"

namespace grrad {

// Derivatives of the comoving gray energy J. spatial is the coordinate covector
// d_i J, normal is n^mu d_mu J, acceleration is a in the comoving triad.
struct DiffusionGradient {
    Vec spatial{};
    double normal{};
    Vec acceleration{};
};

// For fluid following the slice normal. Its acceleration is D_i log(alpha).
DiffusionGradient stationaryGradient(Frame const &frame, Vec const &spatial);

// Eulerian orthonormal moments. opacity is per proper length. Unlimited
// diffusion requires positive opacity and a realizable P1 flux.
Moments diffusion(Frame const &frame, double J, Vec const &velocity,
    DiffusionGradient const &gradient, double opacity, bool limited = true);

struct DiffusionBalance {
    double density{};   // Densitized comoving current on the time slice
    Vec flux{};         // Densitized coordinate current
    double work{};      // Densitized compression and acceleration source
};

// expansion[i][j] is the spatial projection of nabla_i u_j in the comoving
// triad. Supply -K in that triad for fluid following the slice normal.
DiffusionBalance diffusionBalance(Frame const &frame, Moments const &eulerian,
    Vec const &velocity, Vec const &acceleration, Mat const &expansion);

// Return the advanced J using the supplied coordinate flux divergence.
// newUnitDensity is the end-of-step density per J for the prescribed flow
// and end closure. Freeze the reduced comoving flux for a first-order step.
double advanceDiffusion(DiffusionBalance const &old, double divergence, double dt,
    Frame const &end, double newUnitDensity, double absorption, double equilibrium);

// One weighted packet. The spatial covector p_i includes the packet weight.
struct Packet {
    Vec position{};
    Vec momentum{};
};

struct PacketRates {
    Vec velocity{}; // dx^i/dt
    Vec force{};    // geodesic dp_i/dt
    double path{};  // path in matter frame per dt
};

Force packetMomentum(Frame const &frame, Packet const &packet);
PacketRates packetRates(Frame const &frame, Packet const &packet, Vec const &velocity);

struct PacketStep {
    double elapsed{};
    Force deposited{}; // integrated matter gain in the local Eulerian triad
    bool scattered{};
};

// Smooth metric, uniform local fluid and proper opacities on this segment.
// Stop at the first scattering, the step end or complete attenuation.
// Sample scatterDepth = -log(U), and independent radial, azimuth in [0,1].
// The caller limits dt to the next interface or changes of medium.
using PacketMetric = std::function<Frame(double, Vec const &)>;
PacketStep advancePacket(Packet &packet, PacketMetric const &metric, double time, double dt,
    Vec const &velocity, double absorption, double scattering, double scatterDepth,
    double radial, double azimuth);

// A coordinate face with outward side +/-1 pointing from diffusion to packets.
// width and area are coordinate lengths and transverse area. The thick
// reservoir is isotropic in the comoving frame. Each transfer returns the
// integrated matter recoil in the Eulerian triad. Both calls sample the
// positive current with independent uniforms radial in (0,1] and azimuth in [0,1].
class HybridFace {
public:
    // Fixed for a layer. Frame-dependent coefficients still change at each crossing.
    struct Parameters {
        Parameters(int axis, int side, Vec const &v, double opacity, double width, double area);
        int const axis, side;
        Vec const velocity;
        double const opacity, width, area, w;
    };

    HybridFace(Frame const &frame, Parameters const &parameters);
    HybridFace(Frame const &frame, int axis, int side, Vec const &velocity, double opacity,
        double width, double area = 1);
    double acceptance() const {
        return probability;
    }
    double leakage() const {
        return rate; // fractional loss of cell J per coordinate time
    }
    // Incident packet becomes the reflected remainder. Discard zero momentum.
    Force admit(double &J, Packet &incident, double radial, double azimuth) const;
    // outgoing.position must already lie on this face. The step is explicit.
    Force release(double &J, Packet &outgoing, double dt, double radial, double azimuth) const;

private:
    Frame const &frame;
    Vec velocity, direction;
    double cutoff, probability, rate, capacity;
    Force transfer(double &J, Packet &packet, bool incident, double fraction, double radial,
        double azimuth) const;
};

// Backward Euler for ordinary diffusion and gray emission/absorption on a
// static, zero-shift line at rest, with closed ends and coordinate width dx.
// Apply an operator-split HybridFace current separately at an open end.
void advanceStaticDiffusion(std::span<double> J, std::span<Frame const> frames,
    std::span<Material const> material, int axis, double dx, double dt);

// Use dJ_eq/de_gas at fixed density to form a proper-time Fleck factor.
Material implicitMaterial(Frame const &frame, Material const &matter, double dt,
    double derivative, double centering = .5);

// Fill packet momentum from an isotropic comoving source and return the
// opposite four-momentum. Supply the coordinate four-volume represented.
Force emitPacket(Packet &packet, Frame const &frame, Material const &matter,
    double coordinateFourVolume, double radial, double azimuth);

// One planar face with a uniform scattering/absorbing half space on the
// packet side. face is its coordinate center. Tangential directions are
// homogeneous. Set emittingWidth to sample a thermal source next to the face.
struct HybridLayer {
    Vec face{};
    int axis = 0, side = 1;
    double width = 1, area = 1;
    Vec velocity{};       // diffusion material
    double opacity = 0;   // diffusion extinction
    Material stream{};    // physical or Fleck-weighted packet opacities
    double emittingWidth = 0;
};

struct HybridStep {
    std::vector<Packet> census;
    double J{};
    std::size_t admissions{}, scatterings{};
};

// Report matter gain at each exchange event in its own Eulerian triad.
using PacketDeposit = std::function<void(double, Vec const &, Force const &)>;

// Explicit interface split. Supply interior diffusion and its thermal
// sources separately. Take steps short enough to resolve all turning points.
HybridStep advanceHybrid(std::span<Packet const> census, double J, HybridLayer const &layer,
    PacketMetric const &metric, double time, double dt, std::mt19937_64 &rng,
    PacketDeposit const &deposit = {});

} // namespace grrad
