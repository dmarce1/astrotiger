// Conservative 3+1 angular moments. One Transport instance per worker.
#pragma once

#include <array>
#include <cstddef>
#include <span>
#include <vector>

#include "grrad.hpp"
#include "grrad_angles.hpp"
#include "multigroup.hpp"

namespace grrad {

namespace gpu { struct MomentAccess; }

using Shape = std::array<std::size_t, 3>;

// Field 0 is sqrt(gamma) E. For N>=1 fields 1:3 store sqrt(gamma) F_i
// in coordinate order for both families. Remaining fields are sqrt(gamma)
// times the orthonormal moments in OctoII's Mn or real Pn ordering.
// Pack/unpack convert to and from the original local angular conventions.
struct Cell;
struct PairCurrent;

class Transport {
public:
    // M0 is trapped (isotropic in the material frame), P0 Eulerian isotropic.
    Transport(int degree, bool pn, int latitudes = 16);
    std::size_t fields() const { return angles.fields(); }
    int degree() const { return angles.degree(); }
    bool pn() const { return angles.pn() && !trapped; }
    void pack(Frame const &frame, std::span<double const> local, std::span<double> u) const;
    void unpack(Frame const &frame, std::span<double const> u, std::span<double> local) const;
    // Axial raw powers for Mn and Legendre projections for Pn about local x.
    void packSlab(Frame const &frame, std::span<double const> axial, std::span<double> u);
    void unpackSlab(Frame const &frame, std::span<double const> u, std::span<double> axial);
    void isotropic(Frame const &frame, double energy, std::span<double> u);
    void beam(Frame const &frame, double energy, Vec const &direction, std::span<double> u);

    // Pointwise densitized RHS and all three fluxes, suitable for a DG
    // volume or face. Pass a 3*fields() axis-major flux buffer. An empty
    // flux span skips spatial transport. The optional drift arrays are
    // undensitized angular projections for frequency boundary transport.
    Moments evaluate(Frame const &frame, std::span<double const> u, std::span<double> rhs,
        std::span<double> flux, Material const &matter = {}, State *gasGain = nullptr,
        std::span<double> positive = {}, std::span<double> negative = {});

    // Periodic FV on 1–3 active axes. X fastest, then Y, then Z, with
    // contiguous bands per cell and contiguous fields per band. A single
    // geometry or material instance broadcasts over the mesh. Single-band
    // gray sources are explicit. For frequency groups supply local exchange
    // separately (grrad_spectrum.hpp). input and output must be disjoint.
    // Stress and gas gain are optional, one per cell. Gain is the densitized
    // gas energy/momentum rate. Scalar closures supply only energy exchange.
    void advance(Shape shape, Vec const &dx, double dt, std::span<fo_ccz4::State const> geometry,
        std::span<double const> input, std::span<double> output, std::span<Material const> matter = {},
        std::span<radiation::FrequencyGroup const> groups = {}, std::span<State> gasGain = {},
        std::span<Moments> stress = {});

private:
    friend class Nodal;
    friend class Parallel;
    friend struct gpu::MomentAccess;
    Vec speeds(std::span<fo_ccz4::State const> geometry, std::span<Material const> matter,
        double *maxDrift = nullptr) const;
    friend void advanceCoupled(Transport &, Shape, Vec const &, double, std::span<Cell const>,
        std::span<double const>, std::span<Cell>, std::span<double>, Opacity const &, bool,
        fo_ccz4::Parameters const &, std::span<radiation::FrequencyGroup const>);
    friend void advanceCoupled(Transport &, Shape, Vec const &, double, std::span<Cell const>,
        std::span<double const>, std::span<Cell>, std::span<double>, PairCurrent const &, bool,
        fo_ccz4::Parameters const &, std::span<radiation::FrequencyGroup const>);
    template <class Model>
    void coupled(Shape shape, Vec const &dx, double dt, std::span<Cell const> current,
        std::span<double const> radiation, std::span<Cell> next, std::span<double> updated,
        Model const &model, bool fixedMetric, fo_ccz4::Parameters const &gravity,
        std::span<radiation::FrequencyGroup const> groups);
    // The enclosing stage validates material once per point, before the band loop.
    Moments evaluateValidated(Frame const &frame, std::span<double const> u, std::span<double> rhs,
        std::span<double> flux, Material const &matter, State *gasGain,
        std::span<double> positive, std::span<double> negative);
    Moments updateCell(Frame const &frame, std::size_t cell, double dt, Material const &matter,
        std::span<double const> input, std::span<double> output, State &gain,
        std::span<radiation::FrequencyGroup const> groups, Shape const &left, Shape const &right,
        Vec const &halfCourant);

    Angles angles;
    bool trapped;
    std::vector<double> local, intensity, values, face, rates, blue, red, migration;
    std::vector<Vec> gradients;
};

// Coupled gas, radiation and optional dynamical geometry. A Cowling step
// keeps the supplied slicing fixed. The returned arrays are disjoint from
// the input and are scratch on failure. Use a single stage for first order.
// Gray M1 uses backward Euler exchange, higher moments explicit rates.
// With groups, set both gray opacities to zero. The step transports all
// bands and their summed stress. advanceSpectral adds full local exchange.
struct Cell {
    fo_ccz4::State geometry = fo_ccz4::minkowski();
    valencia::Conserved gas{};
};

void advanceCoupled(Transport &transport, Shape shape, Vec const &dx, double dt,
    std::span<Cell const> current, std::span<double const> radiation, std::span<Cell> next,
    std::span<double> updated, Opacity const &opacity, bool fixedMetric = true,
    fo_ccz4::Parameters const &gravity = {},
    std::span<radiation::FrequencyGroup const> groups = {});

// Transport only. PairCurrent supplies the EOS and an extra conserved field.
void advanceCoupled(Transport &transport, Shape shape, Vec const &dx, double dt,
    std::span<Cell const> current, std::span<double const> radiation, std::span<Cell> next,
    std::span<double> updated, PairCurrent const &pairs, bool fixedMetric = true,
    fo_ccz4::Parameters const &gravity = {},
    std::span<radiation::FrequencyGroup const> groups = {});

} // namespace grrad
