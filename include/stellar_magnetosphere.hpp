// Fixed meridional background, live torsional Valencia GRMHD and 3D GRFFE.
#pragma once

#include <cstddef>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include "ffe_gr.hpp"

namespace stellar {

enum class Mode { prescribed, live };

struct Setup {
    ffe::gr::Grid grid{25, 12, 12, 2};
    int shells = 12;
    int polarRatio = 1;    // exterior rings per stellar ring
    double omega = 0.1;
    Mode mode = Mode::live;
    double floor = 0;    // initial stellar density only, no exterior atmosphere
    bool surfaceInertia = false;    // react to the enforced electric field on the inner half cell
};

struct Exchange {
    double energy{}, angular{};
    Exchange &operator+=(Exchange x) {
        energy += x.energy;
        angular += x.angular;
        return *this;
    }
};

struct Budget {
    Exchange surface, escaped, removed;
    ffe::Corrections local;
    double workError{};    // area-time integral of |P - Omega N|
    Exchange reaction;    // included in surface
    Exchange outgoing;    // outgoing characteristic flux, escaped is the nodal flux
    Budget &operator+=(Budget const &b);
};

struct Diagnostics {
    Exchange star, change, exterior, initialFloor;
    ffe::gr::Diagnostics field;
    double maxNormalJump{}, maxTangentialJump{}, maxSpinChange{};
    double maxFluxDefect{}, windingEnergy{}, thermalExcess{};
};

class System {
public:
    // The wind starts on a torque-free annulus. The tilted dipole fixture
    // has a regular conducting core. Angles in radians, fields rationalized.
    static System wind(Setup setup, double flux = 0.25, double density = 1);
    static System dipole(Setup setup, ffe::gr::Dipole field, double density = 1);
    static System magnetic(Setup setup, double current, int radial = 128, int modes = 6);

    ffe::gr::Magnetosphere const &exterior() const { return exterior_; }
    Mode mode() const { return setup_.mode; }
    double maxStep() const { return maxStep_; }
    double omega(int j) const;
    Diagnostics diagnostics() const;
    // An explicit measurement can inspect ideal-volume stages. The normal
    // step, including a coupled volume, has no such observer.
    template <class Audit>
    Budget auditStep(double dt, Audit &audit) {
        return stepImpl<true, void>(dt, nullptr, Observed<Audit>{Boundary{*this}, audit});
    }

    template <bool Track = false>
    Budget step(double dt) {
        return stepImpl<Track, void>(dt, nullptr, Boundary{*this});
    }

    // Bind volume sites to exterior() after the System reaches its final address.
    // The volume owns local sources and reports them separately from FFE repair.
    template <bool Track = false, class Volume>
    Budget step(double dt, Volume &volume) {
        return stepImpl<Track>(dt, &volume, Boundary{*this});
    }

private:
    struct Cell {
        double alpha, shift, arm, volume;    // shift is beta^phi
        double density, tau, momentum, field;    // D, tau, S_hat_phi, |B_p| at t=0
        double entropy;    // initial p/rho^2
        double radial, polar;    // signed fluxes through high faces
    };

    struct State {
        // Integrated changes in E_K, J and integral of B^phi over proper volume.
        double energy{}, angular{}, twist{};
    };

    struct Trace {
        double omega, tension, impedance;    // Omega, alpha c B_hat_phi, characteristic impedance
    };

    struct Sample {
        ffe::gr::Metric metric;
        double density, pressure, field;
    };

    Setup setup_;
    ffe::gr::Magnetosphere exterior_;
    double maxStep_;
    bool annulus_;
    int rings_;
    Exchange floor_;
    std::vector<Cell> cells_;
    std::vector<State> state_, saved_, rate_;
    std::vector<Trace> trace_;

    struct Boundary {
        using TwoPlaneTrace = void;
        System &star;
        Budget result{};

        template <int Stage, bool Track>
        double advance(ffe::gr::Mesh const &mesh, std::span<ffe::Fields const> input, double dt);

        ffe::Vector electric(ffe::gr::Point const &g, ffe::Vector b, int j, int) const {
            double const speed = (star.omega(j) * g.c + g.beta) / g.alpha;
            if (!(std::abs(speed) < 1)) {
                throw std::domain_error("Non-timelike stellar surface");
            }
            return {speed * b.y, -speed * b.x, 0};
        }
        void escape(double j) { result.escaped.angular += j; }
        void correction(double j) { result.removed.angular += j; }

        Boundary &stellarBalance() { return *this; }

        template <int Stage>
        void sample(ffe::gr::Mesh const &mesh, int i, int j, double dt, ffe::Fields, ffe::Fields f,
            ffe::Vector, ffe::Vector, ffe::Vector, ffe::Vector, ffe::Vector) {
            if (i + 1 == mesh.grid().radial) {
                // The outer penalty sets the incoming characteristic to zero.
                // Use the boundary magnetic trace and the nodal electric field.
                f.b.y = -f.e.z;
                f.b.z = f.e.y;
                auto const flux = ffe::gr::outward(mesh.point(i, j), f);
                constexpr double weight = Stage == 3 ? 2. / 3 : 1. / 6;
                double const area = dt * weight * mesh.solidAngleStep();
                result.outgoing += {area * flux.power, area * flux.torque};
            }
        }
    };

    template <class Audit>
    struct Observed : Boundary {
        Audit &audit;
        Observed &stellarBalance() { return *this; }

        template <int Stage, class... Args>
        void sample(Args const &...args) {
            Boundary::sample<Stage>(args...);
            audit.template sample<Stage>(args...);
        }
    };

    template <bool Track, class Volume>
    Budget stepImpl(double dt, Volume *volume, auto surface) {
        if (!(dt > 0 && dt <= maxStep_)) {
            throw std::invalid_argument("Invalid coupled time step");
        }
        auto const b = [&] {
            if constexpr (std::is_void_v<Volume>) {
                return exterior_.step<Track>(dt, surface);
            } else {
                return exterior_.step<Track>(dt, surface, *volume);
            }
        }();
        if constexpr (Track) {
            surface.result.surface.energy = b.injected;
            surface.result.escaped.energy = b.escaped;
            surface.result.removed.energy = b.killingLoss;
            surface.result.local = b.local;
        }
        return surface.result;
    }

    System(Setup setup, ffe::gr::Magnetosphere shell, double inner, auto sample, auto potential);
    std::size_t index(int i, int j) const {
        return std::size_t(i) * rings_ + j;
    }
    void recover(std::size_t id);
    void interiorFluxes();
};

}    // namespace stellar
