// Single-stream pressureless finite volumes on a periodic unit cube.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

namespace dust {

using Vector = std::array<double, 3>;

struct State {
    double rho{};
    Vector momentum{};
};

namespace transport_detail {

    inline double speed(State const& u) {
        if (!(u.rho >= 0 && std::isfinite(u.rho)))
            throw std::domain_error("Invalid dust density");
        double sum = 0;
        for (double m : u.momentum) {
            if (!std::isfinite(m) || (!u.rho && m))
                throw std::domain_error("Invalid dust momentum");
            if (u.rho) {
                double const v = m / u.rho;
                if (!std::isfinite(v))
                    throw std::domain_error("Invalid dust velocity");
                sum += std::abs(v);
            }
        }
        return sum;
    }

    // Paardekooper & Mellema (2006), Eqs. 9 and 17. Return dt/dx times
    // the flux, scaling the donor before forming any momentum products.
    inline State transfer(State const& l, State const& r, int axis, double dt, int width) {
        auto const donor = [=](State const& u) {
            double const q = dt * (u.momentum[axis] / u.rho) * width;
            return State{q * u.rho, {q * u.momentum[0], q * u.momentum[1], q * u.momentum[2]}};
        };
        double const ml = l.momentum[axis], mr = r.momentum[axis];
        if (ml <= 0 && mr >= 0)
            return {};    // Diverging streams or an empty upstream cell.
        if (mr >= 0)
            return donor(l);
        if (ml <= 0)
            return donor(r);

        // For opposing streams compare m^2/rho without rounding two square roots.
        // Widen before multiplying so the cross products retain their range.
        long double const left = static_cast<long double>(ml) * ml * r.rho;
        long double const right = static_cast<long double>(mr) * mr * l.rho;
        if (left > right)
            return donor(l);
        if (left < right)
            return donor(r);
        auto f = donor(l);
        auto const g = donor(r);
        f.rho = .5 * (f.rho + g.rho);
        for (int d = 0; d < 3; ++d)
            f.momentum[d] = .5 * (f.momentum[d] + g.momentum[d]);
        return f;
    }

}    // namespace transport_detail

inline void validate(State const& u) {
    transport_detail::speed(u);
}

class Mesh {
    int width_;
    std::vector<State> cells_, next_;

public:
    explicit Mesh(int width)
      : width_(width) {
        if (width <= 0)
            throw std::invalid_argument("Expected a positive dust mesh width");
        std::size_t const n = width;
        if (n > cells_.max_size() / n / n)
            throw std::length_error("Dust mesh is too large");
        cells_.resize(n * n * n);
    }

    int width() const {
        return width_;
    }
    std::size_t size() const {
        return cells_.size();
    }
    State& operator[](std::size_t i) {
        return cells_[i];
    }
    State const& operator[](std::size_t i) const {
        return cells_[i];
    }
    std::size_t index(std::array<int, 3> const& x) const {
        return (std::size_t(x[0]) * width_ + x[1]) * width_ + x[2];
    }

    // At most one outgoing face per axis. Retain half the donor mass even
    // at the CFL limit, including when incoming fluxes vanish on all sides.
    double timeStep() const {
        double maxSpeed = 0;
        for (auto const& u : cells_)
            maxSpeed = std::max(maxSpeed, transport_detail::speed(u));
        return maxSpeed ? (.5 / width_) / maxSpeed : std::numeric_limits<double>::infinity();
    }

    // One unsplit step. Each interface moves the same mass and momentum
    // out of one cell and into its neighbor, always using the old states.
    void transport(double dt) {
        if (!(dt >= 0 && std::isfinite(dt)))
            throw std::invalid_argument("Invalid dust transport interval");
        if (dt == 0)
            return;
        if (dt > timeStep())
            throw std::invalid_argument("Dust transport exceeds the CFL limit");
        transportChecked(dt);
    }

private:
    template <class Gas>
    friend class Hydro;

    void transportChecked(double dt) {
        if (width_ == 1)
            return;
        // Cancel incoming and outgoing transfers before adding the old state.
        // Even a uniform flow can overflow if the incoming face is added first.
        next_.assign(cells_.size(), State{});
        std::size_t const n = width_;
        std::array<std::size_t, 3> const stride{n * n, n, 1};
        for (int x = 0; x < width_; ++x) {
            for (int y = 0; y < width_; ++y) {
                for (int z = 0; z < width_; ++z) {
                    std::array<int, 3> const pos{x, y, z};
                    auto const i = index(pos);
                    for (int d = 0; d < 3; ++d) {
                        auto const j =
                            pos[d] + 1 == width_ ? i - (n - 1) * stride[d] : i + stride[d];
                        auto const f =
                            transport_detail::transfer(cells_[i], cells_[j], d, dt, width_);
                        next_[i].rho -= f.rho;
                        next_[j].rho += f.rho;
                        for (int a = 0; a < 3; ++a) {
                            next_[i].momentum[a] -= f.momentum[a];
                            next_[j].momentum[a] += f.momentum[a];
                        }
                    }
                }
            }
        }
        for (std::size_t i = 0; i < cells_.size(); ++i) {
            next_[i].rho += cells_[i].rho;
            for (int d = 0; d < 3; ++d)
                next_[i].momentum[d] += cells_[i].momentum[d];
            validate(next_[i]);
        }
        cells_.swap(next_);
    }
};

}    // namespace dust
