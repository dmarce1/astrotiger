// Uniform first-order volume MHD. Magnetic faces are shared by their two
// neighbors. All four faces touching an edge use the same electric field.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include "mhd_volume.hpp"

namespace mhd::volume {

class ConstrainedGrid {
    using Fluid = std::array<double, 5>;
    Shock kind_;
    int width_;
    std::array<int, 3> stride_;
    double h_;
    bool open_;
    double bx_;
    std::vector<State> cells_;
    std::vector<Fluid> change_;
    std::vector<Point> faces_, next_, emf_;
    State expected_{};

    int neighbor(int p, int d, int sign) const {
        int const s = stride_[d];
        int const i = p / s % width_;
        return p + sign * ((sign < 0 ? i == 0 : i + 1 == width_) ? s * (1 - width_) : s);
    }
    bool lower(int p) const {
        return p < stride_[0];
    }
    bool upper(int p) const {
        return p >= (width_ - 1) * stride_[0];
    }
    double lowFace(std::vector<Point> const& b, int p, int d) const {
        return open_ && d == 0 && lower(p) ? bx_ : b[neighbor(p, d, -1)][d];
    }

    // The two Riemann states have one common normal trace. Preserve their
    // gas pressures while replacing the cell-averaged normal component.
    static State trace(State u, int d, double bn) {
        double& b = u[5 + d];
        u[4] += .5 * (bn - b) * (bn + b);
        b = bn;
        return u;
    }
    State boundary(int p, int sign) const {
        if (kind_ == Shock::brio)
            return cells_[p].flux(0, 0.);
        return shockState(Shock::ryu, {sign < 0 ? 0. : 1., 0, 0}).flux(0, 0.);
    }

    // Gardiner & Stone (2005), Eq. 49 with alpha=0. Scatter the four
    // cell-centred contributions and the four Riemann fluxes to each edge.
    void depositCell(int p) {
        auto const& u = cells_[p];
        for (int e = 0; e < 3; ++e) {
            int const a = (e + 1) % 3, b = (e + 2) % 3;
            double const electric = (u[b] * u[5 + a] - u[a] * u[5 + b]) / u[3];
            int const pa = neighbor(p, a, -1), pb = neighbor(p, b, -1);
            for (int edge : {p, pa, pb, neighbor(pa, b, -1)})
                emf_[edge][e] -= .25 * electric;
        }
    }
    void depositFace(int p, int d, State const& flux) {
        int const a = (d + 1) % 3, b = (d + 2) % 3;
        double const ea = .5 * flux[5 + b], eb = -.5 * flux[5 + a];
        emf_[p][a] += ea;
        emf_[neighbor(p, b, -1)][a] += ea;
        emf_[p][b] += eb;
        emf_[neighbor(p, a, -1)][b] += eb;
    }

    // Both tube data sets are planar. At the two exterior x planes the
    // x-flux itself supplies the edge EMF, including any reservoir inflow.
    double lowEdge(int p, int d, int e) const {
        if (open_ && d == 0 && lower(p)) {
            auto const f = boundary(p, -1);
            return e == 1 ? f[7] : -f[6];
        }
        return emf_[neighbor(p, d, -1)][e];
    }

    void curl(double lambda) {
        for (int p = 0; p < size(); ++p) {
            for (int d = 0; d < 3; ++d) {
                int const a = (d + 1) % 3, b = (d + 2) % 3;
                double const da = emf_[p][b] - lowEdge(p, a, b);
                double const db = emf_[p][a] - lowEdge(p, b, a);
                next_[p][d] = faces_[p][d] + lambda * (db - da);
            }
        }
    }

    State updated(int p, double lambda) const {
        State u{};
        for (int f = 0; f < 5; ++f)
            u[f] = cells_[p][f] + lambda * change_[p][f];
        for (int d = 0; d < 3; ++d)
            u[d + 5] = .5 * (next_[p][d] + lowFace(next_, p, d));
        return u;
    }

    static int checkedWidth(Shock kind, int n) {
        if (n < 4 || n > 1290 || (tube(kind) && n % 2) || (kind == Shock::sheet && n % 4))
            throw std::invalid_argument("3D FV MHD requires 4 <= N <= 1290, even N for "
                                        "tubes and N divisible by four for current sheets");
        return n;
    }

    State initialize(Point const& x) const {
        if (tube(kind_) || kind_ == Shock::sheet)
            return shockState(kind_, x);
        // Integrate conserved data in 3D for cells touching a sphere.
        // Away from the transition, constant blast states need no work.
        if (kind_ != Shock::ot) {
            double const r = std::hypot(x[0] - .5, x[1] - .5, x[2] - .5);
            double const reach = .5 * std::numbers::sqrt3 * h_;
            if (r > .115 + reach || (kind_ != Shock::rotor && r < .1 - reach))
                return shockState(kind_, x);
        }
        State average{};
        // Symmetric tensor-product midpoint rule. Components B_d are
        // independent of x_d, hence the same quadrature applies on faces.
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                for (int k = 0; k < 4; ++k) {
                    Point const point{x[0] + h_ * (i - 1.5) / 4, x[1] + h_ * (j - 1.5) / 4,
                        x[2] + h_ * (k - 1.5) / 4};
                    auto const u = shockState(kind_, point);
                    for (int f = 0; f < State::kPsi; ++f)
                        average[f] += u[f] / 64;
                }
        return average;
    }

public:
    explicit ConstrainedGrid(Shock kind, int n)
      : kind_(kind)
      , width_(checkedWidth(kind, n))
      , stride_{n * n, n, 1}
      , h_(1. / n)
      , open_(tube(kind))
      , bx_(open_ ? shockState(kind, {})[5] : 0.)
      , cells_(n * n * n)
      , change_(cells_.size())
      , faces_(cells_.size())
      , next_(cells_.size())
      , emf_(cells_.size()) {
        for (int p = 0; p < size(); ++p) {
            cells_[p] = initialize(center(p));
            for (int d = 0; d < 3; ++d)
                faces_[p][d] = cells_[p][5 + d];
        }
        expected_ = totals();
    }

    int size() const {
        return int(cells_.size());
    }
    double width() const {
        return h_;
    }
    Point center(int p) const {
        return {(p / stride_[0] + .5) * h_, (p / stride_[1] % width_ + .5) * h_,
            (p % width_ + .5) * h_};
    }
    State const& state(int p) const {
        return cells_[p];
    }
    State totals() const {
        State result{};
        for (auto const& u : cells_)
            for (int f = 0; f < State::kPsi; ++f)
                result[f] += u[f] / size();
        return result;
    }
    State const& expected() const {
        return expected_;
    }
    double maxDivergence() const {
        double result = 0;
        for (int p = 0; p < size(); ++p) {
            double div = 0;
            for (int d = 0; d < 3; ++d)
                div += faces_[p][d] - lowFace(faces_, p, d);
            result = std::max(result, std::abs(div) / h_);
        }
        return result;
    }

    double advance(double remaining) {
        std::fill(change_.begin(), change_.end(), Fluid{});
        std::fill(emf_.begin(), emf_.end(), Point{});
        State net{};
        double speed = 0;
        for (int p = 0; p < size(); ++p) {
            depositCell(p);
            if (open_ && lower(p)) {
                auto const in = boundary(p, -1);
                for (int f = 0; f < 5; ++f)
                    change_[p][f] += in[f];
                for (int f = 0; f < State::kPsi; ++f)
                    net[f] += in[f];
            }
            for (int d = 0; d < 3; ++d) {
                int const q = neighbor(p, d, 1);
                bool const outlet = open_ && d == 0 && upper(p);
                double const b = faces_[p][d];
                State const l = trace(cells_[p], d, b);
                State const r = trace(cells_[q], d, b);
                State flux;
                if (outlet) {
                    // The outlet flux uses different states from the CFL traces.
                    auto const sl = l.eigenvalues(d), sr = r.eigenvalues(d);
                    speed = std::max({speed, -sl.lower(), sl.upper(), -sr.lower(), sr.upper()});
                    flux = boundary(p, 1);
                } else {
                    flux = State::ctFlux(l, r, d, speed);
                }
                for (int f = 0; f < 5; ++f) {
                    change_[p][f] -= flux[f];
                    if (!outlet)
                        change_[q][f] += flux[f];
                }
                if (outlet) {
                    for (int f = 0; f < State::kPsi; ++f)
                        net[f] -= flux[f];
                } else {
                    depositFace(p, d, flux);
                }
            }
        }
        if (open_) {
            // Replace the periodic seam contributions on the upper face.
            for (int p = size() - stride_[0]; p < size(); ++p) {
                auto const f = boundary(p, 1);
                emf_[p][1] = f[7];
                emf_[p][2] = -f[6];
            }
        }
        double dt = std::min(remaining, .22 * h_ / speed);
        for (int retry = 0; retry < 12; ++retry, dt *= .5) {
            double const lambda = dt / h_;
            curl(lambda);
            bool valid = true;
            for (int p = 0; p < size() && valid; ++p)
                valid = updated(p, lambda).sanityCheck();
            if (valid && dt > 0) {
                for (int p = 0; p < size(); ++p)
                    cells_[p] = updated(p, lambda);
                faces_.swap(next_);
                if (open_) {
                    double const weight = dt * h_ * h_;
                    for (int f = 0; f < State::kPsi; ++f)
                        expected_[f] += weight * net[f];
                }
                return dt;
            }
        }
        throw std::runtime_error("3D MHD CT step has no admissible update");
    }
};

}    // namespace mhd::volume
