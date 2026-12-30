// Single-stream pressureless finite volumes on a periodic unit cube.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

namespace dust {

using Vector = std::array<double, 3>;

struct State {
    double rho{};
    Vector momentum{};
    double thermal{};    // Internal energy per volume, advected with this bin.
};

namespace transport_detail {

    inline double speed(State const& u) {
        if (!(u.rho >= 0 && std::isfinite(u.rho)))
            throw std::domain_error("Invalid dust density");
        if (!(u.thermal >= 0 && std::isfinite(u.thermal)) || (!u.rho && u.thermal))
            throw std::domain_error("Invalid dust thermal energy");
        double sum = 0;
        for (double m : u.momentum) {
            if (
#ifndef NDEBUG
                !std::isfinite(m) ||
#endif
                (!u.rho && m))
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

    // Compare mL^2 rhoR with mR^2 rhoL for opposing streams. Two products
    // on each side can round differently even for a stationary shock.
    inline int compareIncident(double ml, double mr, double rhoL, double rhoR) {
        if constexpr (std::numeric_limits<long double>::max_exponent > 3224) {
            // Every product of three finite nonzero doubles fits. Accept a
            // sign only when the gap exceeds the rounding error on both sides.
            long double const left = static_cast<long double>(ml) * ml * rhoR;
            long double const right = static_cast<long double>(mr) * mr * rhoL;
            constexpr auto margin = 1 + 8 * std::numeric_limits<long double>::epsilon();
            if (left > right * margin)
                return 1;
            if (right > left * margin)
                return -1;
        }

        // Three normalized binary64 significands give a 157–159 bit product.
        // Align at most two exponent bits in the density before multiplying.
        using Word = std::uint64_t;
        using Wide = __uint128_t;
        int el, er, dl, dr;
        Word const l = std::frexp(ml, &el) * 0x1p53;
        Word const r = std::frexp(-mr, &er) * 0x1p53;
        Word const a = std::frexp(rhoR, &dr) * 0x1p53;
        Word const b = std::frexp(rhoL, &dl) * 0x1p53;
        int const gap = 2 * (el - er) + dr - dl;
        if (gap > 2 || gap < -2)
            return gap;
        auto const product = [](Word m, Word density) {
            Wide const square = Wide(m) * m;
            Wide const low = Wide(Word(square)) * density;
            Wide const high = (square >> 64) * density + (low >> 64);
            return std::pair{high, Word(low)};
        };
        auto const left = product(l, a << std::max(gap, 0));
        auto const right = product(r, b << std::max(-gap, 0));
        return (left > right) - (left < right);
    }

    // Paardekooper & Mellema (2006), Eqs. 9 and 17. Return dt/dx times
    // the flux, scaling the donor before forming any momentum products.
    struct SeedFlux : State {
        double seed{};
    };

    template <bool Track = false>
    inline auto transfer(State const& l, State const& r, int axis, double dt, int width,
        double seedL = 0., double seedR = 0.) {
        using Flux = std::conditional_t<Track, SeedFlux, State>;
        auto const donor = [=](State const& u, double seed) -> Flux {
            double const q = dt * (u.momentum[axis] / u.rho) * width;
            State const f{q * u.rho, {q * u.momentum[0], q * u.momentum[1], q * u.momentum[2]},
                q * u.thermal};
            if constexpr (Track) return {f, q * seed};
            else return f;
        };
        double const ml = l.momentum[axis], mr = r.momentum[axis];
        if (ml <= 0 && mr >= 0)
            return Flux{};    // Diverging streams or an empty upstream cell.
        if (mr >= 0)
            return donor(l, seedL);
        if (ml <= 0)
            return donor(r, seedR);

        int const direction = compareIncident(ml, mr, l.rho, r.rho);
        if (direction > 0)
            return donor(l, seedL);
        if (direction < 0)
            return donor(r, seedR);
        auto f = donor(l, seedL);
        auto const g = donor(r, seedR);
        f.rho = .5 * (f.rho + g.rho);
        f.thermal = .5 * (f.thermal + g.thermal);
        if constexpr (Track) f.seed = .5 * (f.seed + g.seed);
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
    std::size_t bins_;
    std::vector<State> cells_, next_;

public:
    explicit Mesh(int width, std::size_t bins = 1)
      : width_(width), bins_(bins) {
        if (width <= 0)
            throw std::invalid_argument("Expected a positive dust mesh width");
        if (!bins)
            throw std::invalid_argument("Expected at least one dust grain size");
        std::size_t const n = width;
        if (n > cells_.max_size() / n / n / bins)
            throw std::length_error("Dust mesh is too large");
        cells_.resize(n * n * n * bins);
    }

    int width() const {
        return width_;
    }
    // Bins are contiguous within each cell. All bins reuse one mesh
    // and the same transport workspace, sized for a single bin.
    std::size_t size() const {
        return cells_.size() / bins_;
    }
    std::size_t bins() const { return bins_; }
    State& operator()(std::size_t i, std::size_t bin) {
        return cells_[i * bins_ + bin];
    }
    State const& operator()(std::size_t i, std::size_t bin) const {
        return cells_[i * bins_ + bin];
    }
    std::span<State> cell(std::size_t i) {
        return std::span(cells_).subspan(i * bins_, bins_);
    }
    std::span<State const> cell(std::size_t i) const {
        return std::span(cells_).subspan(i * bins_, bins_);
    }
    State& operator[](std::size_t i) { return (*this)(i, 0); }
    State const& operator[](std::size_t i) const { return (*this)(i, 0); }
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

    // One unsplit step. Move the same mass, momentum and thermal energy
    // out of one cell and into its neighbor, always using the old states.
    void transport(double dt, std::span<double> seeds = {}) {
        if (!seeds.empty()) {
            if (seeds.size() != cells_.size())
                throw std::invalid_argument("Inconsistent grain number field");
            for (std::size_t i = 0; i < cells_.size(); ++i)
                if (!(seeds[i] >= 0 && std::isfinite(seeds[i]) && bool(seeds[i]) == bool(cells_[i].rho)))
                    throw std::domain_error("Invalid grain number density");
        }
        if (!(dt >= 0 && std::isfinite(dt)))
            throw std::invalid_argument("Invalid dust transport interval");
        if (dt == 0)
            return;
        if (dt > timeStep())
            throw std::invalid_argument("Dust transport exceeds the CFL limit");
        if (seeds.empty()) return transportChecked(dt);
        if (width_ == 1) return;
        std::vector<double> delta(size());
        for (std::size_t bin = 0; bin < bins_; ++bin) {
            if (bin) std::fill(delta.begin(), delta.end(), 0.);
            transportBin<true>(dt, bin, seeds, delta);
        }
    }

private:
    template <class Gas>
    friend class Hydro;

    void transportChecked(double dt) {
        if (width_ == 1)
            return;
        for (std::size_t bin = 0; bin < bins_; ++bin)
            transportBin(dt, bin);
    }

    template <bool Track = false>
    void transportBin(double dt, std::size_t bin, std::span<double> seeds = {},
        std::span<double> delta = {}) {
        // Cancel incoming and outgoing transfers before adding the old state.
        // Even a uniform flow can overflow if the incoming face is added first.
        next_.assign(size(), State{});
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
                        auto const f = transport_detail::transfer<Track>(
                            (*this)(i, bin), (*this)(j, bin), d, dt, width_,
                            Track ? seeds[i * bins_ + bin] : 0.,
                            Track ? seeds[j * bins_ + bin] : 0.);
                        if constexpr (Track) {
                            delta[i] -= f.seed;
                            delta[j] += f.seed;
                        }
                        next_[i].rho -= f.rho;
                        next_[j].rho += f.rho;
                        next_[i].thermal -= f.thermal;
                        next_[j].thermal += f.thermal;
                        for (int a = 0; a < 3; ++a) {
                            next_[i].momentum[a] -= f.momentum[a];
                            next_[j].momentum[a] += f.momentum[a];
                        }
                    }
                }
            }
        }
        for (std::size_t i = 0; i < next_.size(); ++i) {
            auto const& u = (*this)(i, bin);
            next_[i].rho += u.rho;
            next_[i].thermal += u.thermal;
            for (int d = 0; d < 3; ++d)
                next_[i].momentum[d] += u.momentum[d];
            validate(next_[i]);
            if constexpr (Track) {
                delta[i] += seeds[i * bins_ + bin];
                if (!(delta[i] >= 0 && std::isfinite(delta[i]) && bool(delta[i]) == bool(next_[i].rho)))
                    throw std::range_error("Unrepresentable advected grain number");
            }
        }
        if constexpr (Track)
            for (std::size_t i = 0; i < next_.size(); ++i)
                seeds[i * bins_ + bin] = delta[i];
        if (bins_ == 1)
            cells_.swap(next_);
        else
            for (std::size_t i = 0; i < next_.size(); ++i)
                (*this)(i, bin) = next_[i];
    }
};

}    // namespace dust
