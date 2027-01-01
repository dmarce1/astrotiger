#pragma once

#include <array>
#include <cstddef>
#include <exception>
#include <random>
#include <span>
#include <stdexcept>
#include <vector>

#include "grrad_dg.hpp"
#include "grrad_diffusion.hpp"

namespace grrad {

namespace gpu {
bool available() noexcept;
}

// One driver per participating HPX locality. A contiguous block of x columns
// per site, with x fastest in local memory. Store whole elements (all nodes,
// bands and fields) on their owner. Call collective methods in the same order.
class Parallel {
public:
    Parallel(Shape shape, bool distributed, bool cuda);

    Shape shape() const { return global; }
    Shape localShape() const { return local; }
    std::size_t offset() const { return first; }
    std::size_t size() const { return count; }
    std::size_t rank() const { return me; }
    std::size_t sites() const { return ranks; }
    bool device() const { return accelerator; }
    std::size_t owner(std::size_t x) const;
    std::size_t packetOwner(double xInBoxLengths) const;

    // All spans are LOCAL, except for replicated band metadata. Input and
    // output must be disjoint. Discard trial output on a collective failure.
    void advance(Transport &tr, Vec const &dx, double dt,
        std::span<fo_ccz4::State const> geometry, std::span<double const> u, std::span<double> next,
        std::span<Material const> matter = {}, std::span<radiation::FrequencyGroup const> groups = {},
        std::span<State> gasGain = {}, std::span<Moments> stress = {}) const;

    double rhs(Transport &tr, Shape orders, Vec const &dx,
        std::span<fo_ccz4::State const> geometry, std::span<double const> u, std::span<double> rate,
        std::span<Material const> matter = {}, std::span<radiation::FrequencyGroup const> groups = {},
        std::span<State> gasGain = {}, std::span<Moments> stress = {}) const;

    void advanceCoupled(Transport &tr, Vec const &dx, double dt, std::span<Cell const> current,
        std::span<double const> u, std::span<Cell> next, std::span<double> updated,
        Opacity const &opacity, bool fixedMetric = true, fo_ccz4::Parameters const &gravity = {},
        std::span<radiation::FrequencyGroup const> groups = {}) const;

    void advanceCoupled(Transport &tr, Vec const &dx, double dt, std::span<Cell const> current,
        std::span<double const> u, std::span<Cell> next, std::span<double> updated,
        PairCurrent const &pairs, bool fixedMetric = true, fo_ccz4::Parameters const &gravity = {},
        std::span<radiation::FrequencyGroup const> groups = {}) const;

    int implicitDiffusion(Vec const &dx, double dt, std::span<fo_ccz4::State const> geometry,
        std::span<Material const> matter, std::span<double> energy, bool limited = true,
        double tolerance = 1.e-12, bool closedX = false) const;

    // Redistribute packet census by the periodic x coordinate (box starts at zero).
    // Packet weights and coordinates are preserved, including unwrapped positions.
    void migrate(std::vector<Packet> &packets, double length) const;
    HybridStep hybrid(std::span<Packet const> packets, double J, HybridLayer const &layer,
        PacketMetric const &metric, double time, double dt, std::mt19937_64 &rng,
        std::size_t emitter, PacketDeposit const &deposit = {}) const;

    // A local operation which might throw must vote before the next channel
    // transfer. Finish unwinding before suspending an HPX task.
    using Vote = std::array<double, 7>; // maxima[0..3], sums[4..5], failed[6]
    Vote reduce(Vote localVote) const;
    template <class Work>
    Vote checked(Work &&work, Vote &v) const {
        std::exception_ptr failure;
        try {
            work();
        } catch (...) {
            failure = std::current_exception();
            v[6] = 1;
        }
        Vote const result = reduce(v);
        if (failure) {
            std::rethrow_exception(failure);
        }
        if (result[6]) {
            throw std::runtime_error("GR radiation failed on another locality");
        }
        return result;
    }
    template <class Work>
    void checked(Work &&work) const {
        Vote vote{};
        checked(work, vote);
    }

    // Packed low and high x traces, returned in the same order with the
    // exterior values of the periodic neighbors. No interior values sent.
    std::vector<double> faces(std::vector<double> traces) const;

private:
    Shape global, local;
    std::size_t me, ranks, first, count;
    bool accelerator;

    template <class Model>
    void coupled(Transport &tr, Vec const &dx, double dt, std::span<Cell const> current,
        std::span<double const> u, std::span<Cell> next, std::span<double> updated,
        Model const &model, bool fixed, fo_ccz4::Parameters const &gravity,
        std::span<radiation::FrequencyGroup const> groups) const;

    double stage(Transport &tr, Shape orders, Vec const &dx, double dt, bool nodal,
        std::span<fo_ccz4::State const> geometry, std::span<double const> u, std::span<double> out,
        std::span<Material const> matter, std::span<radiation::FrequencyGroup const> groups,
        std::span<State> gasGain, std::span<Moments> stress,
        fo_ccz4::Parameters const *gravity, Vec &speed, bool fixedOpacity = false) const;
};

} // namespace grrad
