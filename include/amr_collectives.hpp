#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace amr::distributed {

std::size_t rank();
std::size_t sites();

// One driver per locality enters these collectives in the same order, even
// when it owns no patches. Outside HPX both operations use a single site.
// Supply one buffer per destination, including empty ones. The returned
// buffers are indexed by source and preserve each sender's order.
std::vector<std::vector<double>> exchange(std::vector<std::vector<double>> &&outgoing);
using Words = std::vector<std::vector<std::uint32_t>>;
Words exchangeWords(Words &&outgoing);

// The callback borrows its context for this call only. It must be
// independent of incoming data. Even on failure, finish the exchange
// before returning to the driver's next collective.
struct InteriorWork {
    void const *context;
    void (*run)(void const *);

    template <class F>
    explicit InteriorWork(F const &f)
        : context(&f)
        , run([](void const *arg) { (*static_cast<F const *>(arg))(); }) {}

    void operator()() const { run(context); }
};

std::vector<std::vector<double>> exchangeDuring(
    std::vector<std::vector<double>> &&outgoing, InteriorWork work);

// Componentwise maxima in one collective, including any solver failure flag.
std::array<double, 4> maximum(std::array<double, 4> local);

}    // namespace amr::distributed
