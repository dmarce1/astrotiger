// C++17 boundary between the host mesh traversal and the CUDA kernels.
#pragma once

#include <cstddef>
#include <memory>
#include <vector>

namespace astro_cuda::species_device::positivity {

struct Basis {
    int modes, controls;
    std::vector<double> coefficients;
};

bool limit(Basis const& basis, std::size_t cells, int count, double const* const* gas,
    double* density, double* higher, double const* reference);

// Owner cells precede compact ghosts. A mortar's two signed mass changes
// and correction weights are in their respective cells' density units.
struct Edge {
    std::size_t left, right;
    double fl, fr, wl, wr;
};

class Transport {
    struct Storage;
    std::unique_ptr<Storage> work_;

public:
    Transport(std::size_t cells, int count);
    ~Transport();
    void load(std::size_t start, std::size_t n, double const* means, double const* gas = nullptr);
    bool negative();

    void reserve(std::size_t all, std::size_t faces, bool donor, bool correct);
    void edges(std::size_t start, std::size_t n, Edge const* list, double const* transfers);
    void connect(std::size_t const* ends, std::size_t const* entries, std::size_t n);

    double step(double remaining);
    void fractions(double value);
    void send(std::size_t start, std::size_t n, double* output);
    void receive(std::size_t start, std::size_t n, double const* input);
    void sweep();
    void budgets();
    void correct();
    bool invalid();
    void save(std::size_t start, std::size_t n, double* means, double* totals = nullptr);
};

}    // namespace astro_cuda::species_device::positivity
