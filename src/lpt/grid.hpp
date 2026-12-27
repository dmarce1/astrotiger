// Slabs of a cubic real grid and its Hermitian half-spectrum.
#pragma once

#include <cstddef>
#include <vector>

namespace dark_matter::lpt {

// Only the distributed backend depends on HPX collectives. The serial
// reference has no group and always uses ordinary FFTW storage order.
struct Group {
    int rank;
    int sites;

    using Samples = std::vector<double>;
    virtual std::vector<Samples> gather(Samples samples) = 0;
    virtual void require(bool success, char const* message) = 0;
};

struct Grid {
    int n;
    int first;
    int rows;
    Group* group;

    std::size_t cells() const {
        return std::size_t(rows) * n * n;
    }

    std::size_t coefficients() const {
        return std::size_t(rows) * n * (n / 2 + 1);
    }

    // hpxfft leaves Fourier space transposed. The first spectral axis
    // then indexes global y, while the first real axis still indexes x.
    void modes(auto const& apply) const {
        std::size_t i = 0;
        for (int row = first; row < first + rows; ++row) {
            for (int column = 0; column < n; ++column) {
                int const x = group ? column : row;
                int const y = group ? row : column;
                for (int z = 0; z <= n / 2; ++z)
                    apply(i++, x, y, z);
            }
        }
    }

    // Run a potentially throwing local preparation before a collective.
    // All peers must either enter the next transform or abandon the job.
    void prepare(auto const& work, char const* message) const {
        if (!group) {
            work();
            return;
        }
        bool ok = true;
        try {
            work();
        } catch (...) {
            ok = false;
        }
        group->require(ok, message);
    }
};

}    // namespace dark_matter::lpt
