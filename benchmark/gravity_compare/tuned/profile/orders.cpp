// Compare the same periodic solution and both analytic norms as in the sweep.
#include <cstdio>
#include <cstdlib>

#include "problem.hpp"

extern int cut10, cut8, cut6;

int main(int argc, char** argv) {
    using namespace gravity_benchmark;
    if (argc != 4)
        return 2;
    cut10 = std::atoi(argv[1]);
    cut8 = std::atoi(argv[2]);
    cut6 = std::atoi(argv[3]);
    Problem p(64, true);
    gravity::Solver solver(64, length,
        {.boundary = Boundary::periodic,
            .order = 4,
            .gravitationalConstant = G,
            .method = Method::fmm,
            .fmm = {12, 9, 4, true}});
    solver.solve(p.rho);
    Error phi, g;
    p.each([&](int i, int j, int k) {
        auto const ref = p.exact(i, j, k);
        phi.add(solver.potential(i, j, k), ref.potential);
        auto const accel = solver.acceleration(i, j, k);
        for (int d = 0; d < 3; ++d)
            g.add(accel[d], ref.acceleration[d]);
    });
    std::printf("%.16g %.16g\n", phi.relative(), g.relative());
}
