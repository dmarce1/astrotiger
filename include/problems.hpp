#pragma once

#include <string>
#include <string_view>

#include "riemann_solver.hpp"

struct Options;

namespace problems {

// The catalog and the fixed-size grid instantiations share the same extents.
struct Mesh {
    int width;
    int order;
};

inline constexpr Mesh kHydro{64, 3};
inline constexpr Mesh kBrioWu{256, 2};
inline constexpr Mesh kAlfven{32, 3};
inline constexpr Mesh kAlfven3D{8, 3};
inline constexpr Mesh kOrszagTang{64, 2};
inline constexpr Mesh kSlab{256, 1};
inline constexpr Mesh kPulse{kSlab.width, 3};
inline constexpr Mesh kExchange{64, 1};
inline constexpr Mesh kDiffusion{16, 3};

struct Run {
    std::string_view name;
    double finalTime;
    int width;
    int order;
    bool output;
    int outputEvery;
    std::string const& restart;
    int checkpointInterval;
    bool srhd = false;
    RiemannSolver srhdSolver = kDefaultSrhdSolver;
    std::string_view integrator = "rk";
    bool movieSlice = false;    // Movie driver requests a compact central section.
};

bool isMHD(std::string name);
void list();
void run(Options const& options);
void runGravity(Options const& options);
void runScf(Options const &options);
void runDarkMatter(Options const &options);
void runHydro(Run const& run);
void runMHD(Run const& run);
void runVolumeHydro(Run const& run);
void runVolumeRadiation(Run const& run);
void runLiteratureHydro(Run const& run);
void runLiteratureGravity(Run const& run);
void runLiteratureRadiation(Run const& run);
void runRadiationHydro(Run const &run);
void runFront(Run const& run);
void runMarshak(Run const& run);
void runMarshakM2(Run const& run);
void runMarshakM3(Run const& run);
void runMarshakM4(Run const& run);
void runPeriodicRadiation(Run const& run);
void runEnsman(Run const& run);
void runFld(Run const& run);
void runMcfld(Run const& run);
void runPn(Run const& run);
void runGaussian(Run const& run);
void runGaussianM1(Run const& run);
void runGaussianM2(Run const& run);
void runGaussianM3(Run const& run);
void runGaussianM4(Run const& run);
void runRadiationM1(Run const& run);
void runRadiationM2(Run const& run);
void runRadiationM3(Run const& run);
void runRadiationM4(Run const& run);
void runDiffusion(Run const& run);

}    // namespace problems
