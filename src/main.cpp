// Run the periodic Sod problem with the HPX DG solver.
#include <algorithm>
#include <memory>
#include <numeric>
#include <type_traits>
#include <vector>

#include <hpx/hpx_init.hpp>

#include "ader.hpp"
#include "dg/dg_transforms.hpp"
#include "euler_state.hpp"
#include "hyper_subgrid.hpp"
#include "octogrid.hpp"
#include "options.hpp"
#include "real.hpp"
#include "runge_kutta.hpp"

void testRadiation();
constexpr int kOrder = 3;
constexpr int kDimensions = 2;
constexpr int kWidth = 64;
using T = double;
using RK = RungeKutta<T, kOrder>::type;

using SubgridType = HyperSubgrid<T, kDimensions, kWidth, kOrder, RK, EulerStateHLLC>;
using OctogridServerType = OctogridServer<SubgridType>;
using OctogridType = hpx::components::component<OctogridServerType>;

HPX_REGISTER_COMPONENT_MODULE();
HPX_REGISTER_COMPONENT(OctogridType);

using GetFaceChildrenAction = typename OctogridServerType::getFaceChildrenAction;
using RefineAction = typename OctogridServerType::refineAction;
using SetAction = typename OctogridServerType::setAction;

HPX_REGISTER_ACTION(GetFaceChildrenAction, getFaceChildrenAction);
HPX_REGISTER_ACTION(RefineAction, refineAction);
HPX_REGISTER_ACTION(SetAction, setAction);

template <typename Integrator>
void runSod() {
    HyperSubgrid<T, kDimensions, kWidth, kOrder, Integrator, EulerStateHLLC> grid;
    grid.initialize(initSodShockTube<T, kDimensions>);
    grid.applyLimiter();
    grid.output("X", 0, Real(0.0));
    T t = T(0);
    T tmax = T(.125);
    T dt;
    int iter = 0;
    while (t < tmax) {
        std::cout << "i = " << std::to_string(iter);
        std::cout << "  t = " << std::to_string(t);
        dt = std::min(grid.beginStep(), tmax - t);
        std::cout << "  dt = " << dt << std::endl;
        if constexpr (std::is_same_v<Integrator, Ader>) {
            grid.aderStep(dt);
        } else {
            for (int s = 0; s < Integrator::stageCount(); ++s) {
                grid.subStep(dt, s);
            }
            grid.endStep();
        }
        iter++;
        t += dt;
        grid.output("X", iter, t);
    }
}

int hpx_main(int argc, char* argv[]) {
    printf("\nStarting\n");
    enableFPE();
    if (!processOptions(argc, argv)) {
        return hpx::local::finalize();
    }
    printf("\nPrologue complete\n");
    if (getOptions().integrator == "ader") {
        runSod<Ader>();
    } else {
        runSod<RK>();
    }
    printf("\nStopping\n");
    return hpx::local::finalize();
}

int main(int argc, char* argv[]) {
#ifndef NDEBUG
    installFpeHandler();
#endif
    std::vector<std::string> cfg = {"hpx.commandline.allow_unknown=1"};
    cfg.push_back("hpx.stacks.small_size=1048576");
    hpx::init_params init_params;
    init_params.cfg = std::move(cfg);
    auto rc = hpx::init(argc, argv, init_params);
    return rc;
}
