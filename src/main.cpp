// Select a problem once, before entering the physics-specific timestep loop.
#include <cstdio>
#include <exception>
#include <string>
#include <utility>
#include <vector>

#include <hpx/hpx_init.hpp>

#include "dg/dg_transforms.hpp"
#include "euler_state.hpp"
#include "hyper_subgrid.hpp"
#include "octogrid.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "runge_kutta.hpp"
#include "util.hpp"

constexpr int kOrder = problems::kHydro.order;
constexpr int kDimensions = 2;
constexpr int kWidth = problems::kHydro.width;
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

int hpx_main(int argc, char* argv[]) {
    try {
        if (processOptions(argc, argv)) {
            auto const& options = getOptions();
            if (options.run.listProblems) {
                problems::list();
            } else {
                enableFPE();
                problems::run(options);
            }
        }
    } catch (std::exception const& error) {
        std::fprintf(stderr, "astrotiger: %s\n", error.what());
        hpx::local::finalize();
        return 1;
    }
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
