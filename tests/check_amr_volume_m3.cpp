#include <hpx/hpx.hpp>

#include "check_amr_volume_angular.hpp"

bool checkVolumeM3() {
    return angular_test::verify<radiation::M3>();
}

HPX_PLAIN_ACTION(checkVolumeM3, checkVolumeM3Action);

int main(int argc, char** argv) {
    return angular_test::check<radiation::M3, checkVolumeM3Action>(argc, argv);
}
