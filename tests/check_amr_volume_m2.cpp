#include <hpx/hpx.hpp>

#include "check_amr_volume_angular.hpp"

bool checkVolumeM2() {
    return angular_test::verify<radiation::M2>();
}

HPX_PLAIN_ACTION(checkVolumeM2, checkVolumeM2Action);

int main(int argc, char** argv) {
    return angular_test::check<radiation::M2, checkVolumeM2Action>(argc, argv);
}
