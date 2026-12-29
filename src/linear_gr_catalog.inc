// Linearized spacetime entries in the uniform problem catalog.
        {"linear_gr_wave", 1, {32, 3}, runLinearGr, "harmonic 1PM transverse gravitational wave"},
        {"grhd_linear_gr", 0.25, {32, 3}, runLinearGrHydro, "Valencia GRHD + harmonic 1PM density mode"},
        {"grhd_poisson", 0.25, {32, 3}, runGrhdPoisson, "Valencia GRHD + scalar Poisson gauge"},
#ifdef OCTOII_POISSON_FFTW
        {"grhd_svt", 0.25, {32, 3}, runGrhdPoisson, "Valencia GRHD + scalar-vector-tensor gravity"},
        {"grhd_svt_2d", 0.25, {16, 3}, runGrhdPoisson, "2D Valencia + scalar-vector-tensor gravity"},
        {"grhd_svt_3d", 0.25, {8, 3}, runGrhdPoisson, "3D Valencia + scalar-vector-tensor gravity"},
        {"grhd_poisson_2d", 0.25, {16, 3}, runGrhdPoisson, "2D Valencia + scalar Poisson gauge"},
        {"grhd_poisson_3d", 0.25, {8, 3}, runGrhdPoisson, "3D Valencia + scalar Poisson gauge"},
#endif
        {"linear_gr_source", 1, {32, 3}, runLinearGr, "harmonic 1PM moving stress-energy mode"},
