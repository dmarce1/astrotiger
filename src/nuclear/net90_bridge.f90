! net90 indexes temperature first, then nuclei, then electrons.
subroutine astro_net90_species(charges, masses) bind(C)
    use iso_c_binding
    use nuclear90_module, only: a, z, niso
    implicit none
    integer(c_int), intent(out) :: charges(niso), masses(niso)
    charges = nint(z(2:niso+1))
    masses = nint(a(2:niso+1))
end subroutine

subroutine astro_net90_step(rho, temp, dt, cv, dedye, xin, xout, tout, heat, success) bind(C)
    use iso_c_binding
    use nuclear90_module, only: niso, iso, a, z, ye, be, MeVperparticle2erg, Eneutr, Eaneutr, NR_iter
    implicit none
    real(c_double), value :: rho, temp, dt, cv, dedye
    real(c_double), intent(in) :: xin(niso)
    real(c_double), intent(out) :: xout(niso), tout, heat
    integer(c_int), intent(out) :: success
    integer :: iterations
    real(c_double) :: total, charge, initial_ye

    success = 0
    ye = sum(xin * z(2:niso+1) / a(2:niso+1))
    initial_ye = ye
    call net90(temp, xin, rho, dt, .true., .true., .true., cv, 0.d0, 0.d0, dedye, 0.7d0, &
               tout, xout, total, heat, iterations)
    if (iterations < 2 .or. iterations >= NR_iter) return
    charge = sum(xout * z(2:niso+1) / a(2:niso+1))
    if (.not.(abs(charge-ye) <= 1.d-12 .and. abs(total-1.d0) <= 1.d-12)) return
    ! Apply the same normalization to the binding energy and charge as to X.
    ! Both neutrino losses are already integrated over the accepted substep.
    xout = xout / total
    heat = MeVperparticle2erg * (sum((xout-xin) * be(2:iso-1) / a(2:iso-1)) &
           + be(iso) * (charge/total-initial_ye)) - Eneutr - Eaneutr
    success = 1
end subroutine
