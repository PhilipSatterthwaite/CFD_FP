module dropspecies
  use precision
  use constants
  implicit none

  real(WP), dimension(:), pointer :: spec_molarmasses
  integer :: nvap_specs
  

  contains
end module dropspecies

subroutine dropspecies_initialize(nspecs)
  use dropspecies
  implicit none

  integer, intent(in) :: nspecs
  integer :: i

  nvap_specs = nspecs
  allocate(spec_molarmasses(nspecs))
  do i = 1,nspecs
    if (i.eq.1) then
       spec_molarmasses(i) = 0.1002_WP !(double checked)
    else if (i.eq.2) then
        spec_molarmasses(i) = 0.14229_WP !(double checked)
    else if (i.eq.3) then
        spec_molarmasses(i) = 0.17034_WP !(double checked)
    else if (i.eq.4) then
        spec_molarmasses(i) = 0.226448_WP !(double checked)
    end if
  end do

end subroutine dropspecies_initialize

subroutine dropspecies_computeheatcapacity(iSpec,temp,cp)
  use dropspecies
  implicit none

  integer, intent(in) :: iSpec
  real(WP), intent(in) :: temp
  real(WP), intent(out) :: cp

  if (iSpec.eq.1) then
      ! n-heptane
      cp = 101.121_WP + 9.7739e-1_WP*temp - 3.0712e-3_WP*temp**2 + 4.1844e-6_WP*temp**3 !(double checked)
  else if (iSpec.eq.2) then
  ! n-decane
    cp = 79.741_WP + 1.6926_WP*temp - 4.5287E-3_WP*temp**2 + 4.9769e-6_WP*temp**3 !(double checked)
  else if (iSpec.eq.3) then
    ! n-dodecane
    cp = 84.485_WP + 2.0358_WP*temp - 5.0981E-3_WP*temp**2 + 5.2186e-6_WP*temp**3 !(double checked)
  else if (iSpec.eq.4) then
    ! n-hexadecane
    cp = 89.101_WP + 2.7062_WP*temp - 6.1478E-3_WP*temp**2 + 5.752e-6_WP*temp**3 !(double checked)
  end if

  cp = cp/spec_molarmasses(iSpec)!J/kg-K

  return
end subroutine dropspecies_computeheatcapacity

subroutine dropspecies_computeconductivity(iSpec,temp,lambda)
  use dropspecies
  implicit none

  integer, intent(in) :: iSpec
  real(WP), intent(in) :: temp
  real(WP), intent(out) :: lambda

  if (iSpec.eq.1) then
    ! n-ptane
    lambda = 10.0_WP**(-1.8482_WP + 1.1843_WP*(1.0_WP-temp/540.26_WP)**(2.0_WP/7.0_WP)) !W/mK (double checked)
  else if (iSpec.eq.2) then
    ! n-decane
    lambda = 10.0_WP**(-1.7768_WP + 1.0839_WP*(1.0_WP-temp/618.45_WP)**(2.0_WP/7.0_WP)) !W/mK (double checked)
  else if (iSpec.eq.3) then
    ! n-dodecane
    lambda = 10.0_WP**(-1.7989_WP + 1.1109_WP*(1.0_WP-temp/658.2_WP)**(2.0_WP/7.0_WP)) !W/mK (double checked)
  else if (iSpec.eq.4) then
    ! n-hexadecane
    lambda = 10.0_WP**(-1.8486_WP + 1.1616_WP*(1.0_WP-temp/720.6_WP)**(2.0_WP/7.0_WP)) !W/mK (double checked)
  end if

  return
end subroutine dropspecies_computeconductivity

subroutine dropspecies_computeviscosity(iSpec,temp,nu)
  use dropspecies
  implicit none

  integer, intent(in) :: iSpec
  real(WP), intent(in) :: temp
  real(WP), intent(out) :: nu

  if (iSpec.eq.1) then
    ! n-heptane
    nu = 10.0_WP**(-5.7782_WP + 8.0587E+2_WP/temp + 1.3355E-2_WP*temp - 1.4794E-5_WP*temp**2) !mPa-s (double checked)
  else if (iSpec.eq.2) then
    ! n-decane
    nu = 10.0_WP**(-6.0716_WP + 1.0177E+3_WP/temp + 1.2247E-2_WP*temp - 1.1892E-5_WP*temp**2) !mPa-s (double checked)
  else if (iSpec.eq.3) then
    ! n-dodecane
    nu = 10.0_WP**(-7.0687_WP + 1.2530E+3_WP/temp + 1.3735E-2_WP*temp - 1.2215E-5_WP*temp**2) !mPa-s (double checked)
  else if (iSpec.eq.4) then
    ! n-hexadecane
    nu = 10.0_WP**(-8.1894_WP + 1.5571E+3_WP/temp + 1.5270E-2_WP*temp - 1.2371E-5_WP*temp**2) !mPa-s (double checked)
  end if

  return
end subroutine dropspecies_computeviscosity

subroutine dropspecies_computedensity(iSpec,temp,rho)
  use dropspecies
  implicit none

  integer, intent(in) :: iSpec
  real(WP), intent(in) :: temp
  real(WP), intent(out) :: rho

  if (iSpec.eq.1) then
    ! n-ptane
    rho = 0.23237_WP*0.26020_WP**(-(1.0_WP-temp/540.26_WP)**0.27910_WP) !(double checked)
  else if (iSpec.eq.2) then
    ! n-decane
    rho = 0.23276_WP*0.25240_WP**(-(1.0_WP-temp/618.45_WP)**0.28570_WP) !(double checked)
  else if (iSpec.eq.3) then
    ! n-dodecane
    rho = 0.23403_WP*0.25183_WP**(-(1.0_WP-temp/658.2_WP)**0.28960_WP) !(double checked)
  else if (iSpec.eq.4) then
    ! n-hexadecane
    rho = 0.24348_WP*0.25442_WP**(-(1.0_WP-temp/720.6_WP)**0.32380_WP) !(double checked)
  end if

  rho = rho*1000.0_WP !kg/m3
  return
end subroutine dropspecies_computedensity