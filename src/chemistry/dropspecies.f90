module dropspecies
  use precision
  use constants
  implicit none

  contains
end module dropspecies

subroutine dropspecies_computeheatcapacity(iSpec,temp,cp)
  use dropspecies
  implicit none

  integer, intent(in) :: iSpec
  real(WP), intent(in) :: temp
  real(WP), intent(out) :: cp


  ! n-heptane
  cp = 101.121_WP + 9.7739e-1_WP*temp - 3.0712e-3_WP*temp**2 + 4.1844e-6_WP*temp**3
  ! n-decane
  cp = 79.741_WP + 1.6926_WP*temp - 4.5287E-3_WP*temp**2 + 4.9769e-6_WP*temp**3
  ! n-dodecane
  cp = 84.485_WP + 2.0358_WP*temp - 5.0981E-3_WP*temp**2 + 5.2186e-6_WP*temp**3
  ! n-hexadecane
  cp = 89.101_WP + 2.7062_WP*temp - 6.1478E-3_WP*temp**2 + 5.752e-6_WP*temp**3

  cp = cp/0.10021_WP !J/kg-K

  return
end subroutine dropspecies_computeheatcapacity

subroutine dropspecies_computeconductivity(iSpec,temp,lambda)
  use dropspecies
  implicit none

  integer, intent(in) :: iSpec
  real(WP), intent(in) :: temp
  real(WP), intent(out) :: lambda

  ! n-ptane
  lambda = 10.0_WP**(-1.8482_WP + 1.1843_WP*(1.0_WP-temp/540.26_WP)**(2.0_WP/7.0_WP)) !W/mK
  ! n-decane
  lambda = 10.0_WP**(-1.7768_WP + 1.0839_WP*(1.0_WP-temp/618.45_WP)**(2.0_WP/7.0_WP)) !W/mK
  ! n-dodecane
  lambda = 10.0_WP**(-1.7989_WP + 1.1109_WP*(1.0_WP-temp/658.2_WP)**(2.0_WP/7.0_WP)) !W/mK
  ! n-hexadecane
  lambda = 10.0_WP**(-1.8486_WP + 1.1616_WP*(1.0_WP-temp/720.6_WP)**(2.0_WP/7.0_WP)) !W/mK

  return
end subroutine dropspecies_computeconductivity

subroutine dropspecies_computedensity(iSpec,temp,rho)
  use dropspecies
  implicit none

  integer, intent(in) :: iSpec
  real(WP), intent(in) :: temp
  real(WP), intent(out) :: rho

  ! n-ptane
  rho = 0.23237_WP*0.26020_WP**(-(1.0_WP-temp/540.26_WP)**0.27910_WP)
  ! n-decane
  rho = 0.23276_WP*0.25240_WP**(-(1.0_WP-temp/618.45_WP)**0.28570_WP)
  ! n-dodecane
  rho = 0.23403_WP*0.25183_WP**(-(1.0_WP-temp/658.2_WP)**0.28960_WP)
  ! n-hexadecane
  rho = 0.24348_WP*0.25442_WP**(-(1.0_WP-temp/720.6_WP)**0.32380_WP)

  rho = rho*1000.0_WP !kg/m3
  return
end subroutine dropspecies_computedensity