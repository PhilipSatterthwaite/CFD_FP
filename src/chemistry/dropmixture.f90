module dropmixture
  use precision
  use constants
  use dropspecies
  implicit none

  contains
end module dropmixture

subroutine dropmixture_computemolarmass(massfracs, W_mix)
  use dropmixture
  implicit none

  real(WP), dimension(nvap_specs), intent(in) :: massfracs
  real(WP), intent(out) :: W_mix

  integer :: s
  W_mix = 0.0_WP
  do s = 1, nvap_specs
      W_mix = W_mix + massfracs(s) / spec_molarmasses(s)
  end do
  W_mix = 1.0_WP / W_mix
 
  return
end subroutine dropmixture_computemolarmass

subroutine dropmixture_computeheatcapacity(massfracs,temp,cp)
  use dropmixture
  implicit none

  real(WP), dimension(nvap_specs), intent(in) :: massfracs
  real(WP), intent(in) :: temp
  real(WP), intent(out) :: cp

  integer :: s
  real(WP) :: spec_cp

  cp = 0.0_WP
  do s = 1,nvap_specs
    call dropspecies_computeheatcapacity(s, temp, spec_cp)
    cp = cp + massfracs(s)*spec_cp
  end do
  return
end subroutine dropmixture_computeheatcapacity

subroutine dropmixture_computeconductivity(massfracs,temp,lambda)
  use dropmixture
  implicit none

  real(WP), dimension(nvap_specs), intent(in) :: massfracs
  real(WP), intent(in) :: temp
  real(WP), intent(out) :: lambda

  integer :: s
  real(WP) :: spec_lambda

  lambda = 0.0_WP
  do s = 1,nvap_specs
    call dropspecies_computeconductivity(s, temp, spec_lambda)
    lambda = lambda + massfracs(s)*spec_lambda
  end do
  return
end subroutine dropmixture_computeconductivity

subroutine dropmixture_computedensity(massfracs,temp,density)
  use dropmixture
  implicit none

  real(WP), dimension(nvap_specs), intent(in) :: massfracs
  real(WP), intent(in) :: temp
  real(WP), intent(out) :: density

  integer :: s
  real(WP) :: spec_density

  density = 0.0_WP
  do s = 1,nvap_specs
    call dropspecies_computedensity(s, temp, spec_density)
    density = density + massfracs(s)/spec_density
  end do

  density = 1.0_WP/density

  return
end subroutine dropmixture_computedensity