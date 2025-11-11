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
    !density = density + massfracs(s)*spec_density
  end do

  density = 1.0_WP/density

  return
end subroutine dropmixture_computedensity


subroutine dropmixture_computedifffluxes(massfracs, X_grad, temp, jmass_flux)
  use dropmixture
  implicit none

  real(WP), dimension(nvap_specs), intent(in) :: massfracs
  real(WP), dimension(nvap_specs), intent(in) :: X_grad
  real(WP), intent(in) :: temp
  real(WP), dimension(nvap_specs), intent(out) :: jmass_flux
  real(WP), dimension(nvap_specs) :: jmass_flux_u
  real(WP), dimension(nvap_specs) :: J_flux

  real(WP), dimension(nvap_specs) :: molfracs
  integer :: s, i, j, n
  real(WP) :: W_mix, dens_mix
  real(WP), dimension(nvap_specs-1,nvap_specs-1) :: diff_matrix, Binv, lambda, gammas
  real(WP) :: lambda_ij,  lambda_ji, lambda_in, lambda_ni
  real(WP), dimension(nvap_specs-1) :: lambda_ins
  real(WP) :: Vi, Vj
  real(WP) :: visci, viscj
  real(WP) :: densi, densj
  real(WP) :: densn, Vn, viscn
  real(WP), dimension(nvap_specs-1) :: molfracs_short, massfracs_short, molmasses_short, J_flux_short
  real(WP) :: c_tot, dens_tot

  real(WP), dimension(nvap_specs) :: molfracs_adj
  real(WP), dimension(nvap_specs) :: gamma_vals, gamma_plus
  real(WP) :: gamma_grad
  real(WP) :: h
  real(WP) :: B_ij

  call dropmixture_computemolarmass(massfracs(:),W_mix)
  call dropmixture_computedensity(massfracs(:),temp, dens_tot)
  c_tot = dens_tot * sum(massfracs(:)/spec_molarmasses(:))

  do s = 1,nvap_specs
      molfracs(s) = massfracs(s)*W_mix/spec_molarmasses(s)
  end do

  ! REMOVE LARGEST VALUE
  n = nvap_specs
  massfracs_short = massfracs(1:nvap_specs-1)
  molfracs_short = molfracs(1:nvap_specs-1)
  molmasses_short = spec_molarmasses(1:nvap_specs-1)


  call dropspecies_computedensity(n, temp, densn)
  !densn = dens_tot*massfracs(n)
  call dropspecies_computeviscosity(n, temp, viscn)
  Vn = spec_molarmasses(n)/densn*1.0e6_WP ! cm3/mol

  !c_tot = densn/spec_molarmasses(n)
  !dens_tot = densn
  do i = 1,nvap_specs-1
    call dropspecies_computedensity(i, temp, densi)
    !densi = dens_tot*massfracs_short(i)
    call dropspecies_computeviscosity(i, temp, visci)

    Vi = molmasses_short(i)/densi*1.0e6_WP ! cm3/mol
    !c_tot = c_tot + densi/molmasses_short(i)
    !dens_tot = dens_tot + densi
    do j = 1,nvap_specs-1
       call dropspecies_computedensity(j, temp, densj)
       !densj = dens_tot*massfracs_short(j)
       call dropspecies_computeviscosity(j, temp, viscj)
       Vj = molmasses_short(j)/densj*1.0e6_WP ! cm3/mol
      
       lambda_ij = 9.89E-8_WP*temp*viscj**(-0.907_WP)*Vi**(-0.45_WP)*Vj**(0.265_WP)*1.0e-4_WP !m2/s
       lambda_ji = 9.89E-8_WP*temp*visci**(-0.907_WP)*Vj**(-0.45_WP)*Vi**(0.265_WP)*1.0e-4_WP !m2/s
       lambda(i,j) = lambda_ij**((1.0_WP + molfracs_short(j) - molfracs_short(i))/2.0_WP) &
          * lambda_ji**((1.0_WP + molfracs_short(i) - molfracs_short(j))/2.0_WP)
       !lambda(i,j) = lambda(i,j)
    end do

    lambda_in = 9.89E-8_WP*temp*viscn**(-0.907_WP)*Vi**(-0.45_WP)*Vn**(0.265_WP)*1.0e-4_WP !m2/s
    lambda_ni = 9.89E-8_WP*temp*visci**(-0.907_WP)*Vn**(-0.45_WP)*Vi**(0.265_WP)*1.0e-4_WP !m2/s
    lambda_ins(i) = lambda_in**((1.0_WP + molfracs(n) - molfracs_short(i))/2.0_WP) &
      * lambda_ni**((1.0_WP + molfracs_short(i) - molfracs(n))/2.0_WP)
    !lambda_ins(i) = lambda_ins(i)
  end do

  do i = 1,nvap_specs-1
    call mixture_computeactivitycoeffs(molfracs,temp,gamma_vals)
    do j = 1,nvap_specs-1
      molfracs_adj = molfracs
      h = molfracs(j)*1.0e-6_WP + 1.0e-12_WP
      molfracs_adj(j) = molfracs(j) + h
      molfracs_adj(n) = molfracs(n) - h
      call mixture_computeactivitycoeffs(molfracs_adj,temp,gamma_plus) !TODO check this is right (think it is now)

      gamma_grad = molfracs_short(i)*(gamma_plus(i)-gamma_vals(i))/h
      if (molfracs_short(i).le.0.0_WP) then
         gamma_grad = 0.0_WP
      end if
      if (i.eq.j) then
         diff_matrix(i,j) = molfracs_short(i)/lambda_ins(i) + sum(molfracs_short(:)/lambda(i,:)) &
            + molfracs(n)/lambda_ins(i) - molfracs_short(i)/lambda(i,i)
         gammas(i,j) = 1.0_WP + gamma_grad
      else
         diff_matrix(i,j) = - molfracs_short(i)*(1.0_WP/lambda(i,j) - 1.0_WP/lambda_ins(i))
         gammas(i,j) = 0.0_WP + gamma_grad
      end if
    end do
  end do
  !print *, gammas 
  
  call invert_matrix(diff_matrix, Binv, nvap_specs-1)


  !call dropmixture_computemolarmass(massfracs(:),W_mix)
  !call dropmixture_computedensity(massfracs, temp, dens_mix)
  !c_tot = dens_mix/W_mix  

  !print *, gammas
  J_flux_short = -c_tot*matmul(Binv,matmul(gammas, X_grad(1:nvap_specs-1)))
  !J_flux_short = -c_tot*matmul(Binv, matmul(gammas, X_grad(1:nvap_specs-1)))
 
  if (J_flux_short(1).ne.J_flux_short(1)) stop

  J_flux(1:nvap_specs-1) = J_flux_short
  !J_flux_short = J_flux_short*molmasses_short
  J_flux(n) = -sum(J_flux_short)
  !print *, "1", J_flux*spec_molarmasses
  !print *, sum(J_flux)

  ! Convert from molar fluxes to mass fluxes
  !print *, J_flux
  jmass_flux_u(:) = dens_tot*massfracs(:)*J_flux(:)/(c_tot*molfracs(:))
  jmass_flux = 0.0_WP
  do i = 1,nvap_specs-1
     do j = 1,nvap_specs-1
        if (i.eq.j) then
          B_ij = 1.0_WP - massfracs_short(i)*(1.0_WP - (massfracs(n)*molfracs_short(j))/(molfracs(n)*massfracs_short(j)))
        else
          B_ij = 0.0_WP - massfracs_short(i)*(1.0_WP - (massfracs(n)*molfracs_short(j))/(molfracs(n)*massfracs_short(j)))
        end if
        jmass_flux(i) = jmass_flux(i) + B_ij*jmass_flux_u(j)
     end do
  end do
  jmass_flux(n) = -sum(jmass_flux(1:nvap_specs-1))
  !print *, "JJ", jmass_flux
  !jmass_flux = jmass_flux*1.0e3_WP
  !print *, "2", jmass_flux
  !print *, jmass_flux, J_flux, jmass_flux_u, sum(jmass_flux)
  
  !J_flux = J_flux * 1.0e3_WP
  !print *, sum(J_flux)

  return
end subroutine dropmixture_computedifffluxes

subroutine invert_matrix(A, Ainv, n)
    use precision
    implicit none
    integer, intent(in) :: n
    real(WP), intent(in) :: A(n,n)
    real(WP), intent(out) :: Ainv(n,n)
    
    integer :: info, lwork
    integer, allocatable :: ipiv(:)
    real(WP), allocatable :: work(:)
    
    ! Copy A to Ainv (DGETRF and DGETRI work in-place)
    Ainv = A
    
    allocate(ipiv(n))
    
    ! LU factorization
    call DGETRF(n, n, Ainv, n, ipiv, info)
    if (info /= 0) then
        print *, "Error in LU factorization, info = ", info
        return
    end if
    
    ! Query optimal work array size
    lwork = -1
    allocate(work(1))
    call DGETRI(n, Ainv, n, ipiv, work, lwork, info)
    lwork = int(work(1))
    deallocate(work)
    
    ! Compute inverse
    allocate(work(lwork))
    call DGETRI(n, Ainv, n, ipiv, work, lwork, info)
    if (info /= 0) then
        print *, "Error in matrix inversion, info = ", info
    end if
    
    deallocate(ipiv, work)
end subroutine invert_matrix