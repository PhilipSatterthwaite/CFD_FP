module axisym
    use precision
    implicit none
    ! Global arrays
    real(DP), dimension(:,:), pointer :: rvel
    real(DP), dimension(:,:), pointer :: zvel
    real(DP), dimension(:,:), pointer :: pressure
    real(DP), dimension(:,:), pointer :: dens
    real(DP), dimension(:,:), pointer :: temp
    real(DP), dimension(:), pointer :: rad_vec ! TODO: add radial geometric terms into governing equations
    real(DP), dimension(:,:), pointer :: Hx_array
    real(DP), dimension(:,:), pointer :: Hy_array
    real(DP), dimension(:,:), pointer :: fluid_frac
    real(DP), dimension(:,:), pointer :: indic_func
    real(DP), dimension(:,:), pointer :: curv 
    real(DP), dimension(:,:), pointer :: div_vel
    real(DP), dimension(:,:), pointer :: conservation_vecs

    ! Cylinder parameters
    real(DP) :: cyl_radius = 0.0_DP
    real(DP) :: cyl_center_r, cyl_center_z

    ! Initial/Boundary conditions
    real(DP), parameter :: pressure_init = 0.0_DP
    real(DP), parameter :: pressure_amb = 0.0_DP
    real(DP), parameter :: temp_init = 300.0_DP
    real(DP) :: inlet_vel
    real(DP), parameter :: inlet_temp = 300.0_DP

    ! Discretization parameters
    real(DP) :: delz, delr, delt
    real(DP) :: time
    integer :: NR, NZ
    real(DP) :: len_R, len_Z

    ! Physical parameters
    real(DP), parameter :: mu = 1.0e-5_DP
    real(DP), parameter :: lambda = 1.0_DP
    real(DP), parameter :: Cp = 1000.0_DP
    real(DP), parameter :: sigma = 0.05_DP
    real(DP), parameter :: dens_gas = 1.0_DP
    real(DP), parameter :: dens_liquid = 1.0_DP 
    real(DP), parameter :: R = 287.0_DP

    real(DP) :: max_vel

    contains

    subroutine axisym_initialize(NR_in, NZ_in, len_R_in, len_Z_in, cyl_rad_in, vel_in)
        use precision
        implicit none
        integer, intent(in) :: NR_in
        integer, intent(in) :: NZ_in
        real(DP), intent(in) :: len_R_in
        real(DP), intent(in) :: len_Z_in
        real(DP), intent(in), optional :: cyl_rad_in
        real(DP), intent(in), optional :: vel_in

        integer :: p

        NR = NR_in
        NZ = NZ_in
        len_R = len_R_in
        len_Z = len_Z_in
        inlet_vel = vel_in

        ! Allocate and initialize variables
        allocate(pressure(0:NR+1,0:NZ+1))
        pressure(:,:) = pressure_init
        allocate(temp(0:NR+1,0:NZ+1))
        temp(:,:) = temp_init
        allocate(rvel(0:NR,0:NZ+1))
        rvel(:,:) = 0.0_DP
        allocate(zvel(0:NR+1,0:NZ))
        zvel(:,:) = 0.0_DP 
        allocate(dens(0:NR+1,0:NZ+1))
        dens(:,:) = pressure_init/(R*temp_init)

        allocate(rad_vec(0:NR+1))

        allocate(Hx_array(0:NR,0:NZ+1))
        Hx_array(:,:) = 0.0_DP
        allocate(Hy_array(0:NR+1,0:NZ))
        Hy_array(:,:) = 0.0_DP
        allocate(indic_func(0:NR+1,0:NZ+1))
        indic_func(:,:) = 1.0_DP
        allocate(fluid_frac(0:NR+1,0:NZ+1))
        fluid_frac(:,:) = 1.0_DP 
        allocate(curv(0:NR+1,0:NZ+1))
        curv(:,:) = 0.0_DP
        allocate(div_vel(NR,NZ))
        div_vel(:,:) = 0.0_DP

        ! Discretizations
        delr = len_R/real(NR, DP)
        delz = len_Z/real(NZ, DP)
        do p = 0, NR+1
            rad_vec(p) = real(p) * delr
        end do

        ! Setup cylinder if radius provided
        if (cyl_rad_in .gt. 0.0_DP) then
            cyl_radius = cyl_rad_in
            cyl_center_r = delr /2.0_DP
            cyl_center_z = len_Z / 2.0_DP
            call compute_volume_fractions()
            print *, "Cylinder enabled: radius =", cyl_radius
            print *, "Cylinder center: (r,z) = (", cyl_center_r, ",", cyl_center_z, ")"
        end if

        time = 0.0_DP

    end subroutine axisym_initialize

    subroutine compute_volume_fractions()
        implicit none
        integer :: p, q, i, j, n_samples
        real(DP) :: r_cell, z_cell, r_sample, z_sample
        real(DP) :: dist, count_fluid
        real(DP) :: dr_sample, delz_sample

        n_samples = 5

        do q = 0, NZ+1
            do p = 0, NR+1
                count_fluid = 0.0_DP

                r_cell = rad_vec(p)
                z_cell = real(q) * delz

                dist = sqrt((r_cell - cyl_center_r)**2 + (z_cell - cyl_center_z)**2)

                ! Update indicator function
                if (dist .lt. cyl_radius) then
                    indic_func(p,q) = 0.0_DP
                   !zvel(p,q) = inlet_vel*0.8_DP
                else if (dist .gt. cyl_radius) then
                    indic_func(p,q) = 1.0_DP
                end if

                ! If cell center is far from boundary
                if (dist .lt. cyl_radius - sqrt(0.5_DP*delr**2 + 0.5_DP*delz**2)) then
                    fluid_frac(p,q) = 0.0_DP
                    cycle
                else if (dist .gt. cyl_radius + sqrt(0.5_DP*delr**2 + 0.5_DP*delz**2)) then
                    fluid_frac(p,q) = 1.0_DP
                    cycle
                end if

                ! If cell is near boundary
                dr_sample = delr / real(n_samples)
                delz_sample = delz / real(n_samples)

                do j = 0, n_samples-1
                    do i = 0, n_samples-1
                        r_sample = r_cell - 0.5_DP*delr + (real(i) + 0.5_DP)*dr_sample
                        z_sample = z_cell - 0.5_DP*delz + (real(j) + 0.5_DP)*delz_sample

                        dist = sqrt((r_sample - cyl_center_r)**2 + (z_sample - cyl_center_z)**2)

                        if (dist .gt. cyl_radius) then
                            count_fluid = count_fluid + 1.0_DP
                        end if
                    end do
                end do

                fluid_frac(p,q) = count_fluid / real(n_samples**2)
            end do
        end do

        call axisym_updateparams()

    end subroutine compute_volume_fractions

    subroutine axisym_updateparams()
        implicit none
        integer :: p,q

        ! Update density field
        do q = 0,NZ+1
            do p = 0,NR+1
                dens(p,q) = fluid_frac(p,q)*dens_liquid + (1.0_DP - fluid_frac(p,q))*dens_gas
            end do
        end do

        ! TODO: add temperature dependence of density, viscosity, thermal conductivity, heat capacity
        ! TODO: add composition averaging of physical parameters
    end subroutine axisym_updateparams

    subroutine reconstruct_indicator_function()
        implicit none
        integer :: p, q, iter
        integer, parameter :: max_iter = 50
        real(DP), parameter :: bisect_tol = 1.0e-6_DP
        real(DP) :: target_vof, d_min, d_max, d_mid, vof_mid

        real(DP), dimension(NR,NZ) :: x_grad, y_grad, x_norm, y_norm, mag_norm
        real(DP), dimension(NR,NZ) :: int_dist
        
        do q = 1, NZ
            do p = 1, NR
                x_grad(p,q) = (fluid_frac(p+1,q) - fluid_frac(p-1,q)) / (2.0_DP*delr)
                y_grad(p,q) = (fluid_frac(p,q+1) - fluid_frac(p,q-1)) / (2.0_DP*delz)
                mag_norm(p,q) = sqrt(x_grad(p,q)**2 + y_grad(p,q)**2)
                if (mag_norm(p,q) .gt. 0.0_DP) then
                    x_norm(p,q) = x_grad(p,q) / mag_norm(p,q)
                    y_norm(p,q) = y_grad(p,q) / mag_norm(p,q)
                else
                    x_norm(p,q) = 0.0_DP
                    y_norm(p,q) = 0.0_DP
                end if
            end do
        end do

        ! Compute Curvature
        do q = 2,NZ
            do p = 2,NR
                if (mag_norm(p,q) .gt. 1.0e-10_DP) then
                    curv(p,q) = ( (x_norm(p+1,q) - x_norm(p-1,q)) / (2.0_DP*delr) + &
                                (y_norm(p,q+1) - y_norm(p,q-1)) / (2.0_DP*delz) )
                else
                    curv(p,q) = 0.0_DP
                end if
            end do
        end do

        ! Use bisection to find interface distance that matches volume fraction
        do q = 1, NZ
            do p = 1, NR
                target_vof = fluid_frac(p,q)
                if (target_vof .gt. 1.0e-6_DP .and. target_vof .lt. (1.0_DP - 1.0e-6_DP)) then
                    if (mag_norm(p,q) .gt. 1.0e-10_DP) then
                        d_min = -sqrt(delr**2 + delz**2)
                        d_max = sqrt(delr**2 + delz**2)

                        ! Bisection
                        do iter = 1, max_iter
                            d_mid = 0.5_DP * (d_min + d_max)
                            call compute_vof_from_distance(d_mid, x_norm(p,q), y_norm(p,q), vof_mid)
                            if (abs(vof_mid - target_vof) .lt. bisect_tol) then
                                exit
                            end if
                            if (vof_mid .lt. target_vof) then
                                d_min = d_mid
                            else
                                d_max = d_mid
                            end if
                        end do
                        int_dist(p,q) = d_mid
                    end if
                end if
            end do
        end do

    end subroutine reconstruct_indicator_function

    subroutine compute_vof_from_distance(d, nx, ny, vof)
        implicit none
        real(DP), intent(in) :: d, nx, ny
        real(DP), intent(out) :: vof
        real(DP) :: area

        ! Compute area
        !TODO: Figure out complex geometry stuff to compute area


        vof = area / (delr * delz)

    end subroutine compute_vof_from_distance

    subroutine axisym_run(delt_in, t_end)
        use precision
        implicit none
        real(DP), intent(in) :: delt_in
        real(DP), intent(in) :: t_end

        integer :: NT, time_int
        integer :: p,q

        real(DP) :: CFL
        delt = delt_in

        max_vel = max(maxval(abs(rvel)),maxval(abs(zvel)), inlet_vel)

        if (delt_in.lt.0.0_DP) then
            delt = 0.05_DP*delr/(max_vel)
        end if
        CFL = (max_vel)/delr*delt
        print *, "CFL", CFL
        print *, "Diffusive Convergence", mu/minval(dens)*delt/delr**2
        print *, "capillary convergence", sqrt(dens(1,1)*delr**3/sigma)
        if (CFL.ge.1.0_DP) then
            print *, "Advective CFL too large"
            stop
        end if
        if (mu/minval(dens)*delt/delr**2.gt.0.5_DP) then
            print *, "Diffusive CFL too large"
            stop
        end if
        if (sqrt(dens(1,1)*delr**3/sigma).gt.0.5_DP) then
            print *, "Capillary time step too large"
        end if

        NT = int(t_end/delt,8)
        allocate(conservation_vecs(3,NT))        

        do time_int = 1, NT-1

            print *, "time: ", time, CFL


            call axisym_updatebcs()
            do q = 1,NZ
                do p = 1,NR
                    if (p.ne.NR .and. q.ne.NZ) then
                        div_vel(p,q) =  (rvel(p,q)-rvel(p-1,q))/delr + (zvel(p,q)-zvel(p,q-1))/delz
                    else
                        div_vel(p,q) = 0.0_DP
                    end if
                    
                end do
            end do
            conservation_vecs(1,time_int) = sum(dens(1:NR,1:NZ))
            conservation_vecs(2,time_int) = sum(zvel(1:NR,1:NZ-1))
            conservation_vecs(3,time_int) = sum(zvel(1:NR,1:NZ-1)**2)
 
            print *, "Maximum divergence", maxval(abs(div_vel))

            call reconstruct_indicator_function()
            call axisym_solvepoisson()

            call axisym_updatevecs()


            time = time + delt

        end do

        return
        contains 

        subroutine axisym_updatebcs()
            implicit none

            ! TODO: add temperature, species boundary conditions

            ! Axial outflow (Z=NZ+1)
            rvel(1:NR-1, NZ+1) = rvel(1:NR-1, NZ)
            zvel(1:NR, NZ) = zvel(1:NR, NZ-1)
            pressure(1:NR, NZ+1) = pressure(1:NR,NZ)
            fluid_frac(1:NR,NZ+1) = fluid_frac(1:NR,NZ)
            ! Radial far field (R=NR+1)
            rvel(NR,1:NZ+1) = 0.0_DP
            zvel(NR+1,1:NZ) = zvel(NR,1:NZ)
            pressure(NR+1, 1:NZ+1) = pressure(NR, 1:NZ+1)
            fluid_frac(NR+1, 1:NZ+1) = fluid_frac(NR, 1:NZ+1)
            ! Symmetry axis (R=0)
            rvel(0, 1:NZ+1) = 0.0_DP
            zvel(0, 1:NZ) = zvel(1, 1:NZ)
            pressure(0, 1:NZ+1) = pressure(1, 1:NZ+1)
            fluid_frac(0, 1:NZ+1) = fluid_frac(1, 1:NZ+1)
            ! Flow inlet (Z=0)
            rvel(:, 0) = rvel(:,1)
            zvel(:, 0) = inlet_vel
            pressure(:, 0) = pressure(:,1)
            fluid_frac(:,0) = 2.0_DP*1.0_DP - fluid_frac(:,1)

            ! Corner values
            rvel(0, 0) = 0.0_DP
            zvel(0, 0) = inlet_vel

            rvel(0, NZ+1) = 0.0_DP

            rvel(NR, 0) = 0.0_DP
            zvel(NR+1, 0) = inlet_vel 

            rvel(NR, NZ+1) = 0.0_DP

            ! H array values at the boundaries
            do p = 1,NR
                q = 0
                ! Flow inlet (Z=0)
                ! X Momentum
                if (p.ne.NR) then
                    Hx_array(p,q) = & !- (0.5_DP*(dens(p,q)+dens(p+1,q)))*rvel(p,q)*(rvel(p+1,q) - rvel(p-1,q)) / (2.0_DP*delr) &
                                    - (0.5_DP*(dens(p,q)+dens(p+1,q)))*zvel(p,q)*(rvel(p,q+1) - rvel(p,q)) / (delz)
                    Hx_array(p,q) = Hx_array(p,q) - mu*(rvel(p+1,1) - 2.0_DP*rvel(p,1) + rvel(p-1,1))/delr**2
                    Hx_array(p,q) = Hx_array(p,q) + mu*(rvel(p,q+2) - 2.0_DP*rvel(p,q+1) + rvel(p,q))/delz**2
                    Hx_array(p,q) = Hx_array(p,q) / (0.5_DP*(dens(p,q)+dens(p+1,q)))
                end if
                ! Y Momentum
                Hy_array(p,q) = & !- (0.5_DP*(dens(p,q)+dens(p,q+1)))*rvel(p,q)*(zvel(p+1,q) - zvel(p-1,q)) / (2.0_DP*delr) &
                                - (0.5_DP*(dens(p,q)+dens(p,q+1)))*zvel(p,q)*(zvel(p,q+1) - zvel(p,q)) / (delz)
                !Hy_array(p,q) = Hy_array(p,q) + mu*(zvel(p+1,q) - 2.0_DP*zvel(p,q) + zvel(p-1,q))/delr**2
                Hy_array(p,q) = Hy_array(p,q) + mu*(zvel(p,q+2) - 2.0_DP*zvel(p,q+1) + zvel(p,q))/delz**2
                Hy_array(p,q) = Hy_array(p,q) / (0.5_DP*(dens(p,q)+dens(p,q+1)))
            end do

            !Radial Wall
            Hy_array(NR+1, 1:NZ) = Hy_array(NR,1:NZ)
            Hx_array(NR,1:NZ+1) = 0.0_DP

            ! Outflow
            Hx_array(1:NR, NZ+1) = Hx_array(1:NR, NZ)
            Hy_array(1:NR, NZ) = Hy_array(1:NR, NZ-1)

            ! Symmetry
            Hx_array(0, 1:NZ+1) = 0.0_DP !Hx_array(1, 1:NZ+1)
            Hy_array(0, 1:NZ) = Hy_array(1, 1:NZ)

        end subroutine axisym_updatebcs

        subroutine axisym_solvepoisson()
            implicit none

            integer :: p,q

            real(DP), dimension(0:NR+1,0:NZ+1) :: prev_press
            
            real(DP) :: error, error_tol

            real(DP) :: A_sum
            real(DP) :: A_factor

            !$OMP PARALLEL DO PRIVATE(p,q)
            do q = 1,NZ
                do p = 1,NR
                    if (p.ne.NR) then
                        ! X Momentum
                        Hx_array(p,q) = - (0.5_DP*(dens(p,q)+dens(p+1,q)))*rvel(p,q)*(rvel(p+1,q) - rvel(p-1,q)) / (2.0_DP*delr) &
                                        - (0.5_DP*(dens(p,q)+dens(p+1,q)))*zvel(p,q)*(rvel(p,q+1) - rvel(p,q-1)) / (2.0_DP*delz)
                        Hx_array(p,q) = Hx_array(p,q) + mu*(rvel(p+1,q) - 2.0_DP*rvel(p,q) + rvel(p-1,q))/delr**2
                        Hx_array(p,q) = Hx_array(p,q) + mu*(rvel(p,q+1) - 2.0_DP*rvel(p,q) + rvel(p,q-1))/delz**2
                        
                        ! Surface tension
                        !Hx_array(p,q) = Hx_array(p,q) - (sigma) * (curv(p,q)+curv(p+1,q)/2.0_DP) * &
                        !    (fluid_frac(p+1,q) - fluid_frac(p,q)) / (delr)
                        
                        Hx_array(p,q) = Hx_array(p,q) / (0.5_DP*(dens(p,q)+dens(p+1,q)))
                        
                    end if
                    if (q.ne.NZ) then
                        ! Y Momentum
                        Hy_array(p,q) = - (0.5_DP*(dens(p,q)+dens(p,q+1)))*rvel(p,q)*(zvel(p+1,q) - zvel(p-1,q)) / (2.0_DP*delr) &
                                        - (0.5_DP*(dens(p,q)+dens(p,q+1)))*zvel(p,q)*(zvel(p,q+1) - zvel(p,q-1)) / (2.0_DP*delz)
                        Hy_array(p,q) = Hy_array(p,q) + mu*(zvel(p+1,q) - 2.0_DP*zvel(p,q) + zvel(p-1,q))/delr**2
                        Hy_array(p,q) = Hy_array(p,q) + mu*(zvel(p,q+1) - 2.0_DP*zvel(p,q) + zvel(p,q-1))/delz**2
                        
                        ! Surface tension
                        !Hy_array(p,q) = Hy_array(p,q) - (sigma) * (curv(p,q)+curv(p,q+1)/2.0_DP) * &
                        !    (fluid_frac(p,q+1) - fluid_frac(p,q)) / (delz)

                        Hy_array(p,q) = Hy_array(p,q) / (0.5_DP*(dens(p,q)+dens(p,q+1)))
                    end if

                end do
            end do
            !$OMP END PARALLEL DO

            error_tol = 5.0e-4_DP
            error = 1.0_DP

            ! Jacobi iteration
            do while (error.ge.error_tol)
                prev_press = pressure
                do q = 1,NZ
                    do p = 1,NR
                        A_sum = - prev_press(p+1,q)/(delr**2)/(0.5_DP*(dens(p,q)+dens(p+1,q))) &
                                - prev_press(p-1,q)/(delr**2)/(0.5_DP*(dens(p,q)+dens(p-1,q))) &
                                - prev_press(p,q+1)/(delz**2)/(0.5_DP*(dens(p,q)+dens(p,q+1))) &
                                - prev_press(p,q-1)/(delz**2)/(0.5_DP*(dens(p,q)+dens(p,q-1)))

                        A_factor = 1.0_DP/(delr**2)/(0.5_DP*(dens(p,q)+dens(p+1,q))) &
                                + 1.0_DP/(delr**2)/(0.5_DP*(dens(p,q)+dens(p-1,q))) &
                                + 1.0_DP/(delz**2)/(0.5_DP*(dens(p,q)+dens(p,q+1))) &
                                + 1.0_DP/(delz**2)/(0.5_DP*(dens(p,q)+dens(p,q-1)))

                        pressure(p,q) = 1.0_DP/A_factor*( &
                            - A_sum &
                            - (Hx_array(p,q) - Hx_array(p-1,q))/(delr) &
                            - (Hy_array(p,q) - Hy_array(p,q-1))/(delz))
                    end do
                end do
                 error = sqrt(sum((pressure - prev_press)**2)) &
                    / (sqrt(sum(prev_press**2)) + 1.0e-10_DP)
            end do
        end subroutine axisym_solvepoisson

        subroutine axisym_updatevecs()
            implicit none

            integer :: p,q
             
            real(DP), dimension(NR,NZ) :: rhs_dens, rhs_rmomentum, rhs_zmomentum, rhs_energy, rhs_fluidfrac

            real(DP), dimension(NR,NZ) :: rvel_new
            real(DP), dimension(NR,NZ) :: zvel_new
            real(DP), dimension(NR,NZ) :: fluid_frac_new
            real(DP), dimension(0:NR+1,0:NZ+1) :: dens_new

            rhs_dens = 0.0_DP
            rhs_rmomentum = 0.0_DP
            rhs_zmomentum = 0.0_DP
            rhs_energy = 0.0_DP
            rhs_fluidfrac = 0.0_DP
            dens_new = dens

            !TODO: Add temperature & species transport equations

        
            !$OMP PARALLEL DO PRIVATE(p,q)
            do q = 1,NZ
                do p = 1,NR
                    ! X Momentum
                    rhs_rmomentum(p,q) = rhs_rmomentum(p,q) - &
                            (pressure(p+1,q) - pressure(p,q))/(delr)/(0.5_DP*(dens(p,q)+dens(p+1,q)))

                    rhs_rmomentum(p,q) = rhs_rmomentum(p,q) + Hx_array(p,q)
                    

                    ! Y Momentum
                    rhs_zmomentum(p,q) = rhs_zmomentum(p,q) - &
                            (pressure(p,q+1) - pressure(p,q))/(delz)/ (0.5_DP*(dens(p,q)+dens(p,q+1)))

                    rhs_zmomentum(p,q) = rhs_zmomentum(p,q) + Hy_array(p,q)

                    
                    ! Volume Fraction
                    rhs_fluidfrac(p,q) = - (rvel(p,q)*0.5_DP*(fluid_frac(p+1,q)+fluid_frac(p,q)) &
                                         - rvel(p-1,q)*0.5_DP*(fluid_frac(p-1,q)+fluid_frac(p,q)))/delr &
                                            - (zvel(p,q)*0.5_DP*(fluid_frac(p,q+1)+fluid_frac(p,q)) &
                                            - zvel(p,q-1)*0.5_DP*(fluid_frac(p,q-1)+fluid_frac(p,q)))/delz
                    !TODO implement surface integration of indicator function instead of this

                    ! Update variables
                    rvel_new(p,q) = rvel(p,q) + rhs_rmomentum(p,q)*delt
                    zvel_new(p,q) = zvel(p,q) + rhs_zmomentum(p,q)*delt
                    fluid_frac_new(p,q) = fluid_frac(p,q) + rhs_fluidfrac(p,q)*delt
                    
                    ! Limit range from 0 to 1
                    fluid_frac_new(p,q) = max(0.0_DP, min(1.0_DP, fluid_frac_new(p,q))) 
                    !TODO figure out why fluid fraction goes out of bounds otherwise

                    ! Handle edge cases due to staggered grid
                    if (p.eq.NR)then
                        rvel_new(p,q) = rvel(p,q)
                    end if
                    if (q.eq.NZ) then
                        zvel_new(p,q) = zvel(p,q)
                    end if
                end do
            end do
            !$OMP END PARALLEL DO

            call axisym_updateparams()

            ! Update global arrays
            rvel(1:NR-1,1:NZ) = rvel_new(1:NR-1,1:NZ)
            zvel(1:NR,1:NZ-1) = zvel_new(1:NR,1:NZ-1)
            fluid_frac(1:NR,1:NZ) = fluid_frac_new

        end subroutine axisym_updatevecs
    end subroutine axisym_run

subroutine axisym_finalize(output_file)
    use precision
    implicit none
    character(len=*), intent(in) :: output_file
    integer :: unit, ios
    character(len=200) :: cmd, dirpath
    integer :: i, j, p

    p = len_trim(output_file)
    do while (p .gt. 0 .and. output_file(p:p) /= '/')
        p = p - 1
    end do

    if (p .gt. 0) then
        dirpath = output_file(1:p-1)
        write(cmd,'("mkdir -p ",A)') trim(dirpath)
        call execute_command_line(cmd)
    end if

    unit = 99
    open(unit=unit, file=trim(output_file), status='replace', action='write', iostat=ios)
    if (ios /= 0) then
        print *, "Error: cannot open output file ", trim(output_file)
        return
    end if

    write(unit,*) "density:"
    do i = 0, NZ+1
        do j = 0, NR+1
            write(unit,'(ES15.7E3,1X)', advance='NO') dens(j,i)
        end do
        write(unit,*)
    end do

    write(unit,*) "rvel:"
    do i = 0, NZ+1
        do j = 0, NR
            write(unit,'(ES15.7E3,1X)', advance='NO') rvel(j,i)
        end do
        write(unit,*)
    end do

    write(unit,*) "zvel:"
    do i = 0, NZ
        do j = 0, NR+1
            write(unit,'(ES15.7E3,1X)', advance='NO') zvel(j,i)
        end do
        write(unit,*)
    end do

    write(unit,*) "pressure:"
    do i = 0, NZ+1
        do j = 0, NR+1
            write(unit,'(ES15.7E3,1X)', advance='NO') pressure(j,i)
        end do
        write(unit,*)
    end do

    write(unit,*) "divergence:"
    do i = 1, NZ
        do j = 1, NR
            write(unit,'(ES15.7E3,1X)', advance='NO') div_vel(j,i)
        end do
        write(unit,*)
    end do

    write(unit,*) "fluid_fraction:"
    do i = 0, NZ+1
        do j = 0, NR+1
            write(unit,'(ES15.7E3,1X)', advance='NO') fluid_frac(j,i)
        end do
        write(unit,*)
    end do

    write(unit,*) "conservation_mass:"
    do i = 1, size(conservation_vecs,2)
        write(unit,'(ES15.7E3,1X)', advance='NO') conservation_vecs(1,i)
    end do
    write(unit,*)

    write(unit,*) "conservation_rmomentum:"
    do i = 1, size(conservation_vecs,2)
        write(unit,'(ES15.7E3,1X)', advance='NO') conservation_vecs(2,i)
    end do
    write(unit,*)

    write(unit,*) "conservation_energy:"
    do i = 1, size(conservation_vecs,2)
        write(unit,'(ES15.7E3,1X)', advance='NO') conservation_vecs(3,i)
    end do
    write(unit,*)

    close(unit)

    ! Deallocate arrays
    deallocate(pressure)
    deallocate(temp)
    deallocate(rvel)
    deallocate(zvel)
    deallocate(fluid_frac)
    deallocate(dens)
    deallocate(rad_vec)
    deallocate(Hx_array)
    deallocate(Hy_array)
    deallocate(indic_func)
    deallocate(curv)
    deallocate(div_vel)
    deallocate(conservation_vecs)
end subroutine axisym_finalize

end module