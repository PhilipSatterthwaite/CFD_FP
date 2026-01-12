module axisym
    use precision
    implicit none
    real(DP), dimension(:,:), pointer :: rvel
    real(DP), dimension(:,:), pointer :: zvel
    real(DP), dimension(:,:), pointer :: pressure
    real(DP), dimension(:,:), pointer :: dens
    real(DP), dimension(:,:), pointer :: temp
    real(DP), dimension(:), pointer :: rad_vec
    real(DP), dimension(:,:), pointer :: Hx_array
    real(DP), dimension(:,:), pointer :: Hy_array
    real(DP), dimension(:,:), pointer :: fluid_frac  ! Volume fraction of fluid (0=solid, 1=fluid)
    real(DP), dimension(:,:), pointer :: indic_func  ! Volume fraction of fluid (0=solid, 1=fluid)
    real(DP), dimension(:,:), pointer :: curv  ! Volume fraction of fluid (0=solid, 1=fluid)

    ! Cylinder parameters
    real(DP) :: cyl_radius = 0.0_DP
    real(DP) :: cyl_center_r, cyl_center_z
    logical :: use_cylinder = .false.

    real(DP) :: wall_temp = 300.0_DP

    real(DP), parameter :: R = 287.0_DP

    real(DP), parameter :: pressure_init = 100000.0_DP
    real(DP), parameter :: pressure_amb = 100000.0_DP
    real(DP), parameter :: temp_init = 300.0_DP
    real(DP), parameter :: inlet_vel = 0.1_DP
    real(DP), parameter :: inlet_temp = 300.0_DP

    real(DP) :: delz, delr, delt
    real(DP) :: time

    integer :: NR, NZ
    real(DP) :: len_R, len_Z


    real(DP), parameter :: mu = 1.0e-5_DP
    real(DP), parameter :: lambda = 1.0_DP
    real(DP), parameter :: Cp = 1000.0_DP
    real(DP), parameter :: a_0 = sqrt(1.4_DP*R*temp_init)
    real(DP), parameter :: sigma = 0.0005_DP

    real(DP) :: max_vel
    

    contains

    subroutine axisym_initialize(NR_in, NZ_in, len_R_in, len_Z_in, cyl_rad_in)
        use precision
        implicit none
        integer, intent(in) :: NR_in
        integer, intent(in) :: NZ_in
        real(DP), intent(in) :: len_R_in
        real(DP), intent(in) :: len_Z_in
        real(DP), intent(in), optional :: cyl_rad_in

        integer :: p

        NR = NR_in
        NZ = NZ_in
        len_R = len_R_in
        len_Z = len_Z_in

        ! Allocate and initialize variables
        allocate(pressure(0:NR+1,0:NZ+1))
        pressure(:,:) = pressure_init
        allocate(temp(0:NR+1,0:NZ+1))
        temp(:,:) = temp_init
        allocate(rvel(0:NR+1,0:NZ+1))
        rvel(:,:) = 0.0_DP
        allocate(zvel(0:NR+1,0:NZ+1))
        zvel(:,:) = 0.0_DP
        allocate(dens(0:NR+1,0:NZ+1))
        dens(:,:) = pressure_init/(R*temp_init)

        allocate(rad_vec(0:NR+1))

        allocate(Hx_array(0:NR+1,0:NZ+1))
        Hx_array(:,:) = 0.0_DP
        allocate(Hy_array(0:NR+1,0:NZ+1))
        Hy_array(:,:) = 0.0_DP
        allocate(indic_func(0:NR+1,0:NZ+1))
        indic_func(:,:) = 1.0_DP
        allocate(fluid_frac(0:NR+1,0:NZ+1))
        fluid_frac(:,:) = 1.0_DP 
        allocate(curv(0:NR+1,0:NZ+1))
        curv(:,:) = 0.0_DP 

        ! Discretizations
        delr = len_R/real(NR, DP)
        delz = len_Z/real(NZ, DP)
        do p = 0, NR+1
            rad_vec(p) = real(p) * delr
        end do

        ! Setup cylinder if radius provided
        if (present(cyl_rad_in)) then
            if (cyl_rad_in > 0.0_DP) then
                use_cylinder = .true.
                cyl_radius = cyl_rad_in
                cyl_center_r = delr /2.0_DP
                cyl_center_z = len_Z / 2.0_DP
                call compute_volume_fractions()
                print *, "Cylinder enabled: radius =", cyl_radius
                print *, "Cylinder center: (r,z) = (", cyl_center_r, ",", cyl_center_z, ")"
            end if
        end if

        print *, delr, delz, len_R, len_Z
        time = 0.0_DP

    end subroutine axisym_initialize

    subroutine compute_volume_fractions()
        ! Compute volume fraction of fluid in each cell
        ! Uses Monte Carlo sampling for smooth interface
        implicit none
        integer :: p, q, i, j, n_samples
        real(DP) :: r_cell, z_cell, r_sample, z_sample
        real(DP) :: dist, count_fluid
        real(DP) :: dr_sample, dz_sample

        n_samples = 5  ! 5x5 subgrid sampling per cell

        do q = 0, NZ+1
            do p = 0, NR+1
                count_fluid = 0.0_DP

                ! Cell center coordinates
                r_cell = rad_vec(p)
                z_cell = real(q) * delz

                ! Check distance from cell center first for speed
                dist = sqrt((r_cell - cyl_center_r)**2 + (z_cell - cyl_center_z)**2)

                ! Update indicator function
                if (dist < cyl_radius) then
                    indic_func(p,q) = 0.0_DP
                else if (dist > cyl_radius) then
                    indic_func(p,q) = 1.0_DP
                end if

                ! If cell center is far from boundary, use fast classification
                if (dist < cyl_radius - 0.71_DP*sqrt(delr**2 + delz**2)) then
                    ! Completely inside cylinder (solid)
                    fluid_frac(p,q) = 0.0_DP
                    cycle
                else if (dist > cyl_radius + 0.71_DP*sqrt(delr**2 + delz**2)) then
                    ! Completely outside cylinder (fluid)
                    fluid_frac(p,q) = 1.0_DP
                    cycle
                end if

                ! Cell is near boundary, do subgrid sampling
                dr_sample = delr / real(n_samples)
                dz_sample = delz / real(n_samples)

                do j = 0, n_samples-1
                    do i = 0, n_samples-1
                        r_sample = r_cell - 0.5_DP*delr + (real(i) + 0.5_DP)*dr_sample
                        z_sample = z_cell - 0.5_DP*delz + (real(j) + 0.5_DP)*dz_sample

                        dist = sqrt((r_sample - cyl_center_r)**2 + (z_sample - cyl_center_z)**2)

                        if (dist > cyl_radius) then
                            count_fluid = count_fluid + 1.0_DP
                        end if
                    end do
                end do

                fluid_frac(p,q) = count_fluid / real(n_samples**2)
            end do
        end do

        print *, "Volume fractions computed"
        print *, "Min fluid fraction:", minval(fluid_frac)
        print *, "Max fluid fraction:", maxval(fluid_frac)

    end subroutine compute_volume_fractions

    subroutine reconstruct_indicator_function()
        ! Reconstruct indicator function from volume fractions
        implicit none
        integer :: p, q

        real(DP), dimension(NR,NZ) :: x_grad, y_grad, x_norm, y_norm, mag_norm
        
        do q = 1, NZ
            do p = 1, NR
                x_grad(p,q) = (fluid_frac(p+1,q) - fluid_frac(p-1,q)) / (2.0_DP*delr)
                y_grad(p,q) = (fluid_frac(p,q+1) - fluid_frac(p,q-1)) / (2.0_DP*delz)
                mag_norm(p,q) = sqrt(x_grad(p,q)**2 + y_grad(p,q)**2)
                if (mag_norm(p,q) > 0.0_DP) then
                    x_norm(p,q) = x_grad(p,q) / mag_norm(p,q)
                    y_norm(p,q) = y_grad(p,q) / mag_norm(p,q)
                else
                    x_norm(p,q) = 0.0_DP
                    y_norm(p,q) = 0.0_DP
                end if
            end do
        end do

        do q = 1, NZ
            do p = 1, NR
                if (fluid_frac(p,q) .ge. 0.5_DP) then
                    indic_func(p,q) = 1.0_DP
                else
                    indic_func(p,q) = 0.0_DP
                end if
            end do
        end do

        do q = 2,NZ
            do p = 2,NR
                if (mag_norm(p,q) > 1.0e-10_DP) then
                    curv(p,q) = ( (x_norm(p+1,q) - x_norm(p-1,q)) / (2.0_DP*delr) + &
                                (y_norm(p,q+1) - y_norm(p,q-1)) / (2.0_DP*delz) )
                else
                    curv(p,q) = 0.0_DP
                end if
            end do
        end do
        


    end subroutine reconstruct_indicator_function

    subroutine axisym_run(delt_in, t_end)
        use precision
        implicit none
        real(DP), intent(in) :: delt_in
        real(DP), intent(in) :: t_end

        integer :: NT, time_int
        integer :: p,q

        real(DP) :: CFL
        delt = delt_in

        print *, "running"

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
            stop
        end if

        NT = int(t_end/delt,8)

        do time_int = 1, NT-1

            print *, "time: ", time, CFL

           ! ========== AXIAL OUTFLOW (Z=NZ+1) ==========
            rvel(1:NR, NZ+1) = rvel(1:NR, NZ)
            zvel(1:NR, NZ+1) = zvel(1:NR, NZ)
            temp(1:NR, NZ+1) = temp(1:NR, NZ)
            pressure(1:NR, NZ+1) = pressure(1:NR,NZ)
            fluid_frac(1:NR,NZ+1) = fluid_frac(1:NR,NZ)
            
            !Hx_array(1:NR, NZ+1) = - (rvel(2:NR+1,NZ+1)*rvel(2:NR+1,NZ+1) - rvel(0:NR-1,NZ+1)*rvel(0:NR-1,NZ+1))/(2.0_DP*delr) &
            !                        - (zvel(1:NR,NZ+1)*rvel(1:NR,NZ+1) - zvel(1:NR,NZ)*rvel(1:NR,NZ))/(delz) &
            !                        + mu/dens(1:NR,NZ+1)*(rvel(2:NR+1,NZ+1) - 2.0_DP*rvel(1:NR,NZ+1) + rvel(0:NR-1,NZ+1))/delr**2 &
            !                        + mu/dens(1:NR,NZ+1)*(rvel(1:NR,NZ+1) - 2.0_DP*rvel(1:NR,NZ) + rvel(1:NR,NZ-1))/delz**2

            !Hy_array(1:NR, NZ+1) = - (rvel(2:NR+1,NZ+1)*zvel(2:NR+1,NZ+1) - rvel(0:NR-1,NZ+1)*zvel(0:NR-1,NZ+1))/(2.0_DP*delr) &
            !                        - (zvel(1:NR,NZ+1)*zvel(1:NR,NZ+1) - zvel(1:NR,NZ)*zvel(1:NR,NZ))/(delz) &
            !                        + mu/dens(1:NR,NZ+1)*(zvel(2:NR+1,NZ+1) - 2.0_DP*zvel(1:NR,NZ+1) + zvel(0:NR-1,NZ+1))/delr**2 &
            !                        + mu/dens(1:NR,NZ+1)*(zvel(1:NR,NZ+1) - 2.0_DP*zvel(1:NR,NZ) + zvel(1:NR,NZ-1))/delz**2

            ! ========== RADIAL OUTFLOW (R=NR+1) ==========
            rvel(NR+1, 1:NZ+1) = rvel(NR, 1:NZ+1)
            zvel(NR+1, 1:NZ+1) = zvel(NR, 1:NZ+1)
            temp(NR+1, 1:NZ+1) = temp(NR, 1:NZ+1)
            pressure(NR+1, 1:NZ+1) = pressure(NR, 1:NZ+1)
            fluid_frac(NR+1, 1:NZ+1) = fluid_frac(NR, 1:NZ+1)
            !Hx_array(NR+1, 1:NZ) = - (rvel(NR+1,1:NZ)*rvel(NR+1,1:NZ) - rvel(NR,1:NZ)*rvel(NR,1:NZ))/(delr) &
            !                    - (zvel(NR+1,2:NZ+1)*rvel(NR+1,2:NZ+1) - zvel(NR+1,0:NZ-1)*rvel(NR+1,0:NZ-1))/(2.0_DP*delz) &
            !                    + mu/dens(NR+1,1:NZ)*(rvel(NR+1,1:NZ) - 2.0_DP*rvel(NR,1:NZ) + rvel(NR-1,1:NZ))/delr**2 &
            !                    + mu/dens(NR+1,1:NZ)*(rvel(NR+1,2:NZ+1) - 2.0_DP*rvel(NR+1,1:NZ) + rvel(NR+1,0:NZ-1))/delz**2

            !Hy_array(NR+1, 1:NZ) = - (rvel(NR+1,1:NZ)*zvel(NR+1,1:NZ) - rvel(NR,1:NZ)*zvel(NR,1:NZ))/(delr) &
            !                    - (zvel(NR+1,2:NZ+1)*zvel(NR+1,2:NZ+1) - zvel(NR+1,0:NZ-1)*zvel(NR+1,0:NZ-1))/(2.0_DP*delz) &
            !                    + mu/dens(NR+1,1:NZ)*(zvel(NR+1,1:NZ) - 2.0_DP*zvel(NR,1:NZ) + zvel(NR-1,1:NZ))/delr**2 &
            !                    + mu/dens(NR+1,1:NZ)*(zvel(NR+1,2:NZ+1) - 2.0_DP*zvel(NR+1,1:NZ) + zvel(NR+1,0:NZ-1))/delz**2
            
            ! ========== AXIS (R=0) - SYMMETRY ==========
            rvel(0, 1:NZ+1) = -rvel(1,1:NZ+1)
            zvel(0, 1:NZ+1) = zvel(1, 1:NZ+1)
            pressure(0, 1:NZ+1) = pressure(1, 1:NZ+1)
            temp(0, 1:NZ+1) = temp(1, 1:NZ+1)
            fluid_frac(0, 1:NZ+1) = fluid_frac(1, 1:NZ+1)
            !rvel(0,:) = inlet_vel
            !zvel(0,:) = 0.0_DP
            !temp(0,:) = inlet_temp

            !Hx_array(0, 1:NZ) = - (rvel(1,1:NZ)*rvel(1,1:NZ) - rvel(0,1:NZ)*rvel(0,1:NZ))/(delr) &
            !                    - (zvel(0,2:NZ+1)*rvel(0,2:NZ+1) - zvel(0,0:NZ-1)*rvel(0,0:NZ-1))/(2.0_DP*delz) &
            !                    + mu/dens(0,1:NZ)*(rvel(2,1:NZ) - 2.0_DP*rvel(1,1:NZ) + rvel(0,1:NZ))/delr**2 &
            !                    + mu/dens(0,1:NZ)*(rvel(0,2:NZ+1) - 2.0_DP*rvel(0,1:NZ) + rvel(0,0:NZ-1))/delz**2
            !Hy_array(0, 1:NZ) = - (rvel(1,1:NZ)*zvel(1,1:NZ) - rvel(0,1:NZ)*zvel(0,1:NZ))/(delr) &
            !                    - (zvel(0,2:NZ+1)*zvel(0,2:NZ+1) - zvel(0,0:NZ-1)*zvel(0,0:NZ-1))/(2.0_DP*delz) &
            !                    + mu/dens(0,1:NZ)*(zvel(2,1:NZ) - 2.0_DP*zvel(1,1:NZ) + zvel(0,1:NZ))/delr**2 &
            !                    + mu/dens(0,1:NZ)*(zvel(0,2:NZ+1) - 2.0_DP*zvel(0,1:NZ) + zvel(0,0:NZ-1))/delz**2
             

            ! ========== INLET (Z=0) - SUBSONIC INFLOW ==========
            rvel(:, 0) = 0.0_DP
            zvel(:, 0) = inlet_vel
            temp(:, 0) = inlet_temp
            pressure(:, 0) = pressure(:,1)
            fluid_frac(:,0) = 1.0_DP
            !Hx_array(1:NR, 0) = - (rvel(2:NR+1,0)*rvel(2:NR+1,0) - rvel(0:NR-1,0)*rvel(0:NR-1,0))/(2.0_DP*delr) &
            !                    - (zvel(1:NR,1)*rvel(1:NR,1) - zvel(1:NR,0)*rvel(1:NR,0))/(delz) &
            !                    + mu/dens(1:NR,0)*(rvel(2:NR+1,0) - 2.0_DP*rvel(1:NR,0) + rvel(0:NR-1,0))/delr**2 &
            !                    + mu/dens(1:NR,0)*(rvel(1:NR,2) - 2.0_DP*rvel(1:NR,1) + rvel(1:NR,0))/delz**2

            !Hy_array(1:NR, 0) = - (rvel(2:NR+1,0)*zvel(2:NR+1,0) - rvel(0:NR-1,0)*zvel(0:NR-1,0))/(2.0_DP*delr) &
            !                    - (zvel(1:NR,1)*zvel(1:NR,1) - zvel(1:NR,0)*zvel(1:NR,0))/(delz) &
            !                    + mu/dens(1:NR,0)*(zvel(2:NR+1,0) - 2.0_DP*zvel(1:NR,0) + zvel(0:NR-1,0))/delr**2 &
            !                    + mu/dens(1:NR,0)*(zvel(1:NR,2) - 2.0_DP*zvel(1:NR,1) + zvel(1:NR,0))/delz**2

                       ! ========== AXIAL OUTFLOW (Z=NZ+1) ==========
            Hx_array(1:NR, NZ+1) = - (rvel(2:NR+1,NZ+1)*rvel(2:NR+1,NZ+1) - rvel(0:NR-1,NZ+1)*rvel(0:NR-1,NZ+1))/(2.0_DP*delr) &
                                    + mu/dens(1:NR,NZ+1)*(rvel(2:NR+1,NZ+1) - 2.0_DP*rvel(1:NR,NZ+1) + rvel(0:NR-1,NZ+1))/delr**2
            Hy_array(1:NR, NZ+1) = - (rvel(2:NR+1,NZ+1)*zvel(2:NR+1,NZ+1) - rvel(0:NR-1,NZ+1)*zvel(0:NR-1,NZ+1))/(2.0_DP*delr) &
                                    + mu/dens(1:NR,NZ+1)*(zvel(2:NR+1,NZ+1) - 2.0_DP*zvel(1:NR,NZ+1) + zvel(0:NR-1,NZ+1))/delr**2

            ! ========== RADIAL OUTFLOW (R=NR+1) ==========
            Hx_array(NR+1, 1:NZ) = - (zvel(NR+1,2:NZ+1)*rvel(NR+1,2:NZ+1) - zvel(NR+1,0:NZ-1)*rvel(NR+1,0:NZ-1))/(2.0_DP*delz) &
                                + mu/dens(NR+1,1:NZ)*(rvel(NR+1,2:NZ+1) - 2.0_DP*rvel(NR+1,1:NZ) + rvel(NR+1,0:NZ-1))/delz**2

            Hy_array(NR+1, 1:NZ) = - (zvel(NR+1,2:NZ+1)*zvel(NR+1,2:NZ+1) - zvel(NR+1,0:NZ-1)*zvel(NR+1,0:NZ-1))/(2.0_DP*delz) &
                                + mu/dens(NR+1,1:NZ)*(zvel(NR+1,2:NZ+1) - 2.0_DP*zvel(NR+1,1:NZ) + zvel(NR+1,0:NZ-1))/delz**2                    

            ! ========== AXIS (R=0) - SYMMETRY ==========
            Hx_array(0, 1:NZ) = - (rvel(1,1:NZ)*rvel(1,1:NZ) - rvel(0,1:NZ)*rvel(0,1:NZ))/(delr)
            Hy_array(0, 1:NZ) = - (zvel(0,2:NZ+1)*zvel(0,2:NZ+1) - zvel(0,0:NZ-1)*zvel(0,0:NZ-1))/(2.0_DP*delz) &
                                + mu/dens(0,1:NZ)*(zvel(0,2:NZ+1) - 2.0_DP*zvel(0,1:NZ) + zvel(0,0:NZ-1))/delz**2

            ! ========== INLET (Z=0) - SUBSONIC INFLOW ==========
            Hx_array(1:NR, 0) = - (zvel(1:NR,1)*rvel(1:NR,1) - zvel(1:NR,0)*rvel(1:NR,0))/(delz)
            Hy_array(1:NR, 0) = - (zvel(1:NR,1)*zvel(1:NR,1) - zvel(1:NR,0)*zvel(1:NR,0))/(delz)

            !call axisym_updatevecs()
            !call compressible_updatevecs()
            
            call reconstruct_indicator_function()
            call incompressible_solvepoisson()
            call incompressible_updatevecs()


            time = time + delt

        end do

        return
        contains 

        subroutine incompressible_solvepoisson()
            implicit none

            integer :: p,q

            real(DP), dimension(0:NR+1,0:NZ+1) :: prev_press
            
            real(DP) :: error, error_tol
            real(DP) :: Flux_plus, Flux_minus

            real(DP) :: A_sum
            real(DP) :: A_factor

            Hx_array(1:NR,1:NZ) = 0.0_DP
            Hy_array(1:NR,1:NZ) = 0.0_DP

            !!$OMP PARALLEL DO PRIVATE(p,q)
            do q = 1,NZ
                do p = 1,NR
                    ! Skip solid cells - set H to zero
                    !if (use_cylinder .and. fluid_frac(p,q) < 0.5_DP) then
                    !    Hx_array(p,q) = 0.0_DP
                    !    Hy_array(p,q) = 0.0_DP
                    !    cycle
                    !end if

                    ! X Momentum
                    Hx_array(p,q) = - (rvel(p+1,q)*rvel(p+1,q) - rvel(p-1,q)*rvel(p-1,q)) / (2.0_DP*delr) &
                        - (rvel(p,q+1)*zvel(p,q+1) - rvel(p,q-1)*zvel(p,q-1)) / (2.0_DP*delz)

                    Hx_array(p,q) = Hx_array(p,q) + mu/dens(p,q)*(rvel(p+1,q) - 2.0_DP*rvel(p,q) + rvel(p-1,q))/delr**2
                    Hx_array(p,q) = Hx_array(p,q) + mu/dens(p,q)*(rvel(p,q+1) - 2.0_DP*rvel(p,q) + rvel(p,q-1))/delz**2

                    ! Y Momentum
                    Hy_array(p,q) = - (rvel(p+1,q)*zvel(p+1,q) - rvel(p-1,q)*zvel(p-1,q)) / (2.0_DP*delr) &
                        - (zvel(p,q+1)*zvel(p,q+1) - zvel(p,q-1)*zvel(p,q-1)) / (2.0_DP*delz)

                    Hy_array(p,q) = Hy_array(p,q) + mu/dens(p,q)*(zvel(p+1,q) - 2.0_DP*zvel(p,q) + zvel(p-1,q))/delr**2
                    Hy_array(p,q) = Hy_array(p,q) + mu/dens(p,q)*(zvel(p,q+1) - 2.0_DP*zvel(p,q) + zvel(p,q-1))/delz**2
                
                        
                    ! Surface tension
                    !Hx_array(p,q) = Hx_array(p,q) + (sigma/dens(p,q)) * curv(p,q) * &
                    !    (fluid_frac(p+1,q) - fluid_frac(p-1,q)) / (2.0_DP*delr)
                    !Hy_array(p,q) = Hy_array(p,q) + (sigma/dens(p,q)) * curv(p,q) * &
                    !    (fluid_frac(p,q+1) - fluid_frac(p,q-1)) / (2.0_DP*delz)

                end do
            end do
            !!$OMP END PARALLEL DO

            error_tol = 1.0e-8_DP
            error = 1.0_DP

            do while (error.ge.error_tol)
                prev_press = pressure
                do q = 1,NZ
                    do p = 1,NR
                        ! For solid cells, set pressure from neighbors (Neumann condition)
                        !if (use_cylinder .and. fluid_frac(p,q) < 0.5_DP) then
                        !    ! Average pressure from fluid neighbors
                        !    pressure(p,q) = 0.25_DP*(prev_press(p+1,q) + prev_press(p-1,q) + &
                        !                             prev_press(p,q+1) + prev_press(p,q-1))
                        !    cycle
                        !    pressure(p,q) = pressure_amb
                        !    cycle
                        !end if

                        A_sum = 0.0_DP
                        A_factor = 0.0_DP
                        if (p.gt.1) then
                            A_sum = A_sum - prev_press(p-2,q)/(4.0_DP*delr**2)
                            A_factor = A_factor + (1.0_DP/delr**2)/4.0_DP
                        end if
                        if (p.lt.NR) then
                            A_sum = A_sum - prev_press(p+2,q)/(4.0_DP*delr**2)
                            A_factor = A_factor + (1.0_DP/delr**2)/4.0_DP
                        end if
                        if (q.gt.1) then
                            A_sum = A_sum - prev_press(p,q-2)/(4.0_DP*delz**2)
                            A_factor = A_factor + (1.0_DP/delz**2)/4.0_DP
                        end if
                        if (q.lt.NZ) then
                            A_sum = A_sum - prev_press(p,q+2)/(4.0_DP*delz**2)
                            A_factor = A_factor + (1.0_DP/delz**2)/4.0_DP
                        end if
                        pressure(p,q) = 1.0_DP/A_factor*( &
                            - A_sum &
                            - dens(p,q)*(Hx_array(p+1,q) - Hx_array(p-1,q))/(2.0_DP*delr) &
                            - dens(p,q)*(Hy_array(p,q+1) - Hy_array(p,q-1))/(2.0_DP*delz))
                    end do
                end do
                 error = sqrt(sum((pressure - prev_press)**2)) / (sqrt(sum(prev_press**2)) + 1.0e-10_DP)
                 !print *, error
            end do

        end subroutine incompressible_solvepoisson

        subroutine incompressible_updatevecs()
            implicit none

            integer :: p,q
            real(DP) :: Flux_minus, Flux_plus
             
            real(DP), dimension(NR,NZ) :: rhs_dens, rhs_rmomentum, rhs_zmomentum, rhs_energy, rhs_fluidfrac

            real(DP), dimension(NR,NZ) :: rvel_new, zvel_new, dens_new, temp_new, fluid_frac_new

            rhs_dens = 0.0_DP
            rhs_rmomentum = 0.0_DP
            rhs_zmomentum = 0.0_DP
            rhs_energy = 0.0_DP
            rhs_fluidfrac = 0.0_DP

            do q = 1,NZ
                do p = 1,NR
                    ! X Momentum
                    rhs_rmomentum(p,q) = rhs_rmomentum(p,q) - (pressure(p+1,q) - pressure(p-1,q))/dens(p,q)/(2.0_DP*delr)

                    rhs_rmomentum(p,q) = rhs_rmomentum(p,q) + Hx_array(p,q)
                    
                    ! Y Momentum
                    
                    rhs_zmomentum(p,q) = rhs_zmomentum(p,q) - (pressure(p,q+1) - pressure(p,q-1))/dens(p,q)/(2.0_DP*delz)

                    rhs_zmomentum(p,q) = rhs_zmomentum(p,q) + Hy_array(p,q)

                    ! Volume Fraction
                    !rhs_fluidfrac(p,q) = rhs_fluidfrac(p,q) &
                    !                     - (indic_func(p+1,q)*rvel(p+1,q) - indic_func(p-1,q)*rvel(p-1,q))/(2.0_DP*delr) &
                    !                     - (indic_func(p,q+1)*zvel(p,q+1) - indic_func(p,q-1)*zvel(p,q-1))/(2.0_DP*delz)
                    !rhs_fluidfrac(p,q) = rhs_fluidfrac(p,q) &
                    !                     - (fluid_frac(p+1,q)*rvel(p+1,q) - fluid_frac(p-1,q)*rvel(p-1,q))/(2.0_DP*delr) &
                    !                     - (fluid_frac(p,q+1)*zvel(p,q+1) - fluid_frac(p,q-1)*zvel(p,q-1))/(2.0_DP*delz)
                    
                    ! Radial advection
                    if ((rvel(p+1,q)+rvel(p,q))/2.0_DP >= 0.0_DP) then
                        Flux_plus = (rvel(p+1,q)+rvel(p,q))/2.0_DP * fluid_frac(p,q)
                    else
                        Flux_plus = (rvel(p+1,q)+rvel(p,q))/2.0_DP * fluid_frac(p+1,q)
                    end if
                    if ((rvel(p,q)+rvel(p-1,q))/2.0_DP >= 0.0_DP) then
                        Flux_minus = (rvel(p,q)+rvel(p-1,q))/2.0_DP * fluid_frac(p-1,q)
                    else
                        Flux_minus = (rvel(p,q)+rvel(p-1,q))/2.0_DP * fluid_frac(p,q)
                    end if
                    rhs_fluidfrac(p,q) = rhs_fluidfrac(p,q) - (Flux_plus - Flux_minus)/delr

                    ! Axial advection
                    if ((zvel(p,q+1)+zvel(p,q))/2.0_DP >= 0.0_DP) then
                        Flux_plus = (zvel(p,q+1)+zvel(p,q))/2.0_DP * fluid_frac(p,q)
                    else
                        Flux_plus = (zvel(p,q+1)+zvel(p,q))/2.0_DP * fluid_frac(p,q+1)
                    end if
                    if ((zvel(p,q)+zvel(p,q-1))/2.0_DP >= 0.0_DP) then
                        Flux_minus = (zvel(p,q)+zvel(p,q-1))/2.0_DP * fluid_frac(p,q-1)
                    else    
                        Flux_minus = (zvel(p,q)+zvel(p,q-1))/2.0_DP * fluid_frac(p,q)
                    end if
                    rhs_fluidfrac(p,q) = rhs_fluidfrac(p,q) - (Flux_plus - Flux_minus)/delz

                    rhs_fluidfrac(p,q) = - (rvel(p+1,q)*fluid_frac(p+1,q) - rvel(p-1,q)*fluid_frac(p-1,q))/delr &
                                            - (zvel(p,q+1)*fluid_frac(p,q+1) - zvel(p,q-1)*fluid_frac(p,q-1))/delz

                    ! Update variables
                    rvel_new(p,q) = rvel(p,q) + rhs_rmomentum(p,q)*delt
                    zvel_new(p,q) = zvel(p,q) + rhs_zmomentum(p,q)*delt
                    fluid_frac_new(p,q) = fluid_frac(p,q) + rhs_fluidfrac(p,q)*delt
                    fluid_frac_new(p,q) = max(0.0_DP, min(1.0_DP, fluid_frac_new(p,q)))
                end do
            end do

            rvel(1:NR,1:NZ) = rvel_new
            zvel(1:NR,1:NZ) = zvel_new
            fluid_frac(1:NR,1:NZ) = fluid_frac_new

        end subroutine incompressible_updatevecs
    end subroutine axisym_run

subroutine axisym_finalize(output_file)
    use precision
    implicit none
    character(len=*), intent(in) :: output_file
    integer :: unit, ios
    character(len=200) :: cmd, dirpath
    integer :: i, j, p

    p = len_trim(output_file)
    do while (p > 0 .and. output_file(p:p) /= '/')
        p = p - 1
    end do

    if (p > 0) then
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
        do j = 0, NR+1
            write(unit,'(ES15.7E3,1X)', advance='NO') rvel(j,i)
        end do
        write(unit,*)
    end do

    write(unit,*) "zvel:"
    do i = 0, NZ+1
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

    write(unit,*) "temperature:"
    do i = 0, NZ+1
        do j = 0, NR+1
            write(unit,'(ES15.7E3,1X)', advance='NO') temp(j,i)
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
    close(unit)

    deallocate(pressure)
    deallocate(temp)
    deallocate(rvel)
    deallocate(zvel)
    deallocate(fluid_frac)

end subroutine axisym_finalize

end module