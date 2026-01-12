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


    real(DP) :: wall_temp = 300.0_DP
    real(DP), dimension(2) :: wall_vel = (/1.0_DP, 0.0_DP/)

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

    real(DP) :: max_vel
    

    contains

    subroutine axisym_initialize(NR_in, NZ_in, len_R_in, len_Z_in)
        use precision
        implicit none
        integer, intent(in) :: NR_in
        integer, intent(in) :: NZ_in
        real(DP), intent(in) :: len_R_in
        real(DP), intent(in) :: len_Z_in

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
        ! Discretizations
        delr = len_R/real(NR, DP)
        delz = len_Z/real(NZ, DP)
        do p = 0, NR+1
            rad_vec(p) = real(p) * delr
        end do

        print *, delr, delz, len_R, len_Z
        time = 0.0_DP

    end subroutine axisym_initialize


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
        if (CFL.ge.1.0_DP) then
            print *, "Advective CFL too large"
            stop
        end if
        if (mu/minval(dens)*delt/delr**2.gt.0.5_DP) then
            print *, "Diffusive CFL too large"
            stop
        end if

        NT = int(t_end/delt,8)

        do time_int = 1, NT-1

            print *, "time: ", time, CFL

           ! ========== AXIAL OUTFLOW (Z=NZ+1) ==========
            rvel(:, NZ+1) = rvel(:, NZ)
            zvel(:, NZ+1) = zvel(:, NZ)
            temp(:, NZ+1) = temp(:, NZ)
            pressure(:, NZ+1) = pressure(:,NZ+1)
            Hx_array(1:NR, NZ+1) = - (rvel(2:NR+1,NZ+1)*rvel(2:NR+1,NZ+1) - rvel(0:NR-1,NZ+1)*rvel(0:NR-1,NZ+1))/(2.0_DP*delr) &
                                    - (zvel(1:NR,NZ)*rvel(1:NR,NZ) - zvel(1:NR,NZ+1)*rvel(1:NR,NZ+1))/(delz) &
                                    + mu/dens(1:NR,NZ+1)*(rvel(2:NR+1,NZ+1) - 2.0_DP*rvel(1:NR,NZ+1) + rvel(0:NR-1,NZ+1))/delr**2 &
                                    + mu/dens(1:NR,NZ+1)*(rvel(1:NR,NZ) - 2.0_DP*rvel(1:NR,NZ+1) + rvel(1:NR,NZ))/delz**2

            Hy_array(1:NR, NZ+1) = - (rvel(2:NR+1,NZ+1)*zvel(2:NR+1,NZ+1) - rvel(0:NR-1,NZ+1)*zvel(0:NR-1,NZ+1))/(2.0_DP*delr) &
                                    - (zvel(1:NR,NZ+1)*zvel(1:NR,NZ+1) - zvel(1:NR,NZ)*zvel(1:NR,NZ))/(delz) &
                                    + mu/dens(1:NR,NZ+1)*(zvel(2:NR+1,NZ+1) - 2.0_DP*zvel(1:NR,NZ+1) + zvel(0:NR-1,NZ+1))/delr**2 &
                                    + mu/dens(1:NR,NZ+1)*(zvel(1:NR,NZ+1) - 2.0_DP*zvel(1:NR,NZ+1) + zvel(1:NR,NZ))/delz**2


            ! ========== RADIAL OUTFLOW (R=NR+1) ==========
            rvel(NR+1, :) = rvel(NR, :)
            zvel(NR+1, :) = zvel(NR, :)
            temp(NR+1, :) = temp(NR, :)
            pressure(NR+1, :) = pressure(NR,:)
            Hx_array(NR+1, 1:NZ) = - (rvel(NR+1,1:NZ)*rvel(NR+1,1:NZ) - rvel(NR,1:NZ)*rvel(NR,1:NZ))/(delr) &
                                - (zvel(NR+1,2:NZ+1)*rvel(NR+1,2:NZ+1) - zvel(NR+1,0:NZ-1)*rvel(NR+1,0:NZ-1))/(2.0_DP*delz) &
                                + mu/dens(NR+1,1:NZ)*(rvel(NR+1,1:NZ) - 2.0_DP*rvel(NR,1:NZ) + rvel(NR-1,1:NZ))/delr**2 &
                                + mu/dens(NR+1,1:NZ)*(rvel(NR+1,2:NZ+1) - 2.0_DP*rvel(NR+1,1:NZ) + rvel(NR+1,0:NZ-1))/delz**2

            Hy_array(NR+1, 1:NZ) = - (rvel(NR+1,1:NZ)*zvel(NR+1,1:NZ) - rvel(NR,1:NZ)*zvel(NR,1:NZ))/(delr) &
                                - (zvel(NR+1,2:NZ+1)*zvel(NR+1,2:NZ+1) - zvel(NR+1,0:NZ-1)*zvel(NR+1,0:NZ-1))/(2.0_DP*delz) &
                                + mu/dens(NR+1,1:NZ)*(zvel(NR+1,1:NZ) - 2.0_DP*zvel(NR,1:NZ) + zvel(NR-1,1:NZ))/delr**2 &
                                + mu/dens(NR+1,1:NZ)*(zvel(NR+1,2:NZ+1) - 2.0_DP*zvel(NR+1,1:NZ) + zvel(NR+1,0:NZ-1))/delz**2

            ! ========== AXIS (R=0) - SYMMETRY ==========
            rvel(0, :) = 0.0_DP
            zvel(0, :) = zvel(1, :)
            pressure(0, :) = pressure(1, :)
            temp(0, :) = temp(1, :)
            Hx_array(0, 1:NZ) = - (rvel(1,1:NZ)*rvel(1,1:NZ) - rvel(0,1:NZ)*rvel(0,1:NZ))/(delr) &
                                - (zvel(0,2:NZ+1)*rvel(0,2:NZ+1) - zvel(0,0:NZ-1)*rvel(0,0:NZ-1))/(2.0_DP*delz) &
                                + mu/dens(0,1:NZ)*(rvel(2,1:NZ) - 2.0_DP*rvel(1,1:NZ) + rvel(0,1:NZ))/delr**2 &
                                + mu/dens(0,1:NZ)*(rvel(0,2:NZ+1) - 2.0_DP*rvel(0,1:NZ) + rvel(0,0:NZ-1))/delz**2
            Hy_array(0, 1:NZ) = - (rvel(1,1:NZ)*zvel(1,1:NZ) - rvel(0,1:NZ)*zvel(0,1:NZ))/(delr) &
                                - (zvel(0,2:NZ+1)*zvel(0,2:NZ+1) - zvel(0,0:NZ-1)*zvel(0,0:NZ-1))/(2.0_DP*delz) &
                                + mu/dens(0,1:NZ)*(zvel(2,1:NZ) - 2.0_DP*zvel(1,1:NZ) + zvel(0,1:NZ))/delr**2 &
                                + mu/dens(0,1:NZ)*(zvel(0,2:NZ+1) - 2.0_DP*zvel(0,1:NZ) + zvel(0,0:NZ-1))/delz**2
                                
            ! ========== INLET (Z=0) - SUBSONIC INFLOW ==========
            rvel(:, 0) = 0.0_DP
            zvel(1:NR, 0) = inlet_vel
            temp(:, 0) = inlet_temp
            pressure(:, 0) = pressure(:,1)
            Hx_array(1:NR, 0) = - (rvel(2:NR+1,0)*rvel(2:NR+1,0) - rvel(0:NR-1,0)*rvel(0:NR-1,0))/(2.0_DP*delr) &
                                - (zvel(1:NR,1)*rvel(1:NR,1) - zvel(1:NR,0)*rvel(1:NR,0))/(delz) &
                                + mu/dens(1:NR,0)*(rvel(2:NR+1,0) - 2.0_DP*rvel(1:NR,0) + rvel(0:NR-1,0))/delr**2 &
                                + mu/dens(1:NR,0)*(rvel(1:NR,2) - 2.0_DP*rvel(1:NR,1) + rvel(1:NR,0))/delz**2

            Hy_array(1:NR, 0) = - (rvel(2:NR+1,0)*zvel(2:NR+1,0) - rvel(0:NR-1,0)*zvel(0:NR-1,0))/(2.0_DP*delr) &
                                - (zvel(1:NR,1)*zvel(1:NR,1) - zvel(1:NR,0)*zvel(1:NR,0))/(delz) &
                                + mu/dens(1:NR,0)*(zvel(2:NR+1,0) - 2.0_DP*zvel(1:NR,0) + zvel(0:NR-1,0))/delr**2 &
                                + mu/dens(1:NR,0)*(zvel(1:NR,2) - 2.0_DP*zvel(1:NR,1) + zvel(1:NR,0))/delz**2


            !call axisym_updatevecs()
            !call compressible_updatevecs()
            
            call incompressible_solvepoisson()
            call incompressible_updatevecs()
            time = time + delt

        end do

        return
        contains 

        subroutine axisym_updatevecs()
            implicit none

            real(DP), dimension(NR,NZ) :: rhs_dens, rhs_rmomentum, rhs_zmomentum, rhs_energy

            integer :: p,q
            real(DP) :: Flux_minus, Flux_plus, u_face, w_face, r_face

            real(DP), dimension(NR,NZ) :: rvel_new, zvel_new, dens_new, temp_new

            rhs_dens = 0.0_DP
            rhs_rmomentum = 0.0_DP
            rhs_zmomentum = 0.0_DP
            rhs_energy = 0.0_DP

            do q = 1,NZ
                do p = 1,NR
                    ! Continuity with upwinding
                    ! Flux at face p+1/2 (between p and p+1)
                    r_face = 0.5_DP * (rad_vec(p) + rad_vec(p+1))
                    u_face = 0.5_DP * (rvel(p,q) + rvel(p+1,q))
                    if (u_face > 0.0_DP) then
                        Flux_plus = u_face * r_face * dens(p,q)
                    else
                        Flux_plus = u_face * r_face * dens(p+1,q)
                    end if

                    ! Flux at face p-1/2 (between p-1 and p)
                    r_face = 0.5_DP * (rad_vec(p-1) + rad_vec(p))
                    u_face = 0.5_DP * (rvel(p-1,q) + rvel(p,q))
                    if (u_face > 0.0_DP) then
                        Flux_minus = u_face * r_face * dens(p-1,q)
                    else
                        Flux_minus = u_face * r_face * dens(p,q)
                    end if
                    rhs_dens(p,q) = rhs_dens(p,q) - 1.0_DP/rad_vec(p)*(Flux_plus - Flux_minus)/delr

                    w_face = 0.5_DP * (zvel(p,q) + zvel(p,q+1))
                    if (w_face > 0.0_DP) then
                        Flux_plus = w_face * dens(p,q)
                    else
                        Flux_plus = w_face * dens(p,q+1)
                    end if

                    w_face = 0.5_DP * (zvel(p,q-1) + zvel(p,q))
                    if (w_face > 0.0_DP) then
                        Flux_minus = w_face * dens(p,q-1)
                    else
                        Flux_minus = w_face * dens(p,q)
                    end if
                    rhs_dens(p,q) = rhs_dens(p,q) - (Flux_plus - Flux_minus)/delz

                    ! R Momentum - conservative form with upwinding
                    r_face = 0.5_DP * (rad_vec(p) + rad_vec(p+1))
                    u_face = 0.5_DP * (rvel(p,q) + rvel(p+1,q))
                    if (u_face > 0.0_DP) then
                        Flux_plus = u_face * r_face * dens(p,q) * rvel(p,q)
                    else
                        Flux_plus = u_face * r_face * dens(p+1,q) * rvel(p+1,q)
                    end if

                    r_face = 0.5_DP * (rad_vec(p-1) + rad_vec(p))
                    u_face = 0.5_DP * (rvel(p-1,q) + rvel(p,q))
                    if (u_face > 0.0_DP) then
                        Flux_minus = u_face * r_face * dens(p-1,q) * rvel(p-1,q)
                    else
                        Flux_minus = u_face * r_face * dens(p,q) * rvel(p,q)
                    end if
                    rhs_rmomentum(p,q) = rhs_rmomentum(p,q) - 1.0_DP/rad_vec(p)*(Flux_plus - Flux_minus) / delr

                    ! Pressure gradient
                    rhs_rmomentum(p,q) = rhs_rmomentum(p,q) - (pressure(p+1,q) - pressure(p-1,q))/(2.0_DP*delr)

                    w_face = 0.5_DP * (zvel(p,q) + zvel(p,q+1))
                    if (w_face > 0.0_DP) then
                        Flux_plus = w_face * dens(p,q) * rvel(p,q)
                    else
                        Flux_plus = w_face * dens(p,q+1) * rvel(p,q+1)
                    end if

                    w_face = 0.5_DP * (zvel(p,q-1) + zvel(p,q))
                    if (w_face > 0.0_DP) then
                        Flux_minus = w_face * dens(p,q-1) * rvel(p,q-1)
                    else
                        Flux_minus = w_face * dens(p,q) * rvel(p,q)
                    end if
                    rhs_rmomentum(p,q) = rhs_rmomentum(p,q) - (Flux_plus - Flux_minus) / delz

                    Flux_plus = (rad_vec(p+1)+rad_vec(p))/2.0_DP*(rvel(p+1,q) - rvel(p,q))/delr
                    Flux_minus = (rad_vec(p-1)+rad_vec(p))/2.0_DP*(rvel(p,q) - rvel(p-1,q))/delr
                    rhs_rmomentum(p,q) = rhs_rmomentum(p,q) + mu*&
                        (1.0_DP/rad_vec(p)*(Flux_plus - Flux_minus)/delr - rvel(p,q)/rad_vec(p)**2 + &
                        (rvel(p,q+1) - 2.0_DP*rvel(p,q) + rvel(p,q-1))/delz**2)

                    Flux_plus = 2.0_DP/(rad_vec(p+1)+rad_vec(p))*(rad_vec(p+1)*rvel(p+1,q) - rad_vec(p)*rvel(p,q))/delr &
                        + (zvel(p,q+1) - zvel(p,q))/delz
                    Flux_minus = 2.0_DP/(rad_vec(p)+rad_vec(p-1))*(rad_vec(p)*rvel(p,q) - rad_vec(p-1)*rvel(p-1,q))/delr &
                        + (zvel(p,q) - zvel(p,q-1))/delz
                    rhs_rmomentum(p,q) = rhs_rmomentum(p,q) + mu/3.0_DP*(Flux_plus - Flux_minus)/delr
                    
                    ! Z Momentum - conservative form with upwinding
                    r_face = 0.5_DP * (rad_vec(p) + rad_vec(p+1))
                    u_face = 0.5_DP * (rvel(p,q) + rvel(p+1,q))
                    if (u_face > 0.0_DP) then
                        Flux_plus = u_face * r_face * dens(p,q) * zvel(p,q)
                    else
                        Flux_plus = u_face * r_face * dens(p+1,q) * zvel(p+1,q)
                    end if

                    r_face = 0.5_DP * (rad_vec(p-1) + rad_vec(p))
                    u_face = 0.5_DP * (rvel(p-1,q) + rvel(p,q))
                    if (u_face > 0.0_DP) then
                        Flux_minus = u_face * r_face * dens(p-1,q) * zvel(p-1,q)
                    else
                        Flux_minus = u_face * r_face * dens(p,q) * zvel(p,q)
                    end if
                    rhs_zmomentum(p,q) = rhs_zmomentum(p,q) - 1.0_DP/rad_vec(p)*(Flux_plus - Flux_minus) / delr

                    w_face = 0.5_DP * (zvel(p,q) + zvel(p,q+1))
                    if (w_face > 0.0_DP) then
                        Flux_plus = w_face * dens(p,q) * zvel(p,q)
                    else
                        Flux_plus = w_face * dens(p,q+1) * zvel(p,q+1)
                    end if

                    w_face = 0.5_DP * (zvel(p,q-1) + zvel(p,q))
                    if (w_face > 0.0_DP) then
                        Flux_minus = w_face * dens(p,q-1) * zvel(p,q-1)
                    else
                        Flux_minus = w_face * dens(p,q) * zvel(p,q)
                    end if
                    rhs_zmomentum(p,q) = rhs_zmomentum(p,q) - (Flux_plus - Flux_minus) / delz

                    ! Pressure gradient
                    rhs_zmomentum(p,q) = rhs_zmomentum(p,q) - (pressure(p,q+1) - pressure(p,q-1))/(2.0_DP*delz)

                    Flux_plus = (rad_vec(p+1)+rad_vec(p))/2.0_DP*(zvel(p+1,q) - zvel(p,q))/delr
                    Flux_minus = (rad_vec(p-1)+rad_vec(p))/2.0_DP*(zvel(p,q) - zvel(p-1,q))/delr
                    rhs_zmomentum(p,q) = rhs_zmomentum(p,q) + mu*&
                        (1.0_DP/rad_vec(p)*(Flux_plus - Flux_minus)/delr + &
                        (zvel(p,q+1) - 2.0_DP*zvel(p,q) + zvel(p,q-1))/delz**2)

                    Flux_plus = 1.0_DP/rad_vec(p)*0.5_DP*( &
                        (rad_vec(p+1)*rvel(p+1,q+1) - rad_vec(p)*rvel(p,q+1))/delr &
                        + (rad_vec(p+1)*rvel(p+1,q) - rad_vec(p)*rvel(p,q))/delr ) &
                        + (zvel(p,q+1) - zvel(p,q))/delz
                    Flux_minus = 1.0_DP/rad_vec(p)*0.5_DP*( &
                        (rad_vec(p)*rvel(p,q) - rad_vec(p-1)*rvel(p-1,q))/delr &
                        + (rad_vec(p)*rvel(p,q-1) - rad_vec(p-1)*rvel(p-1,q-1))/delr ) &
                        + (zvel(p,q) - zvel(p,q-1))/delz
                    rhs_zmomentum(p,q) = rhs_zmomentum(p,q) + mu/3.0_DP*(Flux_plus - Flux_minus)/delz
                    
                    ! Energy (ρCpT) - conservative form with upwinding
                    r_face = 0.5_DP * (rad_vec(p) + rad_vec(p+1))
                    u_face = 0.5_DP * (rvel(p,q) + rvel(p+1,q))
                    if (u_face > 0.0_DP) then
                        Flux_plus = u_face * r_face * dens(p,q) * temp(p,q)
                    else
                        Flux_plus = u_face * r_face * dens(p+1,q) * temp(p+1,q)
                    end if

                    r_face = 0.5_DP * (rad_vec(p-1) + rad_vec(p))
                    u_face = 0.5_DP * (rvel(p-1,q) + rvel(p,q))
                    if (u_face > 0.0_DP) then
                        Flux_minus = u_face * r_face * dens(p-1,q) * temp(p-1,q)
                    else
                        Flux_minus = u_face * r_face * dens(p,q) * temp(p,q)
                    end if
                    rhs_energy(p,q) = rhs_energy(p,q) - 1.0_DP/rad_vec(p)*Cp*(Flux_plus - Flux_minus) / delr

                    w_face = 0.5_DP * (zvel(p,q) + zvel(p,q+1))
                    if (w_face > 0.0_DP) then
                        Flux_plus = w_face * dens(p,q) * temp(p,q)
                    else
                        Flux_plus = w_face * dens(p,q+1) * temp(p,q+1)
                    end if

                    w_face = 0.5_DP * (zvel(p,q-1) + zvel(p,q))
                    if (w_face > 0.0_DP) then
                        Flux_minus = w_face * dens(p,q-1) * temp(p,q-1)
                    else
                        Flux_minus = w_face * dens(p,q) * temp(p,q)
                    end if
                    rhs_energy(p,q) = rhs_energy(p,q) - Cp*(Flux_plus - Flux_minus) / delz

                    Flux_plus = (rad_vec(p+1)+rad_vec(p))/2.0_DP*(temp(p+1,q) - temp(p,q))/delr
                    Flux_minus = (rad_vec(p-1)+rad_vec(p))/2.0_DP*(temp(p,q) - temp(p-1,q))/delr
                    rhs_energy(p,q) = rhs_energy(p,q) + lambda*&
                        (1.0_DP/rad_vec(p)*(Flux_plus - Flux_minus)/delr + &
                        (temp(p,q+1) - 2.0_DP*temp(p,q) + temp(p,q-1))/delz**2)

                    ! Update conservative variables then extract primitives
                    ! Properly update: new_conserved = old_conserved + d(conserved)/dt * dt
                    dens_new(p,q) = dens(p,q) + rhs_dens(p,q)*delt

                    ! For momentum: (ρu)_new = (ρu)_old + d(ρu)/dt * dt
                    rvel_new(p,q) = (dens(p,q)*rvel(p,q) + rhs_rmomentum(p,q)*delt)/dens_new(p,q)
                    zvel_new(p,q) = (dens(p,q)*zvel(p,q) + rhs_zmomentum(p,q)*delt)/dens_new(p,q)

                    ! For energy: (ρCpT)_new = (ρCpT)_old + d(ρCpT)/dt * dt
                    temp_new(p,q) = (dens(p,q)*Cp*temp(p,q) + rhs_energy(p,q)*delt)/(dens_new(p,q)*Cp)
                end do
            end do
            dens(1:NR,1:NZ) = dens_new
            rvel(1:NR,1:NZ) = rvel_new
            zvel(1:NR,1:NZ) = zvel_new
            temp(1:NR,1:NZ) = temp_new
            pressure(1:NR,1:NZ) = dens(1:NR,1:NZ)*R*temp(1:NR,1:NZ)

            if (any(pressure.ne.pressure)) stop
            if (any(rvel.ne.rvel)) stop
            if (any(zvel.ne.zvel)) stop
            if (any(dens.ne.dens)) stop
        end subroutine axisym_updatevecs

        subroutine compressible_updatevecs()
            implicit none

            integer :: p,q
            real(DP) :: usign, vsign
            real(DP) :: diff_minus, diff_plus, dissip
             
            real(DP), dimension(NR,NZ) :: rhs_dens, rhs_rmomentum, rhs_zmomentum, rhs_energy

            real(DP) :: Flux_minus, Flux_plus, u_face, w_face, r_face

            real(DP), dimension(NR,NZ) :: rvel_new, zvel_new, dens_new, temp_new

            rhs_dens = 0.0_DP
            rhs_rmomentum = 0.0_DP
            rhs_zmomentum = 0.0_DP
            rhs_energy = 0.0_DP

            do q = 1,NZ
                do p = 1,NR
                    ! Continuity
                    usign = (rvel(p,q)+rvel(p+1,q)+1.0e-10_DP)/abs((rvel(p,q)+rvel(p+1,q))+1.0e-10_DP)
                    Flux_plus = max(usign,0.0_DP)*(dens(p,q)*0.5_DP*(rvel(p,q)+rvel(p+1,q))) &
                        - min(usign,0.0_DP)*(dens(p+1,q)*0.5_DP*(rvel(p,q)+rvel(p+1,q)))
                    usign = (rvel(p,q)+rvel(p-1,q)+1.0e-10_DP)/abs((rvel(p,q)+rvel(p-1,q))+1.0e-10_DP)
                    Flux_minus = max(usign,0.0_DP)*(dens(p-1,q)*0.5_DP*(rvel(p,q)+rvel(p-1,q))) &
                        - min(usign,0.0_DP)*(dens(p,q)*0.5_DP*(rvel(p,q)+rvel(p-1,q)))
                    rhs_dens(p,q) = rhs_dens(p,q) - (Flux_plus - Flux_minus) / delr

                    vsign = (zvel(p,q)+zvel(p,q+1)+1.0e-10_DP)/abs((zvel(p,q)+zvel(p,q+1))+1.0e-10_DP)
                    Flux_plus = max(vsign,0.0_DP)*(dens(p,q)*0.5_DP*(zvel(p,q)+zvel(p,q+1))) &
                        - min(vsign,0.0_DP)*(dens(p,q+1)*0.5_DP*(zvel(p,q)+zvel(p,q+1)))
                    vsign = (zvel(p,q)+zvel(p,q-1)+1.0e-10_DP)/abs((zvel(p,q)+zvel(p,q-1))+1.0e-10_DP)
                    Flux_minus = max(vsign,0.0_DP)*(dens(p,q-1)*0.5_DP*(zvel(p,q)+zvel(p,q-1))) &
                        - min(vsign,0.0_DP)*(dens(p,q)*0.5_DP*(zvel(p,q)+zvel(p,q-1)))
                    rhs_dens(p,q) = rhs_dens(p,q) - (Flux_plus - Flux_minus) / delz

                    ! X Momentum
                    usign = (rvel(p,q)+rvel(p+1,q)+1.0e-10_DP)/abs((rvel(p,q)+rvel(p+1,q))+1.0e-10_DP)
                    Flux_plus = max(usign,0.0_DP)*(dens(p,q)*rvel(p,q)*0.5_DP*(rvel(p,q)+rvel(p+1,q))) &
                        - min(usign,0.0_DP)*(dens(p+1,q)*rvel(p+1,q)*0.5_DP*(rvel(p,q)+rvel(p+1,q)))
                    usign = (rvel(p,q)+rvel(p-1,q)+1.0e-10_DP)/abs((rvel(p,q)+rvel(p-1,q))+1.0e-10_DP)
                    Flux_minus = max(usign,0.0_DP)*(dens(p-1,q)*rvel(p-1,q)*0.5_DP*(rvel(p,q)+rvel(p-1,q))) &
                        - min(usign,0.0_DP)*(dens(p,q)*rvel(p,q)*0.5_DP*(rvel(p,q)+rvel(p-1,q)))
                    rhs_rmomentum(p,q) = rhs_rmomentum(p,q) - (Flux_plus - Flux_minus) / delr
                    
                    vsign = (zvel(p,q)+zvel(p,q+1)+1.0e-10_DP)/abs((zvel(p,q)+zvel(p,q+1))+1.0e-10_DP)
                    Flux_plus = max(vsign,0.0_DP)*(dens(p,q)*rvel(p,q)*0.5_DP*(zvel(p,q)+zvel(p,q+1))) &
                        - min(vsign,0.0_DP)*(dens(p,q+1)*rvel(p,q+1)*0.5_DP*(zvel(p,q)+zvel(p,q+1)))
                    vsign = (zvel(p,q)+zvel(p,q-1)+1.0e-10_DP)/abs((zvel(p,q)+zvel(p,q-1))+1.0e-10_DP)
                    Flux_minus = max(vsign,0.0_DP)*(dens(p,q-1)*rvel(p,q-1)*0.5_DP*(zvel(p,q)+zvel(p,q-1))) &
                        - min(vsign,0.0_DP)*(dens(p,q)*rvel(p,q)*0.5_DP*(zvel(p,q)+zvel(p,q-1)))
                    rhs_rmomentum(p,q) = rhs_rmomentum(p,q) - (Flux_plus - Flux_minus) / delz

                    rhs_rmomentum(p,q) = rhs_rmomentum(p,q) - (pressure(p+1,q) - pressure(p-1,q))/(2.0_DP*delr)

                    diff_plus = 2.0_DP*(rvel(p+1,q) - rvel(p,q))/delr &
                        - 2.0_DP/3.0_DP*((rvel(p+1,q) - rvel(p,q))/delr &
                        + ((zvel(p+1,q+1) - zvel(p+1,q-1))/(2.0_DP*delz) + (zvel(p,q+1) - zvel(p,q-1))/(2.0_DP*delz))/2.0_DP)
                    diff_plus = mu*diff_plus
                    diff_minus = 2.0_DP*(rvel(p,q) - rvel(p-1,q))/delr &
                        - 2.0_DP/3.0_DP*((rvel(p,q) - rvel(p-1,q))/delr &
                        + ((zvel(p-1,q+1) - zvel(p-1,q-1))/(2.0_DP*delz) + (zvel(p,q+1) - zvel(p,q-1))/(2.0_DP*delz))/2.0_DP)
                    diff_minus = mu*diff_minus
                    rhs_rmomentum(p,q) = rhs_rmomentum(p,q) + (diff_plus - diff_minus)/delr

                    diff_plus = (rvel(p,q+1) - rvel(p,q))/delz &
                        + ((zvel(p+1,q) - zvel(p-1,q))/(2.0_DP*delr) + (zvel(p+1,q+1) - zvel(p-1,q+1))/(2.0_DP*delr))/2.0_DP
                    diff_plus = mu*diff_plus
                    diff_minus = (rvel(p,q) - rvel(p,q-1))/delz &
                        + ((zvel(p+1,q) - zvel(p-1,q))/(2.0_DP*delr) + (zvel(p+1,q-1) - zvel(p-1,q-1))/(2.0_DP*delr))/2.0_DP
                    diff_minus = mu*diff_minus
                    rhs_rmomentum(p,q) = rhs_rmomentum(p,q) + (diff_plus - diff_minus)/delz


                    ! Y Momentum
                    usign = (rvel(p,q)+rvel(p+1,q)+1.0e-10_DP)/abs((rvel(p,q)+rvel(p+1,q))+1.0e-10_DP)
                    Flux_plus = max(usign,0.0_DP)*(dens(p,q)*zvel(p,q)*0.5_DP*(rvel(p,q)+rvel(p+1,q))) &
                        - min(usign,0.0_DP)*(dens(p+1,q)*zvel(p+1,q)*0.5_DP*(rvel(p,q)+rvel(p+1,q)))
                    usign = (rvel(p,q)+rvel(p-1,q)+1.0e-10_DP)/abs((rvel(p,q)+rvel(p-1,q))+1.0e-10_DP)
                    Flux_minus = max(usign,0.0_DP)*(dens(p-1,q)*zvel(p-1,q)*0.5_DP*(rvel(p,q)+rvel(p-1,q))) &
                        - min(usign,0.0_DP)*(dens(p,q)*zvel(p,q)*0.5_DP*(rvel(p,q)+rvel(p-1,q)))
                    rhs_zmomentum(p,q) = rhs_zmomentum(p,q) - (Flux_plus - Flux_minus) / delr
                    
                    vsign = (zvel(p,q)+zvel(p,q+1)+1.0e-10_DP)/abs((zvel(p,q)+zvel(p,q+1))+1.0e-10_DP)
                    Flux_plus = max(vsign,0.0_DP)*(dens(p,q)*zvel(p,q)*0.5_DP*(zvel(p,q)+zvel(p,q+1))) &
                        - min(vsign,0.0_DP)*(dens(p,q+1)*zvel(p,q+1)*0.5_DP*(zvel(p,q)+zvel(p,q+1)))
                    vsign = (zvel(p,q)+zvel(p,q-1)+1.0e-10_DP)/abs((zvel(p,q)+zvel(p,q-1))+1.0e-10_DP)
                    Flux_minus = max(vsign,0.0_DP)*(dens(p,q-1)*zvel(p,q-1)*0.5_DP*(zvel(p,q)+zvel(p,q-1))) &
                        - min(vsign,0.0_DP)*(dens(p,q)*zvel(p,q)*0.5_DP*(zvel(p,q)+zvel(p,q-1)))
                    rhs_zmomentum(p,q) = rhs_zmomentum(p,q) - (Flux_plus - Flux_minus) / delz

                    rhs_zmomentum(p,q) = rhs_zmomentum(p,q) - (pressure(p,q+1) - pressure(p,q-1))/(2.0_DP*delz)

                    diff_plus = (zvel(p+1,q) - zvel(p,q))/delr &
                     + ((rvel(p,q+1) - rvel(p,q-1))/(2.0_DP*delz) + (rvel(p+1,q+1) - rvel(p+1,q-1))/(2.0_DP*delz))/2.0_DP
                    diff_plus = mu*diff_plus
                    diff_minus = (zvel(p,q) - zvel(p-1,q))/delr &
                     + ((rvel(p,q+1) - rvel(p,q-1))/(2.0_DP*delz) + (rvel(p-1,q+1) - rvel(p-1,q-1))/(2.0_DP*delz))/2.0_DP
                    diff_minus = mu*diff_minus
                    rhs_zmomentum(p,q) = rhs_zmomentum(p,q) + (diff_plus - diff_minus)/delr

                    diff_plus = 2.0_DP*(zvel(p,q+1) - zvel(p,q))/delz &
                        - 2.0_DP/3.0_DP*((zvel(p,q+1) - zvel(p,q))/delz &
                        + ((rvel(p+1,q+1) - rvel(p-1,q+1))/(2.0_DP*delr) + (rvel(p+1,q) - rvel(p-1,q))/(2.0_DP*delr))/2.0_DP)
                    diff_plus = mu*diff_plus
                    diff_minus = 2.0_DP*(zvel(p,q) - zvel(p,q-1))/delz &
                        - 2.0_DP/3.0_DP*((zvel(p,q) - zvel(p,q-1))/delz &
                        + ((rvel(p+1,q-1) - rvel(p-1,q-1))/(2.0_DP*delr) + (rvel(p+1,q) - rvel(p-1,q))/(2.0_DP*delr))/2.0_DP)
                    diff_minus = mu*diff_minus
                    rhs_zmomentum(p,q) = rhs_zmomentum(p,q) + (diff_plus - diff_minus)/delz

                    ! Energy Equation
                    usign = (rvel(p,q)+rvel(p+1,q)+1.0e-10_DP)/abs((rvel(p,q)+rvel(p+1,q))+1.0e-10_DP)
                    Flux_plus = max(usign,0.0_DP)*(dens(p,q)*temp(p,q)*0.5_DP*(rvel(p,q)+rvel(p+1,q))) &
                        - min(usign,0.0_DP)*(dens(p+1,q)*temp(p+1,q)*0.5_DP*(rvel(p,q)+rvel(p+1,q)))
                    usign = (rvel(p,q)+rvel(p-1,q)+1.0e-10_DP)/abs((rvel(p,q)+rvel(p-1,q))+1.0e-10_DP)
                    Flux_minus = max(usign,0.0_DP)*(dens(p-1,q)*temp(p-1,q)*0.5_DP*(rvel(p,q)+rvel(p-1,q))) &
                        - min(usign,0.0_DP)*(dens(p,q)*temp(p,q)*0.5_DP*(rvel(p,q)+rvel(p-1,q)))
                    rhs_energy(p,q) = rhs_energy(p,q) - (Flux_plus - Flux_minus) / delr
                    
                    vsign = (zvel(p,q)+zvel(p,q+1)+1.0e-10_DP)/abs((zvel(p,q)+zvel(p,q+1))+1.0e-10_DP)
                    Flux_plus = max(vsign,0.0_DP)*(dens(p,q)*temp(p,q)*0.5_DP*(zvel(p,q)+zvel(p,q+1))) &
                        - min(vsign,0.0_DP)*(dens(p,q+1)*temp(p,q+1)*0.5_DP*(zvel(p,q)+zvel(p,q+1)))
                    vsign = (zvel(p,q)+zvel(p,q-1)+1.0e-10_DP)/abs((zvel(p,q)+zvel(p,q-1))+1.0e-10_DP)
                    Flux_minus = max(vsign,0.0_DP)*(dens(p,q-1)*temp(p,q-1)*0.5_DP*(zvel(p,q)+zvel(p,q-1))) &
                        - min(vsign,0.0_DP)*(dens(p,q)*temp(p,q)*0.5_DP*(zvel(p,q)+zvel(p,q-1)))
                    rhs_energy(p,q) = rhs_energy(p,q) - (Flux_plus - Flux_minus) / delz

                    rhs_energy(p,q) = rhs_energy(p,q) + lambda/Cp*(temp(p+1,q) - 2.0_DP*temp(p,q) + temp(p-1,q))/delr**2 &
                        + lambda/Cp*(temp(p,q+1) - 2.0_DP*temp(p,q) + temp(p,q-1))/delz**2

                    ! Update variables
                    dens_new(p,q) = dens(p,q) + rhs_dens(p,q)*delt
                    rvel_new(p,q) = (dens(p,q)*rvel(p,q) + rhs_rmomentum(p,q)*delt)/dens_new(p,q)
                    zvel_new(p,q) = (dens(p,q)*zvel(p,q) + rhs_zmomentum(p,q)*delt)/dens_new(p,q)
                    temp_new(p,q) = (dens(p,q)*temp(p,q) + rhs_energy(p,q)*delt)/dens_new(p,q)
                end do
            end do

            dens(1:NR,1:NZ) = dens_new
            rvel(1:NR,1:NZ) = rvel_new
            zvel(1:NR,1:NZ) = zvel_new
            temp(1:NR,1:NZ) = temp_new
            pressure(1:NR,1:NZ) = dens(1:NR,1:NZ)*R*temp(1:NR,1:NZ)

        end subroutine compressible_updatevecs
        subroutine incompressible_solvepoisson()
            implicit none

            integer :: p,q

            real(DP), dimension(0:NR+1,0:NZ+1) :: prev_press
            
            real(DP) :: error, error_tol
            real(DP) :: Flux_plus, Flux_minus

            real(DP), dimension(0:NR+1,0:NZ+1) :: dPdX, dPdY

            real(DP) :: A_sum
            real(DP) :: A_factor

            Hx_array(1:NR,1:NZ) = 0.0_DP
            Hy_array(1:NR,1:NZ) = 0.0_DP
            dPdY = 0.0_DP
            dPdX = 0.0_DP


            !!$OMP PARALLEL DO PRIVATE(p,q)
            do q = 1,NZ
                do p = 1,NR
                    ! X Momentum
                    Flux_plus = (0.5_DP*(rvel(p,q)+rvel(p+1,q)))**2
                    Flux_minus = (0.5_DP*(rvel(p,q)+rvel(p-1,q)))**2
                    Hx_array(p,q) = - (Flux_plus - Flux_minus) / delr
                    !Flux_plus = 0.5_DP*(dens(p,q)*rvel(p,q)*rvel(p,q)+dens(p+1,q)*rvel(p+1,q)*rvel(p+1,q))
                    !Flux_minus = 0.5_DP*(dens(p,q)*rvel(p,q)*rvel(p,q)+dens(p-1,q)*rvel(p-1,q)*rvel(p-1,q))
                    !Hx_array(p,q) = - (Flux_plus - Flux_minus) / delr
                    
                    
                    Flux_plus = (0.5_DP*(rvel(p,q)+rvel(p,q+1)))*(0.5_DP*(zvel(p,q)+zvel(p,q+1)))
                    Flux_minus = (0.5_DP*(rvel(p,q)+rvel(p,q-1)))*(0.5_DP*(zvel(p,q)+zvel(p,q-1)))
                    Hx_array(p,q) = Hx_array(p,q) - (Flux_plus - Flux_minus) / delz
                    
                    Hx_array(p,q) = Hx_array(p,q) + mu/dens(p,q)*(rvel(p+1,q) - 2.0_DP*rvel(p,q) + rvel(p-1,q))/delr**2
                    Hx_array(p,q) = Hx_array(p,q) + mu/dens(p,q)*(rvel(p,q+1) - 2.0_DP*rvel(p,q) + rvel(p,q-1))/delz**2

                    ! Y Momentum
                    Flux_plus = (0.5_DP*(rvel(p,q)+rvel(p+1,q)))*(0.5_DP*(zvel(p,q)+zvel(p+1,q)))
                    Flux_minus = (0.5_DP*(rvel(p,q)+rvel(p-1,q)))*(0.5_DP*(zvel(p,q)+zvel(p-1,q)))
                    Hy_array(p,q) = - (Flux_plus - Flux_minus) / delr

                    Flux_plus = (0.5_DP*(zvel(p,q)+zvel(p,q+1)))**2
                    Flux_minus = (0.5_DP*(zvel(p,q)+zvel(p,q-1)))**2
                    Hy_array(p,q) = Hy_array(p,q) - (Flux_plus - Flux_minus) / delz
                    
                    Hy_array(p,q) = Hy_array(p,q) + mu/dens(p,q)*(zvel(p+1,q) - 2.0_DP*zvel(p,q) + zvel(p-1,q))/delr**2
                    Hy_array(p,q) = Hy_array(p,q) + mu/dens(p,q)*(zvel(p,q+1) - 2.0_DP*zvel(p,q) + zvel(p,q-1))/delz**2
                end do
            end do
            !!$OMP END PARALLEL DO

            ! Axis (R=0) - H values already computed before this subroutine (lines 133-148)
            ! These are at indices (0, 1:NZ) which are NOT zeroed by line 556-557

            !print *, pressure
            ! point Jacobi iteration
            error_tol = 1.0e-7_DP
            error = 1.0_DP

            do while (error.ge.error_tol)
                prev_press = pressure
                dPdX(1:NR,1:NZ) = (pressure(2:NR+1, 1:NZ) - 2.0_DP*pressure(1:NR,1:NZ) + pressure(0:NR-1,1:NZ))/(2.0_DP*delr)
                dPdY(1:NR,1:NZ) = (pressure(1:NR,2:NZ+1) - 2.0_DP*pressure(1:NR,1:NZ) + pressure(1:NR,0:NZ-1))/(2.0_DP*delz)
                do q = 1,NZ
                    do p = 1,NR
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
             
            real(DP), dimension(NR,NZ) :: rhs_dens, rhs_rmomentum, rhs_zmomentum, rhs_energy

            real(DP), dimension(NR,NZ) :: rvel_new, zvel_new, dens_new, temp_new

            rhs_dens = 0.0_DP
            rhs_rmomentum = 0.0_DP
            rhs_zmomentum = 0.0_DP
            rhs_energy = 0.0_DP

            do q = 1,NZ
                do p = 1,NR
                    ! X Momentum
                    Flux_plus = (0.5_DP*(rvel(p,q)+rvel(p+1,q)))**2
                    Flux_minus = (0.5_DP*(rvel(p,q)+rvel(p-1,q)))**2
                    rhs_rmomentum(p,q) = rhs_rmomentum(p,q) - (Flux_plus - Flux_minus) / delr
                    
                    Flux_plus = (0.5_DP*(rvel(p,q)+rvel(p,q+1)))*(0.5_DP*(zvel(p,q)+zvel(p,q+1)))
                    Flux_minus = (0.5_DP*(rvel(p,q)+rvel(p,q-1)))*(0.5_DP*(zvel(p,q)+zvel(p,q-1)))
                    rhs_rmomentum(p,q) = rhs_rmomentum(p,q) - (Flux_plus - Flux_minus) / delz
                    
                    rhs_rmomentum(p,q) = rhs_rmomentum(p,q) - (pressure(p+1,q) - pressure(p-1,q))/dens(p,q)/(2.0_DP*delr)

                    rhs_rmomentum(p,q) = rhs_rmomentum(p,q) + mu/dens(p,q)*(rvel(p+1,q) - 2.0_DP*rvel(p,q) + rvel(p-1,q))/delr**2
                    rhs_rmomentum(p,q) = rhs_rmomentum(p,q) + mu/dens(p,q)*(rvel(p,q+1) - 2.0_DP*rvel(p,q) + rvel(p,q-1))/delz**2

                    ! Y Momentum
                    Flux_plus = (0.5_DP*(rvel(p,q)+rvel(p+1,q)))*(0.5_DP*(zvel(p,q)+zvel(p+1,q)))
                    Flux_minus = (0.5_DP*(rvel(p,q)+rvel(p-1,q)))*(0.5_DP*(zvel(p,q)+zvel(p-1,q)))
                    rhs_zmomentum(p,q) = rhs_zmomentum(p,q) - (Flux_plus - Flux_minus) / delr

                    Flux_plus = (0.5_DP*(zvel(p,q)+zvel(p,q+1)))**2
                    Flux_minus = (0.5_DP*(zvel(p,q)+zvel(p,q-1)))**2
                    rhs_zmomentum(p,q) = rhs_zmomentum(p,q) - (Flux_plus - Flux_minus) / delz
                    
                    rhs_zmomentum(p,q) = rhs_zmomentum(p,q) - (pressure(p,q+1) - pressure(p,q-1))/dens(p,q)/(2.0_DP*delz)

                    rhs_zmomentum(p,q) = rhs_zmomentum(p,q) + mu/dens(p,q)*(zvel(p+1,q) - 2.0_DP*zvel(p,q) + zvel(p-1,q))/delr**2
                    rhs_zmomentum(p,q) = rhs_zmomentum(p,q) + mu/dens(p,q)*(zvel(p,q+1) - 2.0_DP*zvel(p,q) + zvel(p,q-1))/delz**2

                    ! Update variables
                    rvel_new(p,q) = rvel(p,q) + rhs_rmomentum(p,q)*delt
                    zvel_new(p,q) = zvel(p,q) + rhs_zmomentum(p,q)*delt
                end do
            end do

            rvel(1:NR,1:NZ) = rvel_new
            zvel(1:NR,1:NZ) = zvel_new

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
    close(unit)

    deallocate(pressure)
    deallocate(temp)
    deallocate(rvel)
    deallocate(zvel)

end subroutine axisym_finalize

end module