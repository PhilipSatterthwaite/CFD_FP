module axisym
    use precision
    implicit none
    real(DP), dimension(:,:), pointer :: rvel
    real(DP), dimension(:,:), pointer :: zvel
    real(DP), dimension(:,:), pointer :: pressure
    real(DP), dimension(:,:), pointer :: dens
    real(DP), dimension(:,:), pointer :: temp
    real(DP), dimension(:), pointer :: rad_vec

    real(DP) :: wall_temp = 300.0_DP
    real(DP), dimension(2) :: wall_vel = (/1.0_DP, 0.0_DP/)

    real(DP), parameter :: R = 287.0_DP

    real(DP), parameter :: pressure_init = 100000.0_DP
    real(DP), parameter :: pressure_amb = 100000.0_DP
    real(DP), parameter :: temp_init = 300.0_DP
    real(DP), parameter :: inlet_vel = 1.0_DP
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
        CFL = (max_vel + a_0)/delr*delt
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

            ! ========== AXIS (R=0) - SYMMETRY ==========
            rvel(0, :) = 0.0_DP                    ! No radial velocity (symmetry)
            zvel(0, :) = zvel(1, :)                ! Zero gradient (symmetry)
            pressure(0, :) = pressure(1, :)        ! Zero gradient (symmetry)
            temp(0, :) = temp(1, :)                ! Zero gradient (symmetry)
            dens(0, :) = pressure(0,:)/(R*temp(0,:))  ! Enforce EOS

            ! ========== INLET (Z=0) - SUBSONIC INFLOW ==========
            ! Specify: u_r, u_z, T; Extrapolate: p
            rvel(:, 0) = 0.0_DP                    ! No radial velocity at inlet
            zvel(:, 0) = inlet_vel                 ! Specify axial velocity
            temp(:, 0) = inlet_temp                ! Specify temperature
            pressure(:, 0) = pressure(:, 1)        ! Extrapolate pressure from interior
            dens(:, 0) = pressure(:,0)/(R*temp(:,0))  ! Enforce EOS

            ! ========== AXIAL OUTFLOW (Z=NZ+1) - SUBSONIC OUTFLOW ==========
            ! Specify: p; Extrapolate: u_r, u_z, T
            rvel(:, NZ+1) = rvel(:, NZ)            ! Extrapolate radial velocity
            zvel(:, NZ+1) = zvel(:, NZ)            ! Extrapolate axial velocity
            temp(:, NZ+1) = temp(:, NZ)            ! Extrapolate temperature
            pressure(:, NZ+1) = pressure_amb       ! Specify ambient pressure
            dens(:, NZ+1) = pressure(:,NZ+1)/(R*temp(:,NZ+1))  ! Enforce EOS

            ! ========== RADIAL OUTFLOW (R=NR+1) - FREE OUTFLOW ==========
            ! Specify: p; Extrapolate: u_r, u_z, T
            rvel(NR+1, :) = rvel(NR, :)            ! Extrapolate radial velocity
            zvel(NR+1, :) = zvel(NR, :)            ! Extrapolate axial velocity
            temp(NR+1, :) = temp(NR, :)            ! Extrapolate temperature
            pressure(NR+1, :) = pressure_amb       ! Specify ambient pressure
            dens(NR+1, :) = pressure(NR+1,:)/(R*temp(NR+1,:))  ! Enforce EOS

            call axisym_updatevecs()
            time = time + delt

        end do

        return
        contains 
        subroutine axisym_updatevecs()
            implicit none

            real(DP), dimension(NR,NZ) :: rhs_dens, rhs_rmomentum, rhs_zmomentum, rhs_energy

            integer :: p,q
            real(DP) :: Flux_minus, Flux_plus, u_face, w_face, r_face

            real(DP), dimension(NR,NZ) :: dens_new, temp_new
            real(DP), dimension(NR,NZ) :: rvel_new
            real(DP), dimension(NR,NZ) :: zvel_new

            rhs_dens = 0.0_DP
            rhs_rmomentum = 0.0_DP
            rhs_zmomentum = 0.0_DP
            rhs_energy = 0.0_DP

            do q = 1,NZ
                do p = 1,NR
                    ! Continuity with upwinding
                    ! Flux at face p+1/2 (between p and p+1)
                    r_face = rad_vec(p)
                    u_face = rvel(p,q)
                    if (u_face > 0.0_DP) then
                        Flux_plus = u_face * r_face * dens(p,q)
                    else
                        Flux_plus = u_face * r_face * dens(p+1,q)
                    end if

                    ! Flux at face p-1/2 (between p-1 and p)
                    r_face = rad_vec(p-1)
                    u_face = rvel(p-1,q)
                    if (u_face > 0.0_DP) then
                        Flux_minus = u_face * r_face * dens(p-1,q)
                    else
                        Flux_minus = u_face * r_face * dens(p,q)
                    end if
                    rhs_dens(p,q) = rhs_dens(p,q) - 2.0_DP/(rad_vec(p)+rad_vec(p-1))*(Flux_plus - Flux_minus)/delr

                    w_face = zvel(p,q)
                    if (w_face > 0.0_DP) then
                        Flux_plus = w_face * dens(p,q)
                    else
                        Flux_plus = w_face * dens(p,q+1)
                    end if

                    w_face = zvel(p,q-1)
                    if (w_face > 0.0_DP) then
                        Flux_minus = w_face * dens(p,q-1)
                    else
                        Flux_minus = w_face * dens(p,q)
                    end if
                    rhs_dens(p,q) = rhs_dens(p,q) - (Flux_plus - Flux_minus)/delz

                    ! Update density
                    dens_new(p,q) = dens(p,q) + rhs_dens(p,q)*delt


                    ! R Momentum - conservative form with upwinding
                    r_face = rad_vec(p) + 0.5_DP*delr
                    u_face = 0.5_DP * (rvel(p,q) + rvel(p+1,q))
                    if (u_face > 0.0_DP) then
                        Flux_plus = u_face * r_face * dens(p+1,q) * rvel(p,q)
                    else
                        Flux_plus = u_face * r_face * dens(p+1,q) * rvel(p+1,q)
                    end if

                    r_face = rad_vec(p) - 0.5_DP*delr
                    u_face = 0.5_DP * (rvel(p-1,q) + rvel(p,q))
                    if (u_face > 0.0_DP) then
                        Flux_minus = u_face * r_face * dens(p,q) * rvel(p-1,q)
                    else
                        Flux_minus = u_face * r_face * dens(p,q) * rvel(p,q)
                    end if
                    rhs_rmomentum(p,q) = rhs_rmomentum(p,q) - 1.0_DP/rad_vec(p)*(Flux_plus - Flux_minus) / delr

                    ! Pressure gradient
                    rhs_rmomentum(p,q) = rhs_rmomentum(p,q) - (pressure(p+1,q) - pressure(p,q))/(delr)

                    w_face = 0.5_DP * (zvel(p,q) + zvel(p+1,q))
                    if (w_face > 0.0_DP) then
                        Flux_plus = w_face * 0.5_DP*(dens(p,q) + dens(p+1,q)) * rvel(p,q)
                    else
                        Flux_plus = w_face * 0.5_DP*(dens(p,q+1) + dens(p+1,q+1)) * rvel(p,q+1)
                    end if

                    w_face = 0.5_DP * (zvel(p,q-1) + zvel(p+1,q-1))
                    if (w_face > 0.0_DP) then
                        Flux_minus = w_face * 0.5_DP*(dens(p,q-1) + dens(p+1,q-1)) * rvel(p,q-1)
                    else
                        Flux_minus = w_face * 0.5_DP*(dens(p,q) + dens(p+1,q)) * rvel(p,q)
                    end if
                    rhs_rmomentum(p,q) = rhs_rmomentum(p,q) - (Flux_plus - Flux_minus) / delz

                    Flux_plus = (rad_vec(p)+0.5_DP*delr)*(rvel(p+1,q) - rvel(p,q))/delr
                    Flux_minus = (rad_vec(p)-0.5_DP*delr)*(rvel(p,q) - rvel(p-1,q))/delr
                    rhs_rmomentum(p,q) = rhs_rmomentum(p,q) + mu*&
                        (1.0_DP/rad_vec(p)*(Flux_plus - Flux_minus)/delr - rvel(p,q)/rad_vec(p)**2 + &
                        (rvel(p,q+1) - 2.0_DP*rvel(p,q) + rvel(p,q-1))/delz**2)

                    Flux_plus = 1.0_DP/(rad_vec(p)+0.5_DP*delr)*(rad_vec(p+1)*rvel(p+1,q) - rad_vec(p)*rvel(p,q))/delr &
                        + (zvel(p+1,q) - zvel(p+1,q-1))/delz
                    Flux_minus = 1.0_DP/(rad_vec(p)-0.5_DP*delr)*(rad_vec(p)*rvel(p,q) - rad_vec(p-1)*rvel(p-1,q))/delr &
                        + (zvel(p,q) - zvel(p,q-1))/delz
                    rhs_rmomentum(p,q) = rhs_rmomentum(p,q) + mu/3.0_DP*(Flux_plus - Flux_minus)/delr
                    
                    ! Update rvel
                    rvel_new(p,q) = (dens(p,q)*rvel(p,q) + rhs_rmomentum(p,q)*delt)/dens_new(p,q) !(0.5_DP*(dens_new(p,q)+dens_new(p+1,q)))

                    ! Z Momentum - conservative form with upwinding
                    r_face = rad_vec(p)
                    u_face = 0.5_DP * (rvel(p,q) + rvel(p,q+1))
                    if (u_face > 0.0_DP) then
                        Flux_plus = u_face * r_face * 0.5_DP*(dens(p,q) + dens(p,q+1)) * zvel(p,q)
                    else
                        Flux_plus = u_face * r_face * 0.5_DP*(dens(p+1,q) + dens(p+1,q+1)) * zvel(p+1,q)
                    end if

                    r_face = rad_vec(p-1)
                    u_face = 0.5_DP * (rvel(p-1,q) + rvel(p-1,q+1))
                    if (u_face > 0.0_DP) then
                        Flux_minus = u_face * r_face * 0.5_DP*(dens(p-1,q) + dens(p-1,q+1)) * zvel(p-1,q)
                    else
                        Flux_minus = u_face * r_face * 0.5_DP*(dens(p,q) + dens(p,q+1)) * zvel(p,q)
                    end if
                    rhs_zmomentum(p,q) = rhs_zmomentum(p,q) - 1.0_DP/rad_vec(p)*(Flux_plus - Flux_minus) / delr

                    w_face = 0.5_DP * (zvel(p,q) + zvel(p,q+1))
                    if (w_face > 0.0_DP) then
                        Flux_plus = w_face * dens(p,q+1) * zvel(p,q)
                    else
                        Flux_plus = w_face * dens(p,q+1) * zvel(p,q+1)
                    end if

                    w_face = 0.5_DP * (zvel(p,q-1) + zvel(p,q))
                    if (w_face > 0.0_DP) then
                        Flux_minus = w_face * dens(p,q) * zvel(p,q-1)
                    else
                        Flux_minus = w_face * dens(p,q) * zvel(p,q)
                    end if
                    rhs_zmomentum(p,q) = rhs_zmomentum(p,q) - (Flux_plus - Flux_minus) / delz

                    ! Pressure gradient
                    rhs_zmomentum(p,q) = rhs_zmomentum(p,q) - (pressure(p,q+1) - pressure(p,q))/(delz)

                    Flux_plus = rad_vec(p)*(zvel(p+1,q) - zvel(p,q))/delr
                    Flux_minus = rad_vec(p-1)*(zvel(p,q) - zvel(p-1,q))/delr
                    rhs_zmomentum(p,q) = rhs_zmomentum(p,q) + mu*&
                        (1.0_DP/(rad_vec(p)-0.5_DP*delr)*(Flux_plus - Flux_minus)/delr + &
                        (zvel(p,q+1) - 2.0_DP*zvel(p,q) + zvel(p,q-1))/delz**2)

                    Flux_plus = 1.0_DP/(rad_vec(p)-0.5_DP*delr)* &
                        (rad_vec(p)*rvel(p,q+1) - rad_vec(p-1)*rvel(p-1,q+1))/delr &
                        + (zvel(p,q+1) - zvel(p,q))/delz
                    Flux_minus = 1.0_DP/(rad_vec(p)-0.5_DP*delr)* &
                        (rad_vec(p)*rvel(p,q) - rad_vec(p-1)*rvel(p-1,q))/delr &
                        + (zvel(p,q) - zvel(p,q-1))/delz
                    rhs_zmomentum(p,q) = rhs_zmomentum(p,q) + mu/3.0_DP*(Flux_plus - Flux_minus)/delz
                    
                    ! Update zvel
                    zvel_new(p,q) = (dens(p,q)*zvel(p,q) + rhs_zmomentum(p,q)*delt)/dens_new(p,q) !(0.5_DP*(dens_new(p,q)+dens_new(p,q+1)))

                    ! Energy (ρCpT) - conservative form with upwinding
                    r_face = rad_vec(p)
                    u_face = rvel(p,q)
                    if (u_face > 0.0_DP) then
                        Flux_plus = u_face * r_face * dens(p,q) * temp(p,q)
                    else
                        Flux_plus = u_face * r_face * dens(p+1,q) * temp(p+1,q)
                    end if

                    r_face = rad_vec(p-1)
                    u_face = rvel(p-1,q)
                    if (u_face > 0.0_DP) then
                        Flux_minus = u_face * r_face * dens(p-1,q) * temp(p-1,q)
                    else
                        Flux_minus = u_face * r_face * dens(p,q) * temp(p,q)
                    end if
                    rhs_energy(p,q) = rhs_energy(p,q) - 1.0_DP/(rad_vec(p)-0.5_DP*delr)*Cp*(Flux_plus - Flux_minus) / delr

                    w_face = zvel(p,q)
                    if (w_face > 0.0_DP) then
                        Flux_plus = w_face * dens(p,q) * temp(p,q)
                    else
                        Flux_plus = w_face * dens(p,q+1) * temp(p,q+1)
                    end if

                    w_face = zvel(p,q-1)
                    if (w_face > 0.0_DP) then
                        Flux_minus = w_face * dens(p,q-1) * temp(p,q-1)
                    else
                        Flux_minus = w_face * dens(p,q) * temp(p,q)
                    end if
                    rhs_energy(p,q) = rhs_energy(p,q) - Cp*(Flux_plus - Flux_minus) / delz

                    Flux_plus = rad_vec(p)*(temp(p+1,q) - temp(p,q))/delr
                    Flux_minus = rad_vec(p-1)*(temp(p,q) - temp(p-1,q))/delr
                    rhs_energy(p,q) = rhs_energy(p,q) + lambda*&
                        (1.0_DP/(rad_vec(p)-0.5_DP*delr)*(Flux_plus - Flux_minus)/delr + &
                        (temp(p,q+1) - 2.0_DP*temp(p,q) + temp(p,q-1))/delz**2)

                    ! Update temperature
                    temp_new(p,q) = (dens(p,q)*Cp*temp(p,q) + rhs_energy(p,q)*delt)/(dens_new(p,q)*Cp)
                end do
            end do

            !print *, "print vals"
            !print *, zvel(1:NR,NZ-1)
            !print *, zvel(1:NR,NZ)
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