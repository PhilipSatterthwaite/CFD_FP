program run_axisym
    use axisym
    use precision
    implicit none

    integer :: num_R
    integer :: num_Z
    real(DP) :: length_R
    real(DP) :: length_Z
    real(DP) :: del_time
    real(DP) :: end_time
    real(DP) :: cylinder_radius
    character(len=100) :: output_dir
    character(len=100) :: arg
    integer :: num_args


    !    gfortran precision.f90 axisym.f90 run_axisym.f90 -llapack -lopenblas -O3 -o axisym
    !gfortran precision.f90 axisym.f90 run_axisym.f90 -O3 -o axisym

    call get_command_argument(1,arg)
    read(arg,*) num_R

    call get_command_argument(2,arg)
    read(arg,*) num_Z

    call get_command_argument(3,arg)
    read(arg,*) length_R

    call get_command_argument(4,arg)
    read(arg,*) length_Z

    call get_command_argument(5,arg)
    read(arg,*) del_time

    call get_command_argument(6,arg)
    read(arg,*) end_time

    call get_command_argument(7,arg)
    output_dir = trim(arg)

    ! Optional 8th argument: cylinder radius (0 or not provided = no cylinder)
    num_args = command_argument_count()
    cylinder_radius = 0.0_DP
    if (num_args >= 8) then
        call get_command_argument(8,arg)
        read(arg,*) cylinder_radius
    end if

    if (cylinder_radius > 0.0_DP) then
        call axisym_initialize(num_R, num_Z, length_R, length_Z, cylinder_radius)
    else
        call axisym_initialize(num_R, num_Z, length_R, length_Z)
    end if
    call axisym_run(del_time, end_time)
    call axisym_finalize(output_dir)

end program run_axisym