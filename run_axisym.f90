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
    real(DP) :: vel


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

    call get_command_argument(8,arg)
    read(arg,*) cylinder_radius

    
    call get_command_argument(9,arg)
    read(arg,*) vel

    call axisym_initialize(num_R, num_Z, length_R, length_Z, cylinder_radius, vel)
   
    call axisym_run(del_time, end_time)
    call axisym_finalize(output_dir)

end program run_axisym