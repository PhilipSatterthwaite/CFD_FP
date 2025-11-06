program dropsolve
  use precision
  use string
  use dropparser
  implicit none


  integer :: infracs
  character(len=str_medium) :: input_name

    interface

     subroutine spherical_solve()
       use precision
     end subroutine spherical_solve

  end interface


  ! Get the name of the input file
  call commandline_getinputname(input_name)

  ! Initialize the parser
  call dropparser_init
  call dropparser_parsefile(input_name)

  call dropparser_getsize('Vaporizing species',infracs)
  call dropspecies_initialize(infracs/2)

  if (infracs/2.eq.1) then
      print *, "Initializing Droplet Code"
      call spherical_initialize
      print *, "Running Solve"
      call spherical_solve
      print *, "Finalizing Droplet Code"
      call spherical_finalize
  else
      print *, "Initializing Droplet Code"
      call sphericalmult_initialize
      print *, "Running Solve"
      call sphericalmult_solve
      print *, "Finalizing Droplet Code"
      call sphericalmult_finalize
  end if
  ! Read input file: ----------------------------------------------
  ! Polynomial relations:
  !   density
  !   heat capacity
  !   conductivity
  ! Initial conditions:
  !   radius
  !   temperature
  !   number grid points
  !   output folder location(s)
  !   use_chemistry
  !   other PDRs inputs

  ! Framework to read/write to output files, and generate pdrs input files and run pdrs
  
  ! Run iterative loop around everything using CVODE (or probably just simple explicit scheme)-----------------------------------
  !   computerhs for density, temperature, and species

end program dropsolve
