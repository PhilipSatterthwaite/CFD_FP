module spherical
   use precision
   use dropspecies
   use dropstring
   implicit none
 
   ! Temperature
   real(WP), dimension(:), pointer :: temperature
   
   ! Velocity
   real(WP), dimension(:), pointer :: velocity

   ! Physical parameters
   real(WP), dimension(:), pointer :: dens_array, cond_array, cp_array

   ! Droplet varying parameters
   real(WP) :: time
   real(WP) :: radius
   real(WP) :: mdot
   real(WP), dimension(:), pointer :: mdot_vec
   real(WP) :: qdot


   ! Initial & modeling parameters
   character(len=str_medium), dimension(:), pointer :: vap_species
   real(WP), dimension(:), pointer :: vap_molfracs
   real(WP), dimension(:,:), pointer :: vap_massfracs
   character(len=str_medium) :: project_dir
   character(len=str_medium) :: drop_type

   character(len=str_medium) :: start_profile

   logical :: use_fugacity
   real(WP) :: init_rad
   real(WP) :: init_temp
   logical :: use_ignition
   real(WP) :: ignition_temp
   real(WP) :: ignition_time

   ! Solution grid
   real(WP), dimension(:), pointer :: beta
   real(WP) :: delB

   ! Number of grid points
   integer :: NB
 
   ! Output
   logical :: verbose
   integer :: timestep



   real(WP) :: delt_glob, dt_temp


   ! KINSOL variables
   integer(8), dimension(25) :: iout
   real(WP), dimension(10) :: rout
   real(WP), dimension(:), pointer :: yscale, fscale
   integer :: kinerr
   integer :: key, globalstrat,sptype

   contains
 
   subroutine spherical_generategrid
     use dropparser
     implicit none
 
     integer :: p

     beta(1) = 0.0_WP
     do p=2,NB-1
        beta(p) = 1.0_WP*real(p-1,WP)/real(NB-1,WP)
     end do
     beta(NB) = 1.0_WP
     delB = beta(NB) - beta(NB-1)

     return
   end subroutine spherical_generategrid

   subroutine spherical_readfile()
     use string
     use dropparser
     use fileio
     implicit none
 
     integer :: p,s
     character(len=str_long) :: line, header
     character(len=str_medium) :: filename
     integer :: ifile,ierr
     integer :: ncols
     logical :: exists

     real(WP) :: dummy_rl
     character(len=str_long) :: dummy_st

     filename = trim(project_dir) // "/output.Y"

     ifile = iopen()
     open(ifile,file=filename,form="formatted",iostat=ierr)
     read(ifile,'(a)') header
     ncols = len_trim(header) / 20
     if (ncols .ne. NB+4) then
        stop "Error: project and input have different spatial resolution"
     end if

     do
        read(ifile,'(a)',iostat=ierr) line
        if (ierr .ne. 0) exit
        if (len_trim(line) == 0) exit
         read(line,*) time, radius, mdot, qdot, (temperature(p), p = 1, NB)
         do s = 1, nvap_specs
            read(ifile,'(a)', iostat=ierr) line
            if (ierr.ne. 0.or. len_trim(line) == 0) then
               print *, "Error reading input file"
            end if
            read(line,*) dummy_st, dummy_rl, (vap_massfracs(s,p), p = 1, NB)
         end do
         timestep = timestep + 1
     end do
     close(ifile)
     call iclose(ifile)

     call spherical_findstartprof

     return
   end subroutine spherical_readfile

   subroutine spherical_findstartprof
      use dropparser
      implicit none

     character(len=str_medium) :: pdrs_file
     logical :: exists

      pdrs_file = trim(project_dir) // "/PDRs_runs/" // trim(dropint2str(timestep-1)) // ".Y"
      inquire(file=trim(pdrs_file), exist=exists)
      if (exists) then
         start_profile = pdrs_file
      else
         print *, "Last profile not found: reverting to initial start profile."
         call dropparser_read('Start profile',start_profile)
      end if
   end subroutine spherical_findstartprof

   subroutine spherical_computerhs(rhs, vel_, temp_next_, Y_next)
     implicit none
 
     real(WP), dimension((2+nvap_specs),NB), intent(out) :: rhs
     real(WP), dimension(NB), intent(in) :: vel_
     real(WP), dimension(NB), intent(in) :: temp_next_
     real(WP), dimension(nvap_specs,NB), intent(in) :: Y_next

     real(WP), dimension(nvap_specs,0:NB+1) :: Y_full
     real(WP), dimension(0:NB+1) :: temp_next     

     real(WP) :: dR_dt
     integer :: p, s
     real(WP), dimension(0:NB+1) :: dens_next, cond_next, cp_next, D_next
     real(WP), dimension(nvap_specs,0:NB+1) :: lewis_nums
     real(WP), dimension(NB) :: vel

     real(WP) :: geo_adv, flow_adv, diff_coeff, diff_flux_p, diff_flux_m
     real(WP) :: int1, int2
     real(WP) :: cp_spec

     vel = vel_
     temp_next(1:NB) = temp_next_

     !if (nvap_specs.eq.1) then
     !    Y_full = 1.0_WP
     !else
     !   do p = 1,NB
      !      Y_full(1:nvap_specs-1,p) = Y_next(:,p)
      !      Y_full(nvap_specs,p) = 1.0_WP - sum(Y_next(:,p))
     !   end do
     !end if
     if (nvap_specs.eq.1) then
         Y_full = 1.0_WP
     else
         Y_full(:,1:NB) = Y_next(:,:)
     end if
     ! Temperature ghost points
     !cond_next(1)*(temp_next(2)-temp_ghost(1))/(2.0_WP*delB*radius) = 0
     !cond_next(NB)*(temp_ghost(2) - temp_next(NB-1))/(2.0_WP*delB*radius) = qdot
      call dropmixture_computedensity(Y_full(:,NB),temp_next(NB),dens_next(NB))
      call dropmixture_computeconductivity(Y_full(:,NB),temp_next(NB),cond_next(NB))
      call dropmixture_computeheatcapacity(Y_full(:,NB),temp_next(NB),cp_next(NB))
      D_next(NB) = cond_next(NB) / (dens_next(NB)*cp_next(NB))
      lewis_nums(:,NB) = 1.0_WP
     
     temp_next(0) = temp_next(2)
     temp_next(NB+1) = temp_next(NB-1) + qdot/cond_next(NB)*(2.0_WP*delB*radius)

     ! Mass fraction ghost points
     Y_full(:,0) = Y_full(:,2)
     !mdot_vec(s)/(4.0_WP*pi*radius**2) = mdot*Y_full(s,NB)/(4.0_WP*pi*radius**2)-(Y_full(s,NB+1) - Y_full(s,NB-1))/(2.0_WP*radius*beta)*dens_next(NB)*D_next(NB)
     !(mdot*Y_full(s,NB) - mdot_vec(s))/(4.0_WP*pi*radius**2)*(2.0_WP*radius*beta)/(dens_next(NB)*D_next(NB)) = (Y_full(s,NB+1) - Y_full(s,NB-1))
     !(mdot*Y_full(s,NB) - mdot_vec(s))/(2.0_WP*pi*radius)*(beta)/(dens_next(NB)*D_next(NB)) = (Y_full(s,NB+1) - Y_full(s,NB-1))
     do s = 1,nvap_specs
        Y_full(s,NB+1) = Y_full(s,NB-1) + delB*lewis_nums(s,NB)/ &
           (2.0_WP*pi*radius*dens_next(NB)*D_next(NB))*(mdot*Y_full(s,NB)-mdot_vec(s))
        Y_full(s,NB+1) = max(Y_full(s,NB+1),0.0_WP)
     end do

     do p=0,NB+1
        call dropmixture_computedensity(Y_full(:,p),temp_next(p),dens_next(p))
        call dropmixture_computeconductivity(Y_full(:,p),temp_next(p),cond_next(p))
        call dropmixture_computeheatcapacity(Y_full(:,p),temp_next(p),cp_next(p))
        D_next(p) = cond_next(p) / (dens_next(p)*cp_next(p))
        lewis_nums(:,p) = 1.0_WP
     end do

   ! Compute Surface regression rate (boundary velocity)
    int1 = 0.0_WP
    int2 = 0.0_WP
    do p = 2,NB-1
      int1 = int1 + (beta(p)**2*(dens_next(p)-dens_array(p))/dt_temp)*delB
      int2 = int2 + (beta(p)**3*(dens_next(p+1)-dens_next(p-1))/2.0_WP)
    end do
    int1 = int1 + (beta(1)**2*(dens_next(1)-dens_array(1))/dt_temp)*delB
    int1 = int1 + (beta(NB)**2*(dens_next(NB)-dens_array(NB))/dt_temp)*delB
    int2 = int2 + (beta(1)**3*(dens_next(2)-dens_next(1)))
    int2 = int2 + (beta(NB)**3*(dens_next(NB)-dens_next(NB-1)))

    dR_dt = ((-mdot - 4.0_WP*pi*radius**3*int1) / &
      (4.0_WP*pi*radius**2*(dens_array(NB) - int2)))

     rhs = 0.0_WP
     
     !!$OMP PARALLEL DO PRIVATE(p,geo_adv, flow_adv, diff_coeff, diff_flux_p, diff_flux_m,cp_spec)
     do p=1,NB
        geo_adv = - beta(p)/radius*dR_dt
        flow_adv = 1.0_WP/(beta(p)**2*radius)
        diff_coeff = 1.0_WP/(beta(p)*radius)**2

        ! Continuity Equation ----------------------------------------------------------
        if (p.eq.1) then
            rhs(1,p) = vel(1)
        else if (p.eq.NB) then
            rhs(1,p) =  vel(NB) + dR_dt
        else
            ! Temporal term
            rhs(1,p) = (dens_next(p) - dens_array(p))/dt_temp

            ! Gemoetric advection
            rhs(1,p) = rhs(1,p) + max(geo_adv,0.0_WP)*(dens_next(p)-dens_next(p-1))/delB
            rhs(1,p) = rhs(1,p) + min(geo_adv,0.0_WP)*(dens_next(p+1)-dens_next(p))/delB

            ! Flow advection
            rhs(1,p) = rhs(1,p) + max(flow_adv,0.0_WP)*(beta(p)**2*dens_next(p)*vel(p) &
                  - beta(p-1)**2*dens_next(p-1)*vel(p-1))/delB
            rhs(1,p) = rhs(1,p) + min(flow_adv,0.0_WP)*(beta(p+1)**2*dens_next(p+1)*vel(p+1) &
                  - beta(p)**2*dens_next(p)*vel(p))/delB
        end if

        ! Temperature Equation ----------------------------------------------------------
        ! Temporal term
        rhs(2,p) = (temp_next(p) - temperature(p))/dt_temp

        ! Geometric advection + Flow advection
        rhs(2,p) = rhs(2,p) + max(geo_adv + vel(p)/radius,0.0_WP)*(temp_next(p) - temp_next(p-1))/delB
        rhs(2,p) = rhs(2,p) + min(geo_adv + vel(p)/radius,0.0_WP)*(temp_next(p+1) - temp_next(p))/delB

        !print *, max(geo_adv + vel(p)/radius,0.0_WP)*(temp_next(p) - temp_next(p-1))/delB

        ! Thermal Diffusion
        if (p.eq.1) then
            !rhs(2,p) = (temp_next(2) - temp_next(1))/delB
            diff_flux_p = (cond_next(p+1)+ cond_next(p))/2.0_WP*(temp_next(p+1)-temp_next(p))/delB
            diff_flux_m = (cond_next(p-1)+ cond_next(p))/2.0_WP*(temp_next(p)-temp_next(p-1))/delB
            rhs(2,p) = rhs(2,p) - 1.0_WP/radius**2*(diff_flux_p - diff_flux_m)/(delB)/(cp_next(p)*dens_next(p))
        else if (p.eq.NB) then
            diff_flux_p = (cond_next(p+1)+ cond_next(p))/2.0_WP*(temp_next(p+1)-temp_next(p))/delB
            diff_flux_m = (cond_next(p-1)+ cond_next(p))/2.0_WP*(temp_next(p)-temp_next(p-1))/delB
            rhs(2,p) = rhs(2,p) - diff_coeff*2.0_WP*beta(p)*cond_next(p)*(temp_next(p+1)-temp_next(p-1))&
               /(2.0_WP*delB)/(cp_next(p)*dens_next(p))
            rhs(2,p) = rhs(2,p) - beta(p)**2*diff_coeff*(diff_flux_p - diff_flux_m)/(delB)/(cp_next(p)*dens_next(p))
        else
            diff_flux_p = (beta(p+1)**2*cond_next(p+1) &
               + beta(p)**2*cond_next(p))/2.0_WP*(temp_next(p+1)-temp_next(p))/delB
            diff_flux_m = (beta(p-1)**2*cond_next(p-1) &
               + beta(p)**2*cond_next(p))/2.0_WP*(temp_next(p)-temp_next(p-1))/delB
            rhs(2,p) = rhs(2,p) - diff_coeff*(diff_flux_p - diff_flux_m)/delB/(cp_next(p)*dens_next(p))
        end if

        ! Multicomponent term
         do s = 1,nvap_specs
            call dropspecies_computeheatcapacity(s,temp_next(p),cp_spec)
            rhs(2,p) = rhs(2,p) - cp_spec/cp_array(p)*D_next(p)/lewis_nums(s,p)/radius**2 &
               *(Y_full(s,p+1)-Y_full(s,p-1))*(temp_next(p+1)-temp_next(p-1))/(2.0_WP*delB)**2
         end do

        ! Species Equation ----------------------------------------------------------
        do s = 1,(nvap_specs)
            ! Temporal term
            rhs(2+s,p) = (Y_full(s,p) - vap_massfracs(s,p))/dt_temp

            ! Geometric advection + Flow advection
            rhs(2+s,p) = rhs(2+s,p) + max(geo_adv + vel(p)/radius,0.0_WP)*(Y_full(s,p) - Y_full(s,p-1))/delB
            rhs(2+s,p) = rhs(2+s,p) + min(geo_adv + vel(p)/radius,0.0_WP)*(Y_full(s,p+1) - Y_full(s,p))/delB
         
            ! Diffusion
            if (p.eq.1) then
                  !rhs(2+s,p) = (Y_full(s,2) - Y_full(s,1))/delB
                  diff_flux_p = (dens_next(p+1)*D_next(p+1) + dens_next(p)*D_next(p))/2.0_WP*(Y_full(s,p+1)-Y_full(s,p))/delB
                  diff_flux_m = (dens_next(p-1)*D_next(p-1) + dens_next(p)*D_next(p))/2.0_WP*(Y_full(s,p)-Y_full(s,p-1))/delB
                  rhs(2+s,p) = rhs(2+s,p) - 1.0_WP/radius**2*(diff_flux_p - diff_flux_m)/(delB)/dens_next(p)
            else if (p.eq.NB) then
                  diff_flux_p = (dens_next(p+1)*D_next(p+1) + dens_next(p)*D_next(p))/2.0_WP*(Y_full(s,p+1)-Y_full(s,p))/delB
                  diff_flux_m = (dens_next(p-1)*D_next(p-1) + dens_next(p)*D_next(p))/2.0_WP*(Y_full(s,p)-Y_full(s,p-1))/delB
                  rhs(2+s,p) = rhs(2+s,p) - diff_coeff*2.0_WP*beta(p)*dens_next(p)*D_next(p)*(Y_full(s,p+1)-Y_full(s,p-1))&
                      /(2.0_WP*delB)/dens_next(p)
                  rhs(2+s,p) = rhs(2+s,p) - beta(p)**2*diff_coeff*(diff_flux_p - diff_flux_m)/(delB)/dens_next(p)
            else
                  diff_flux_p = (beta(p+1)**2*dens_next(p+1)*D_next(p+1)+ beta(p)**2*dens_next(p)*D_next(p)) &
                     /2.0_WP*(Y_full(s,p+1)-Y_full(s,p))/delB
                  diff_flux_m = (beta(p-1)**2*dens_next(p-1)*D_next(p-1)+ beta(p)**2*dens_next(p)*D_next(p)) &
                     /2.0_WP*(Y_full(s,p)-Y_full(s,p-1))/delB
                  rhs(2+s,p) = rhs(2+s,p) - diff_coeff*(diff_flux_p - diff_flux_m)/delB/dens_next(p)
            end if
        end do
     end do
     !!$OMP END PARALLEL DO

     if (time.gt.8.1_WP) then
        print *, dR_dt, temp_next(NB+1), Y_full(:,NB+1)
        do p = 1,NB
            print *, p, vel(p), temp_next(p), Y_full(:,p)
            print *, p, rhs(:,p+1)
        end do
     end if

     return
   end subroutine spherical_computerhs
 
   subroutine spherical_updatethermprops()
      implicit none

      integer :: p
      !$OMP PARALLEL DO PRIVATE(p)
      do p=1,NB
          call dropmixture_computedensity(vap_massfracs(:,p),temperature(p),dens_array(p))
          call dropmixture_computeconductivity(vap_massfracs(:,p),temperature(p),cond_array(p))
          call dropmixture_computeheatcapacity(vap_massfracs(:,p),temperature(p),cp_array(p))
      end do
      !$OMP END PARALLEL DO
   end subroutine spherical_updatethermprops
 end module spherical
 
 
 subroutine spherical_initialize
   use spherical
   use dropparser
   use sundials
   implicit none

   integer :: infracs
   character(len=str_medium), dimension(:), pointer :: list_infracs
   integer :: s
   real(WP) :: tmp_massfrac
   procedure(FKFUN_INTERFACE) :: spherical_FKFUN

   ! PULL CHANGING/INITIAL VARIABLES
   call dropparser_read('Drop type', drop_type, 'DLM')
   call dropparser_read('Use fugacity', use_fugacity, .false.)
   call dropparser_read('Droplet grid points', NB)

   allocate(beta(NB))
   call spherical_generategrid

   call dropparser_read('Time step', delt_glob)
   call dropparser_read('Initial radius', init_rad)
   call dropparser_read('Initial temperature', init_temp)
   call dropparser_read('Use ignition', use_ignition, .false.)
   if (use_ignition) then
      call dropparser_read('Ignition temperature', ignition_temp)
      call dropparser_read('Ignition time', ignition_time)
   end if

   ! Allocate vaporizing species array
   call dropparser_getsize('Vaporizing species',infracs)
   call dropspecies_initialize(infracs/2)
   allocate(vap_species(nvap_specs))
   allocate(vap_massfracs(nvap_specs,NB))
   allocate(vap_molfracs(nvap_specs))
   allocate(list_infracs(infracs))
   call dropparser_read('Vaporizing species',list_infracs)
   do s=1,nvap_specs
      read(list_infracs(2*s-1),*) vap_species(s)
      read(list_infracs(2*s  ),*) tmp_massfrac
      vap_massfracs(s,:) = tmp_massfrac
   end do
   deallocate(list_infracs)
   allocate(mdot_vec(nvap_specs))


   ! Default to start values
   allocate(velocity(NB))
   allocate(temperature(NB))
   velocity = 1.0e-6_WP
   temperature = init_temp
   timestep = 0
   time = 0.0_WP
   radius = init_rad

   ! Set up project, read input file if present
   call dropparser_read('Project directory', project_dir)
   call spherical_projectsetup()

   ! Set thermo properties
   allocate(dens_array(NB))
   allocate(cond_array(NB))
   allocate(cp_array(NB))
   call spherical_updatethermprops

 
  ! Initialize NVECTOR
    key = 3 ! KINSOL
    sptype = 0 ! Sparse matrix in CSC format
    call FNVINITS(key, int((2+nvap_specs)*NB,8), kinerr)

    ! Initialized dense direct
    call FSUNDENSEMATINIT(key, int((2+nvap_specs)*NB,8), int((2+nvap_specs)*NB,8), kinerr)
    call FSUNDENSELINSOLINIT(key,kinerr)

    ! Initialize GMRES
    !call FSUNSPGMRINIT(key, 0, 0, kinerr)

    ! Initialize KINSOL
    call FKINCREATE(kinerr)
   
    ! Set KINSOL options
    globalstrat = 1 ! Variable lambda
    globalstrat = 0 ! Full newton iteration
    !globalstrat = 2 ! Dogleg

    ! Allocate memory for the KINSOL scalings
    allocate(yscale((2+nvap_specs)*NB))
    allocate(fscale((2+nvap_specs)*NB))

    ! Verbose
    !call FKINSETIIN("PRNT_LEVEL", 1, kinerr)
    call FKINSETIIN("PRNT_LEVEL", 0, kinerr)

    ! Set KINSOL options
    call FKINSETIIN("MAX_NITERS",10000,kinerr)

    ! Initialize KINSOL
    call FKININIT(iout,rout,kinerr)

    ! Initialize the KINSOL linear algebra
    call FKINLSINIT(kinerr)

    kinsol_fun => spherical_FKFUN

   return
 end subroutine spherical_initialize
 
 subroutine spherical_projectsetup()
    use spherical
    use fileio
    use dropparser

    implicit none
    character(len=str_long) :: filename
    character(len=str_long) :: pdrs_dir
    logical :: exists
    integer :: ifile
    integer :: p,s

    filename = trim(project_dir) // "/output.Y"
    pdrs_dir = trim(project_dir) // "/PDRs_runs"

    ! Make project directory if needed
    inquire(file=trim(project_dir), exist=exists)
    if (.not. exists) then
        call execute_command_line("mkdir -p " // trim(project_dir))
    end if

    ! Make folder for PDRs runs if needed
    inquire(file=trim(pdrs_dir), exist=exists)
    if (.not. exists) then
        call execute_command_line("mkdir -p " // trim(pdrs_dir))
    end if

    ! Make data file if needed. Read data file if present
    inquire(file=filename, exist=exists)
    if (.not. exists) then
        ! Write header
        ifile = iopen()
        open(ifile, file=filename, status="new", action="write")
        write(ifile,'(4a20)',advance='no') 'time-[s]', 'radius-[m]', 'mdot-[kg/s]', 'qdot-[W/m2]'
        do p = 1,NB
          write(ifile,'(1es20.12)',advance='no') beta(p)
        end do
        write(ifile,*)

        ! Write initial state
        write(ifile,'(4es20.12)',advance='no') 0.0_WP, radius, 0.0_WP, 0.0_WP
        do p = 1,NB
          write(ifile,'(1es20.12)',advance='no') init_temp
        end do
         do s = 1, nvap_specs
            write(ifile,*)
            write(ifile,'(A20,A20,ES20.12,A20)', advance='no') trim(vap_species(s)), '', 0.0_WP, ''
            do p = 1, NB
               write(ifile,'(1es20.12)',advance='no') vap_massfracs(s,p)
            end do
         end do
        close(ifile)
        call iclose(ifile)
        call dropparser_read('Start profile',start_profile)
    else
        call spherical_readfile()
    end if
 end subroutine spherical_projectsetup


 subroutine spherical_solve()
    use spherical
    use fileio
    use dropparser
    use pdrswrapper
    implicit none

    integer :: ifile
    character(len=str_long) :: filename
    character(len=str_long) :: pdrs_dir
    integer :: p, s

    real(WP) :: W_mix, W_spec

    ! loop until radius small
    do while (radius**2/init_rad**2.gt.0.05_WP)

      ! Call PDRs wrapper
      filename = trim(project_dir) // "/PDRs_runs"
      call spherical_findstartprof
      call dropmixture_computemolarmass(vap_massfracs(:,NB),W_mix)
      do s = 1,nvap_specs
         vap_molfracs(s) = vap_massfracs(s,NB)*W_mix/spec_molarmasses(s)
      end do
      call pdrswrapper_run(timestep,radius,cond_array(NB)/(delB*radius), &
          temperature(NB-1), vap_species, vap_molfracs, filename, start_profile, &
          mdot_vec, qdot)

      print *, "mdot", mdot_vec
      mdot = sum(mdot_vec)
      print *, time, radius, radius**2/init_rad**2, mdot, qdot

      ! Update liquid phase for next time step
      call spherical_updatedroplet

      filename = trim(project_dir) // "/output.Y"
      ifile = iopen()
      open(ifile, file=filename, status="old", position="append", action="write")

      write(ifile,'(4es20.12)',advance='no') time, radius, mdot, qdot
      do p = 1, NB
         write(ifile,'(1es20.12)',advance='no') temperature(p)
      end do
      do s = 1, nvap_specs
         write(ifile,*)
         write(ifile,'(A20,A20,ES20.12,A20)', advance='no') trim(vap_species(s)), '', mdot_vec(s), ''
         do p = 1, NB
            write(ifile,'(1es20.12)',advance='no') vap_massfracs(s,p)
         end do
      end do
      close(ifile)
      call iclose(ifile)
    end do

    return
end subroutine spherical_solve
 
 subroutine spherical_finalize
   use spherical
   implicit none

   !TODO
   ! Deallocate common memory
   deallocate(beta)
   deallocate(velocity)
   deallocate(temperature)
   deallocate(vap_species)
   deallocate(vap_molfracs)
   deallocate(vap_massfracs)
   deallocate(dens_array)
   deallocate(cond_array)
   deallocate(cp_array)
   deallocate(yscale)
   deallocate(fscale)
   deallocate(mdot_vec)

   return
 end subroutine spherical_finalize


  subroutine spherical_FKFUN(sol, solres, kinerr_loc)
   use spherical
   implicit none
 
   real(WP), dimension((2+nvap_specs)*NB) :: sol, solres
   integer :: kinerr_loc
 
   real(WP), dimension((2+nvap_specs),NB) :: rhs
   real(WP), dimension(NB) :: vel
   real(WP), dimension(NB) :: temp_next
   real(WP), dimension(nvap_specs,NB) :: Y_next
   integer :: s

   ! Transfer the solution from the KINSOL array
   vel(1:NB) = sol(1:NB)
   temp_next(1:NB) = sol(NB+1:2*NB)
   do s = 1,(nvap_specs)
      Y_next(s,:) = sol((s+1)*NB+1:(s+2)*NB)
   end do

   call spherical_computerhs(rhs, vel, temp_next, Y_next)
   ! Transfer the residual back to the KINSOL array
   solres(1:NB) = rhs(1,:)
   solres(NB+1:2*NB) = rhs(2,:)
   do s = 1,(nvap_specs)
      solres((s+1)*NB+1:(s+2)*NB) = rhs(s+2,:)
   end do
   kinerr_loc = 0

   return
 end subroutine spherical_FKFUN

 subroutine spherical_updatedroplet()
    use spherical
    implicit none

    integer :: iter, max_iter, s, p
    real(WP), dimension((2+nvap_specs)*NB) :: sol


    print *, 'update drop'
    max_iter = 1000 !TODO set to CFL
    dt_temp = delt_glob/max_iter

    ! Initial guess
    sol(1:NB) = velocity(1:NB)
    sol(NB+1:2*NB) = temperature(1:NB)
    do s = 1,(nvap_specs)
       sol((s+1)*NB+1:(s+2)*NB) = vap_massfracs(s,:)
    end do

    call spherical_updatethermprops

    ! Solve 
    do iter = 1,max_iter

      ! Set the KINSOL scalings
      yscale = 1.0_WP
      !yscale(1:NB) = 1.0_WP/mdot/(dens_array(1:NB)*4.0_WP*pi*radius)
      yscale(1:NB) = 1.0_WP/maxval(abs(velocity))
      yscale(NB+1:2*NB) = 1.0_WP/maxval(abs(temperature))


      fscale = 1.0_WP/30.0_WP

      fscale(1) = 1.0_WP/maxval(abs(velocity))
      fscale(NB) = 1.0_WP/maxval(abs(velocity))
      fscale(NB+1) = 1.0_WP/maxval(abs(temperature))

      
      fscale(1:NB) = 1.0_WP/maxval(velocity/dt_temp)
      fscale(NB+1:2*NB) = 1.0_WP/maxval(vap_massfracs(s,:)/dt_temp)

      do s = 1,(nvap_specs)
         yscale((s+1)*NB+1:(s+2)*NB) = 1.0_WP/maxval(vap_massfracs(s,:))
         fscale((s+1)*NB+1:(s+2)*NB) = 1.0_WP/maxval(vap_massfracs(s,:)/dt_temp)
         !fscale((s+1)*NB+1) = 1.0_WP/(maxval(vap_massfracs(s,:))*NB)
      end do
      !fscale = 1.0_WP/30.0_WP

      !print *, temperature(NB), vap_massfracs(:,NB), mdot_vec
      do
        call FKINSOL(sol, globalstrat, yscale, fscale, kinerr)
        if (kinerr.eq.0 .or. kinerr.eq.1) exit
      end do


      ! Update base
      velocity(1:NB) = sol(1:NB)

      temperature(1:NB) = sol(NB+1:2*NB)
      do s = 1,(nvap_specs)
         vap_massfracs(s,:) = abs(sol((s+1)*NB+1:(s+2)*NB))
      end do
      do p = 1,NB
         vap_massfracs(:,p) = vap_massfracs(:,p)/(sum(vap_massfracs(:,p)))
      end do

     !if (nvap_specs.eq.1) then
     !    vap_massfracs(1,:) = 1.0_WP
     !else
        !do p = 1,NB
        !    vap_massfracs(nvap_specs,p) = 1.0_WP - sum(vap_massfracs(1:nvap_specs-1,p))
        !end do
     !end if
      !print *, temperature(NB)
      !print *, vap_massfracs(:,NB)
      !stop
      call spherical_updatethermprops

      radius = radius - velocity(NB)*dt_temp
    end do
    print *, "massfracs"
    print *, temperature(NB), sum(vap_massfracs(1,:))/NB,sum(vap_massfracs(2,:))/NB,&
       sum(vap_massfracs(3,:))/NB,sum(vap_massfracs(4,:))/NB
       print *, temperature(NB), vap_massfracs(:,NB)
    time = time + delt_glob
    timestep = timestep + 1

  end subroutine spherical_updatedroplet