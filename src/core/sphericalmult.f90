module sphericalmult
   use precision
   use dropspecies
   use dropstring
   implicit none
 
   ! Temperature
   real(WP), dimension(:), pointer :: temperature

   ! Pressure
   real(WP) :: pressure
   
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
   real(WP) :: dR_dt


   ! Initial & modeling parameters
   character(len=str_medium), dimension(:), pointer :: vap_species
   real(WP), dimension(:), pointer :: vap_molfracs
   real(WP), dimension(:,:), pointer :: vap_massfracs
   character(len=str_medium) :: project_dir
   character(len=str_medium) :: drop_type

   real(WP) :: Fo_no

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
   integer :: key, globalstrat

   contains
 
   subroutine sphericalmult_generategrid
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
   end subroutine sphericalmult_generategrid

   subroutine sphericalmult_readfile()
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

     call sphericalmult_findstartprof

     return
   end subroutine sphericalmult_readfile

   subroutine sphericalmult_findstartprof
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
   end subroutine sphericalmult_findstartprof

   subroutine sphericalmult_computerhs(rhs, vel_, temp_next_, Y_next)
     implicit none
 
     real(WP), dimension((2+nvap_specs),NB), intent(out) :: rhs
     real(WP), dimension(NB), intent(in) :: vel_
     real(WP), dimension(NB), intent(in) :: temp_next_
     real(WP), dimension(nvap_specs,NB), intent(in) :: Y_next

     real(WP), dimension(nvap_specs,0:NB+1) :: Y_full
     real(WP), dimension(0:NB+1) :: temp_next     
     real(WP), dimension(nvap_specs-1) :: surface_MFs     

     integer :: p, s
     real(WP), dimension(0:NB+1) :: dens_next, cond_next, cp_next, D_next
     real(WP), dimension(NB) :: vel

     real(WP) :: geo_adv, flow_adv, diff_coeff, diff_flux_p, diff_flux_m
     real(WP) :: int1, int2
     real(WP) :: cp_spec

     real(WP), dimension(nvap_specs, 0:NB+1) :: J_flux_array
     real(WP), dimension(nvap_specs, 0:NB+1) :: X_full
     real(WP) :: W_mix, W_spec
     real(WP), dimension(nvap_specs) :: X_grad
     real(WP) :: radius_loc

     logical :: unityLe = .false.

     vel = vel_
     temp_next(1:NB) = temp_next_

      Y_full(:,1:NB) = Y_next(:,:)

      do p=1,NB
         call dropmixture_computedensity(Y_full(:,p), temp_next(p), dens_next(p))
         !call mixture_computedensity((/0.0_WP,Y_full(:,p)/), temp_next(p), pressure, .true., dens_next(p))

         call dropmixture_computeconductivity(Y_full(:,p),temp_next(p), cond_next(p))
         call dropmixture_computeheatcapacity(Y_full(:,p),temp_next(p), cp_next(p))
         D_next(p) = cond_next(p) / (dens_next(p)*cp_next(p))

         call dropmixture_computemolarmass(Y_full(:,p), W_mix)
         do s = 1,nvap_specs
            X_full(s,p) = Y_full(s,p)*W_mix/spec_molarmasses(s)
         end do
      end do
     
   ! Compute Surface regression rate (boundary velocity)
    int1 = 0.0_WP
    int2 = 0.0_WP
    do p = 2,NB-1
      int1 = int1 + (beta(p)**2*(dens_next(p)-dens_array(p))/dt_temp)*delB
      int2 = int2 + (beta(p)**3*(dens_next(p+1)-dens_next(p-1))/2.0_WP)
    end do
    int1 = int1 + (beta(1)**2*(dens_next(1)-dens_array(1))/dt_temp)*delB/2.0_WP
    int1 = int1 + (beta(NB)**2*(dens_next(NB)-dens_array(NB))/dt_temp)*delB/2.0_WP
    int2 = int2 + (beta(1)**3*(dens_next(2)-dens_next(1)))/2.0_WP
    int2 = int2 + (beta(NB)**3*(dens_next(NB)-dens_next(NB-1)))/2.0_WP

    dR_dt = ((-mdot - 4.0_WP*pi*radius**3*int1) / &
      (4.0_WP*pi*radius**2*(dens_next(NB) - int2)))

   ! Compute Surface regression rate (boundary velocity)
    do s = 1,10
         int1 = 0.0_WP
         int2 = 0.0_WP
         do p = 3,NB-1
            int1 = int1 + ((beta(p)**2*(dens_next(p)-dens_array(p))/dt_temp) &
               + (beta(p-1)**2*(dens_next(p-1)-dens_array(p-1))/dt_temp))/2.0_WP*delB
            int2 = int2 + (beta(p)**3*(dens_next(p+1)-dens_next(p-1))/(2.0_WP*delB) &
               + beta(p-1)**3*(dens_next(p)-dens_next(p-2))/(2.0_WP*delB))/2.0_WP*delB
         end do
         int1 = int1 + ((beta(NB)**2*(dens_next(NB)-dens_array(NB))/dt_temp) &
               + (beta(NB-1)**2*(dens_next(NB-1)-dens_array(NB-1))/dt_temp))/2.0_WP*delB
         int1 = int1 + ((beta(2)**2*(dens_next(2)-dens_array(2))/dt_temp) &
               + (beta(1)**2*(dens_next(1)-dens_array(1))/dt_temp))/2.0_WP*delB
         int2 = int2 + (beta(NB)**3*(dens_next(NB)-dens_next(NB-1))/(delB) &
               + beta(NB-1)**3*(dens_next(NB-1)-dens_next(NB-2))/(delB))/2.0_WP*delB
         int2 = int2 + (beta(2)**3*(dens_next(2)-dens_next(1))/(delB))/2.0_WP*delB

         dR_dt = ((-mdot - 4.0_WP*pi*(radius + dR_dt*dt_temp)**3*int1) / &
            (4.0_WP*pi*(radius + dR_dt*dt_temp)**2*(dens_next(NB) - int2)))
      end do

    vel(NB) = -dR_dt

    radius_loc = radius + dR_dt*dt_temp


     ! Temperature ghost points
     !cond_next(1)*(temp_next(2)-temp_ghost(1))/(2.0_WP*delB*radius) = 0
     !cond_next(NB)*(temp_ghost(2) - temp_next(NB-1))/(2.0_WP*delB*radius) = qdot
     temp_next(0) = temp_next(2)
     temp_next(NB+1) = temp_next(NB-1) + qdot/cond_next(NB)*(2.0_WP*delB*radius)

     !print *, "Yfull", Y_full(1:nvap_specs-1,NB)

     ! Mass fraction ghost points
     Y_full(:,0) = Y_full(:,2)
     !mdot_vec(s)/(4.0_WP*pi*radius**2) = mdot*Y_full(s,NB)/(4.0_WP*pi*radius**2)-(Y_full(s,NB+1) - Y_full(s,NB-1))/(2.0_WP*radius*delB)*dens_next(NB)*D_next(NB)
     !(mdot*Y_full(s,NB) - mdot_vec(s))/(4.0_WP*pi*radius**2)*(2.0_WP*radius*delB)/(dens_next(NB)*D_next(NB)) = (Y_full(s,NB+1) - Y_full(s,NB-1))
     !(mdot*Y_full(s,NB) - mdot_vec(s))/(2.0_WP*pi*radius)*(delB)/(dens_next(NB)*D_next(NB)) = (Y_full(s,NB+1) - Y_full(s,NB-1))
     if (unityLe) then
         do s = 1,nvap_specs
            Y_full(s,NB+1) = Y_full(s,NB-1) + delB/ &
               (2.0_WP*pi*radius*dens_next(NB)*D_next(NB))*(mdot*Y_full(s,NB)-mdot_vec(s))
         end do
     else
         print *, "surface mfs"
         surface_MFs = Y_full(2:nvap_specs,NB)
         call newton_solve(surface_MFs, nvap_specs-1, 1.0e-2_WP, 1000)

         Y_full(2:nvap_specs,NB+1) = surface_MFs
         Y_full(1,NB+1) = 1.0_WP - sum(surface_MFs)
         print *, Y_full(:,NB+1)
         !print *, "DD", Y_full(:,NB+1)

        !  do s = 1,nvap_specs
         !   Y_full(s,NB+1) = Y_full(s,NB-1) + delB/ &
        !       (2.0_WP*pi*radius*dens_next(NB)*D_next(NB))*(mdot*Y_full(s,NB)-mdot_vec(s))
         !end do
        ! print *, "Le", Y_full(:,NB+1)
     end if

     p=0
      call dropmixture_computedensity(Y_full(:,p),temp_next(p),dens_next(p))
      !call mixture_computedensity((/0.0_WP,Y_full(:,p)/), temp_next(p), pressure, .true., dens_next(p))
      call dropmixture_computeconductivity(Y_full(:,p),temp_next(p),cond_next(p))
      call dropmixture_computeheatcapacity(Y_full(:,p),temp_next(p),cp_next(p))
      D_next(p) = cond_next(p) / (dens_next(p)*cp_next(p))

      call dropmixture_computemolarmass(Y_full(:,p), W_mix)
      do s = 1,nvap_specs
         X_full(s,p) = Y_full(s,p)*W_mix/spec_molarmasses(s)
      end do
      X_grad(:) = (X_full(:,p+1) - X_full(:,p))/(delB*radius_loc)
      call dropmixture_computedifffluxes(Y_full(:,p),X_grad,temp_next(p),J_flux_array(:,p))


     p=NB+1
      call dropmixture_computedensity(Y_full(:,p),temp_next(p),dens_next(p))
      !call mixture_computedensity((/0.0_WP,Y_full(:,p)/), temp_next(p), pressure, .true., dens_next(p))
      call dropmixture_computeconductivity(Y_full(:,p),temp_next(p),cond_next(p))
      call dropmixture_computeheatcapacity(Y_full(:,p),temp_next(p),cp_next(p))
      D_next(p) = cond_next(p) / (dens_next(p)*cp_next(p))

      call dropmixture_computemolarmass(Y_full(:,p), W_mix)
      do s = 1,nvap_specs
         X_full(s,p) = Y_full(s,p)*W_mix/spec_molarmasses(s)
      end do
      X_grad(:) = (X_full(:,p) - X_full(:,p-1))/(delB*radius_loc)
      call dropmixture_computedifffluxes(Y_full(:,p),X_grad,temp_next(p),J_flux_array(:,p))

   if (.not.unityLe .or. .true.) then
      do p=1,NB
         X_grad(:) = (X_full(:,p+1) - X_full(:,p-1))/(2.0_WP*delB*radius_loc)
         call dropmixture_computedifffluxes(Y_full(:,p),X_grad,temp_next(p),J_flux_array(:,p))
         if (J_flux_array(1,p).ne.J_flux_array(1,p)) stop
         !print *, p, sum(J_flux_array(:,p))
      end do
      !J_flux_array(:,1) = 0.0_WP
   end if
   
     rhs = 0.0_WP
     
     !$OMP PARALLEL DO PRIVATE(p,geo_adv, flow_adv, diff_coeff, diff_flux_p, diff_flux_m,cp_spec)
     do p=1,NB
        geo_adv = - beta(p)/radius_loc*dR_dt
        flow_adv = 1.0_WP/(beta(p)**2*radius_loc)
        diff_coeff = 1.0_WP/(beta(p)*radius_loc)**2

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
        rhs(2,p) = rhs(2,p) + max(geo_adv + vel(p)/radius_loc,0.0_WP)*(temp_next(p) - temp_next(p-1))/delB
        rhs(2,p) = rhs(2,p) + min(geo_adv + vel(p)/radius_loc,0.0_WP)*(temp_next(p+1) - temp_next(p))/delB


        ! Thermal Diffusion
        if (p.eq.1) then
            diff_flux_p = (cond_next(p+1) + cond_next(p))/2.0_WP*(temp_next(p+1)-temp_next(p))/delB
            diff_flux_m = (cond_next(p-1) + cond_next(p))/2.0_WP*(temp_next(p)-temp_next(p-1))/delB
            rhs(2,p) = rhs(2,p) - 1.0_WP/radius_loc**2*(diff_flux_p - diff_flux_m)/(delB)/(cp_next(p)*dens_next(p))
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

        if (unityLe) then
            ! Multicomponent term
               do s = 1,nvap_specs
                  call dropspecies_computeheatcapacity(s,temp_next(p),cp_spec)
                  rhs(2,p) = rhs(2,p) - cp_spec/cp_array(p)*D_next(p)/radius_loc**2 &
                     *(Y_full(s,p+1)-Y_full(s,p-1))*(temp_next(p+1)-temp_next(p-1))/(2.0_WP*delB)**2
               end do

            ! Species Equation ----------------------------------------------------------
            do s = 1,(nvap_specs)
                  ! Temporal term
                  rhs(2+s,p) = (Y_full(s,p) - vap_massfracs(s,p))/dt_temp

                  ! Geometric advection + Flow advection
                  rhs(2+s,p) = rhs(2+s,p) + max(geo_adv + vel(p)/radius_loc,0.0_WP)*(Y_full(s,p) - Y_full(s,p-1))/delB
                  rhs(2+s,p) = rhs(2+s,p) + min(geo_adv + vel(p)/radius_loc,0.0_WP)*(Y_full(s,p+1) - Y_full(s,p))/delB
               
                  ! Diffusion
                  if (p.eq.1) then
                        rhs(2+s,p) = (Y_full(s,2) - Y_full(s,1))/delB
                        diff_flux_p = (dens_next(p+1)*D_next(p+1) + dens_next(p)*D_next(p))/2.0_WP*(Y_full(s,p+1)-Y_full(s,p))/delB
                        diff_flux_m = (dens_next(p-1)*D_next(p-1) + dens_next(p)*D_next(p))/2.0_WP*(Y_full(s,p)-Y_full(s,p-1))/delB
                        rhs(2+s,p) = rhs(2+s,p) - 1.0_WP/radius**2*(diff_flux_p - diff_flux_m)/(delB)/dens_next(p)
                  else if (p.eq.NB) then
                     diff_flux_p = (dens_next(p+1)*D_next(p+1) + dens_next(p)*D_next(p))/2.0_WP*(Y_full(s,p+1)-Y_full(s,p))/delB
                     diff_flux_m = (dens_next(p-1)*D_next(p-1) + dens_next(p)*D_next(p))/2.0_WP*(Y_full(s,p)  -Y_full(s,p-1))/delB
                     rhs(2+s,p) = rhs(2+s,p) - diff_coeff*2.0_WP*beta(p)*dens_next(p)*D_next(p)*(Y_full(s,p+1)-Y_full(s,p-1))&
                           /(2.0_WP*delB)/dens_next(p)
                     rhs(2+s,p) = rhs(2+s,p) - beta(p)**2*diff_coeff*(diff_flux_p - diff_flux_m)/(delB)/dens_next(p)
                     
                     !print *, - diff_coeff*2.0_WP*beta(p)*dens_next(p)*D_next(p)*(Y_full(s,p+1)-Y_full(s,p-1))&
                     !      /(2.0_WP*delB)/dens_next(p) & 
                     !      - beta(p)**2*diff_coeff*(diff_flux_p - diff_flux_m)/(delB)/dens_next(p), &
                     !   1.0_WP/(beta(p)**2*radius) &
                     !   *(beta(p)**2*J_flux_array(s,p) - beta(p-1)**2*J_flux_array(s,p-1))/(delB)/dens_next(p)
                  else
                     diff_flux_p = (beta(p+1)**2*dens_next(p+1)*D_next(p+1)+ beta(p)**2*dens_next(p)*D_next(p)) &
                        /2.0_WP*(Y_full(s,p+1)-Y_full(s,p))/delB
                     diff_flux_m = (beta(p-1)**2*dens_next(p-1)*D_next(p-1)+ beta(p)**2*dens_next(p)*D_next(p)) &
                        /2.0_WP*(Y_full(s,p)-Y_full(s,p-1))/delB
                     rhs(2+s,p) = rhs(2+s,p) - diff_coeff*(diff_flux_p - diff_flux_m)/delB/dens_next(p)           
                  end if
            end do
         else
            ! Multicomponent term
            do s = 1,nvap_specs
               call dropspecies_computeheatcapacity(s,temp_next(p),cp_spec)
               rhs(2,p) = rhs(2,p) + cp_spec/(cp_next(p)*dens_next(p))*J_flux_array(s,p) &
                  *(temp_next(p+1)-temp_next(p-1))/(2.0_WP*delB*radius_loc)
            end do

            ! Species Equation ----------------------------------------------------------
            do s = 1,(nvap_specs)
                  ! Temporal term
                  rhs(2+s,p) = (Y_full(s,p) - vap_massfracs(s,p))/dt_temp

                  ! Geometric advection + Flow advection
                  rhs(2+s,p) = rhs(2+s,p) + max(geo_adv + vel(p)/radius_loc,0.0_WP)*(Y_full(s,p) - Y_full(s,p-1))/delB
                  rhs(2+s,p) = rhs(2+s,p) + min(geo_adv + vel(p)/radius_loc,0.0_WP)*(Y_full(s,p+1) - Y_full(s,p))/delB

                  ! Diffusion
                  if (p.eq.1) then
                     !rhs(2+s,p) = rhs(2+s,p) + 1.0_WP/radius_loc*(J_flux_array(s,p+1) - J_flux_array(s,p))/(delB)/dens_next(p)
                     rhs(2+s,p) = rhs(2+s,p) + &
                        1.0_WP/radius_loc*(J_flux_array(s,p+1) - J_flux_array(s,p-1))/(2.0_WP*delB)/dens_next(p)
                  else if (p.eq.NB) then
                     !rhs(2+s,p) = rhs(2+s,p) + 1.0_WP/(beta(p)**2*radius_loc) &
                     !   *(beta(p)**2*J_flux_array(s,p) - beta(p-1)**2*J_flux_array(s,p-1))/(delB)/dens_next(p)
                     rhs(2+s,p) = rhs(2+s,p) + 1.0_WP/((beta(p)+delB)**2*radius_loc) &
                        *((beta(p)+delB)**2*J_flux_array(s,p+1) - beta(p-1)**2*J_flux_array(s,p-1))/(2.0_WP*delB)/dens_next(p)
                  else                
                     rhs(2+s,p) = rhs(2+s,p) + 1.0_WP/(beta(p)**2*radius_loc) &
                        *(beta(p+1)**2*J_flux_array(s,p+1) - beta(p-1)**2*J_flux_array(s,p-1))/(2.0_WP*delB)/dens_next(p)
                  end if
            end do
         end if
     end do
     !$OMP END PARALLEL DO

     !print *, dR_dt*dt_temp/(delB*radius_loc)
     !print *, maxval(abs(J_flux_array(:,NB)))*dt_temp/(delB*radius_loc)**2 & 
     !    /(maxval(abs(Y_full(:,NB)-Y_full(:,NB-1)))/(delB*radius_loc))
     Fo_no = abs(maxval(abs(J_flux_array(:,NB)))*delt_glob/(delB*radius_loc)**2 & 
         /(maxval(abs(Y_full(:,NB)-Y_full(:,NB-1)))/(delB*radius_loc)))
     return

     contains

      subroutine evaluate_function(massfracs_s, fvec)
         implicit none
         real(WP), dimension(nvap_specs-1), intent(in) :: massfracs_s
         real(WP), dimension(nvap_specs-1), intent(out) :: fvec


         real(WP), dimension(nvap_specs) :: massfracs
         
         ! LOCAL variables - don't corrupt parent scope!
         real(WP) :: W_mix_local
         real(WP), dimension(nvap_specs) :: X_ghost, X_grad_local, J_flux_local
         integer :: m

         massfracs(2:nvap_specs) = massfracs_s
         massfracs(1) = 1.0_WP - sum(massfracs_s)
         
         ! Update ghost point composition
         call dropmixture_computemolarmass(massfracs(:), W_mix_local)
         do m = 1,nvap_specs
            X_ghost(m) = massfracs(m)*W_mix_local/spec_molarmasses(m)
         end do
         
         ! Compute gradient using LOCAL ghost point
         X_grad_local(:) = (X_ghost(:) - X_full(:,NB-1))/(2.0_WP*delB*radius_loc)

         ! Compute diffusion fluxes
         call dropmixture_computedifffluxes(Y_full(:,NB), X_grad_local, temp_next(NB), J_flux_local)
         ! Residual
         fvec = (mdot*Y_full(2:nvap_specs,NB) - mdot_vec(2:nvap_specs))/(4.0_WP*pi*radius_loc**2) &
            + J_flux_local(2:nvap_specs)
         !print *, J_flux_local
      end subroutine evaluate_function

      subroutine newton_solve(x, n, tol, maxiter)
         implicit none

         integer :: n, maxiter, iter, info
         real(WP) :: x(n)
         real(WP) :: tol
         real(WP) :: fvec(n), jac(n,n), dx(n)
         real(WP) :: jac_copy(n,n)
         integer, allocatable :: ipiv(:)
         
         allocate(ipiv(n))
         
         do iter = 1, maxiter

            ! Evaluate function
            !print *, "x", x
            call evaluate_function(x, fvec)
            !print *, "f", fvec

            print *, x
            print *, fvec, sqrt(sum(fvec**2))
            if (any(x.ne.x)) stop

            ! Check convergence
            if (sqrt(sum(fvec**2))/(mdot/(4.0_WP*pi*radius_loc**2)) < tol) then
                  !Y_full(:,NB+1) = x
                  deallocate(ipiv)
                  return
            end if
            
            ! Compute Jacobian (finite differences)
            call compute_jacobian_fd(x, jac, n)
            
            ! Solve: jac * dx = -fvec
            jac_copy = jac
            dx = -fvec
            call DGESV(n, 1, jac_copy, n, ipiv, dx, n, info)
            
            if (info /= 0) then
                  print *, "Linear solve failed"
                  stop
                  deallocate(ipiv)
                  return
            end if
            
            ! Update
            x = x + dx
         end do
         
         !print *, x
         !print *, fvec
         print *, "Failed to converge in", maxiter, "iterations"
         stop
         deallocate(ipiv)
      end subroutine newton_solve

      subroutine compute_jacobian_fd(x, jac, n)
         use precision
         implicit none
         ! Finite difference Jacobian
         integer :: n, i, j
         real(WP) :: x(n), jac(n,n)
         real(WP) :: f(n), f_pert(n), x_pert(n)
         real(WP), parameter :: eps = 1.0e-6_WP
         real(WP), parameter :: abs_tol = 1.0e-12_WP
         
         call evaluate_function(x, f)
         
         do j = 1, n
            x_pert = x
            x_pert(j) = x(j) + (abs(eps*x(j)) + abs_tol)
            call evaluate_function(x_pert, f_pert)
            jac(:,j) = (f_pert - f) / (abs(eps*x(j)) + abs_tol)
         end do
      end subroutine compute_jacobian_fd
   end subroutine sphericalmult_computerhs
 
   subroutine sphericalmult_updatethermprops()
      implicit none

      integer :: p
      !!$OMP PARALLEL DO PRIVATE(p)
      do p=1,NB
          call dropmixture_computedensity(vap_massfracs(:,p),temperature(p),dens_array(p))
          !call mixture_computedensity((/0.0_WP,vap_massfracs(:,p)/), temperature(p), pressure, .true., dens_array(p))
          call dropmixture_computeconductivity(vap_massfracs(:,p),temperature(p),cond_array(p))
          call dropmixture_computeheatcapacity(vap_massfracs(:,p),temperature(p),cp_array(p))
      end do
      !!$OMP END PARALLEL DO
   end subroutine sphericalmult_updatethermprops
 end module sphericalmult
 
 
 subroutine sphericalmult_initialize
   use sphericalmult
   use dropparser
   use sundials
   implicit none

   integer :: infracs
   character(len=str_medium), dimension(:), pointer :: list_infracs
   integer :: s
   real(WP) :: tmp_massfrac
   procedure(FKFUN_INTERFACE) :: sphericalmult_FKFUN


   call dropparser_read('Pressure', pressure, 101325.0_WP)

   ! PULL CHANGING/INITIAL VARIABLES
   call dropparser_read('Drop type', drop_type, 'DLM')
   call dropparser_read('Use fugacity', use_fugacity, .false.)
   call dropparser_read('Droplet grid points', NB)

   allocate(beta(NB))
   call sphericalmult_generategrid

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

   Fo_no = 10000

   ! Set up project, read input file if present
   call dropparser_read('Project directory', project_dir)
   call sphericalmult_projectsetup()

   ! Set thermo properties
   allocate(dens_array(NB))
   allocate(cond_array(NB))
   allocate(cp_array(NB))
   call sphericalmult_updatethermprops

 
  ! Initialize NVECTOR
    key = 3 ! KINSOL
    call FNVINITS(key, int((2+nvap_specs)*NB-2,8), kinerr)

    ! Initialized dense direct
    call FSUNDENSEMATINIT(key, int((2+nvap_specs)*NB-2,8), int((2+nvap_specs)*NB-2,8), kinerr)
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
    allocate(yscale((2+nvap_specs)*NB-2))
    allocate(fscale((2+nvap_specs)*NB-2))

    ! Verbose
    !call FKINSETIIN("PRNT_LEVEL", 1, kinerr)
    call FKINSETIIN("PRNT_LEVEL", 0, kinerr)

    ! Set KINSOL options
    call FKINSETIIN("MAX_NITERS",10000,kinerr)

    ! Initialize KINSOL
    call FKININIT(iout,rout,kinerr)

    ! Initialize the KINSOL linear algebra
    call FKINLSINIT(kinerr)

    kinsol_fun => sphericalmult_FKFUN

   return
 end subroutine sphericalmult_initialize
 
 subroutine sphericalmult_projectsetup()
    use sphericalmult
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
        call sphericalmult_readfile()
    end if
 end subroutine sphericalmult_projectsetup


 subroutine sphericalmult_solve()
    use sphericalmult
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
      call sphericalmult_findstartprof
      call dropmixture_computemolarmass(vap_massfracs(:,NB),W_mix)
      do s = 1,nvap_specs
         vap_molfracs(s) = vap_massfracs(s,NB)*W_mix/spec_molarmasses(s)
      end do
      call pdrswrapper_run(timestep,radius,cond_array(NB)/(delB*radius), &
          temperature(NB), vap_species, vap_molfracs, filename, start_profile, &
          mdot_vec, qdot)

      if (any(mdot_vec.lt.0.0_WP)) then
         print *, "Warning: negative vaporization rate. Setting to zero."
         do s = 1,nvap_specs
            mdot_vec(s) = max(mdot_vec(s), 0.0_WP)
         end do
      end if
      !print *, "mdot", mdot_vec
      mdot = sum(mdot_vec)
      print *, time, radius, radius**2/init_rad**2, mdot, qdot, vap_massfracs(:,NB)

      ! Update liquid phase for next time step
      call sphericalmult_updatedroplet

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
end subroutine sphericalmult_solve
 
 subroutine sphericalmult_finalize
   use sphericalmult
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
 end subroutine sphericalmult_finalize


  subroutine sphericalmult_FKFUN(sol, solres, kinerr_loc)
   use sphericalmult
   implicit none
 
   real(WP), dimension((2+nvap_specs)*NB-2) :: sol, solres
   integer :: kinerr_loc
 
   real(WP), dimension((2+nvap_specs),NB) :: rhs
   real(WP), dimension(NB) :: vel
   real(WP), dimension(NB) :: temp_next
   real(WP), dimension(nvap_specs,NB) :: Y_next
   integer :: s

   ! Transfer the solution from the KINSOL array
   vel(2:NB-1) = sol(1:NB-2)
   temp_next(1:NB) = sol(NB+1-2:2*NB-2)
   do s = 1,(nvap_specs)
      Y_next(s,:) = sol((s+1)*NB+1-2:(s+2)*NB-2)
   end do

   ! Append BCs
   vel(1) = 0.0_WP

   call sphericalmult_computerhs(rhs, vel, temp_next, Y_next)
   ! Transfer the residual back to the KINSOL array
   solres(1:NB-2) = rhs(1,2:NB-1)
   solres(NB+1-2:2*NB-2) = rhs(2,:)
   do s = 1,(nvap_specs)
      solres((s+1)*NB+1-2:(s+2)*NB-2) = rhs(s+2,:)
   end do
   kinerr_loc = 0

   return
 end subroutine sphericalmult_FKFUN

 subroutine sphericalmult_updatedroplet()
    use sphericalmult
    implicit none

    integer :: iter, max_iter, s, p
    real(WP), dimension((2+nvap_specs)*NB-2) :: sol

    !print *, 'update drop'
    
    !max_iter = 100 !TODO set to CFL
    !max_iter = max(1,int(Fo_no))
    max_iter = 1

    dt_temp = delt_glob/max_iter
    !print *, Fo_no, max_iter

    ! Initial guess
    sol(1:NB-2) = velocity(2:NB-1)
    sol(NB+1-2:2*NB-2) = temperature(1:NB)
    do s = 1,(nvap_specs)
       sol((s+1)*NB+1-2:(s+2)*NB-2) = vap_massfracs(s,:)
    end do

    call sphericalmult_updatethermprops


    ! Solve 
    do iter = 1,min(max_iter, 50)

      ! Set the KINSOL scalings
      yscale = 1.0_WP

      yscale(1:NB-2) = 1.0_WP/maxval(abs(velocity))
      yscale(NB+1-2:2*NB-2) = 1.0_WP/maxval(abs(temperature))


      !fscale = 1.0_WP/30.0_WP

      !fscale(1) = 1.0_WP/maxval(abs(velocity))
      !fscale(NB) = 1.0_WP/maxval(abs(velocity))
      !fscale(NB+1) = 1.0_WP/maxval(abs(temperature))

      
      !fscale(1:NB-2) = 1.0_WP/maxval(velocity/dt_temp)
      !fscale(NB+1-2:2*NB-2) = 1.0_WP/maxval(vap_massfracs(s,:)/dt_temp)

      do s = 1,(nvap_specs)
         yscale((s+1)*NB+1-2:(s+2)*NB-2) = 1.0_WP/maxval(vap_massfracs(s,:))
         yscale((s+1)*NB+1-2:(s+2)*NB-2) = 1.0_WP
         !scale((s+1)*NB+1-2:(s+2)*NB-2) = 1.0_WP/maxval(vap_massfracs(s,:)/dt_temp)
         !fscale((s+1)*NB+1) = 1.0_WP/(maxval(vap_massfracs(s,:))*NB)
      end do
      !yscale = 1.0_WP
      fscale = 1.0_WP

      do
        call FKINSOL(sol, globalstrat, yscale, fscale, kinerr)
        if (kinerr.eq.0 .or. kinerr.eq.1) exit
      end do

      ! Update base
      velocity(2:NB-1) = sol(1:NB-2)
      velocity(1) = 0.0_WP
      velocity(NB) = -dR_dt
      temperature(1:NB) = sol(NB+1-2:2*NB-2)
      do s = 1,(nvap_specs)
         vap_massfracs(s,:) = max(sol((s+1)*NB+1-2:(s+2)*NB-2),1.0e-16_WP)
         !vap_massfracs(s,:) = sol((s+1)*NB+1-2:(s+2)*NB-2)
      end do
      !print *, vap_massfracs(:,NB)
      do p = 1,NB
         vap_massfracs(:,p) = vap_massfracs(:,p)/(sum(vap_massfracs(:,p)))
      end do

      !print *, iter, temperature(NB), vap_massfracs(:,NB)
      !stop
      call sphericalmult_updatethermprops
      

      radius = radius + dR_dt*dt_temp
      time = time + dt_temp
    end do
    
    !print *, "massfracs"
    !print *, temperature(NB), sum(vap_massfracs(1,:))/NB,sum(vap_massfracs(2,:))/NB,&
    !   sum(vap_massfracs(3,:))/NB,sum(vap_massfracs(4,:))/NB
    !print *, temperature(NB), vap_massfracs(:,NB)
    !time = time + delt_glob
    timestep = timestep + 1

  end subroutine sphericalmult_updatedroplet