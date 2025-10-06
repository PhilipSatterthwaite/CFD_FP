module pdrswrapper
    use precision
    use dropstring
    implicit none
    private
    public :: pdrswrapper_run
    character(len=str_medium) :: input_name

    contains
    subroutine pdrswrapper_run(timestep, radius, qcoeff, temp, vap_species, vap_molfracs, &
        pdrsdir, startprof, mdot_vec, qdot)

        implicit none
        integer, intent(in) :: timestep
        real(WP), intent(in) :: radius
        real(WP), intent(in) :: qcoeff
        real(WP), intent(in) :: temp
        character(len=str_medium), dimension(:), intent(in) :: vap_species
        real(WP), dimension(:), intent(in) :: vap_molfracs

        character(len=str_medium), intent(in) :: pdrsdir
        character(len=str_medium), intent(in) :: startprof
        real(WP), dimension(size(vap_species)), intent(out) :: mdot_vec
        real(WP), intent(out) :: qdot

        character(len=str_long) :: liquid_comp
        character(len=str_medium) :: tmp_string
        integer :: i
        

        liquid_comp = ""
            
        do i = 1, size(vap_species)
            write(tmp_string, '(A,1X,A,1X)') trim(vap_species(i)), trim(dropreal2str(vap_molfracs(i)))
            liquid_comp = trim(liquid_comp) // ' '// trim(tmp_string) // ' '
        end do

        call commandline_getinputname(input_name)

        ! Initialize PDRs parser with input file
        call parser_init
        call parser_parsefile(input_name)

        ! Change relevant parameters
        call parser_setdropparams(dropint2str(timestep),dropreal2str(radius), &
            dropreal2str(qcoeff), dropreal2str(temp), adjustl(liquid_comp), pdrsdir, startprof)

        call pdrs_library_rundrop(size(vap_species), mdot_vec, qdot)


    end subroutine pdrswrapper_run 

end module pdrswrapper