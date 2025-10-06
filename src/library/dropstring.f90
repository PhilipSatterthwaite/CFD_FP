module dropstring
  implicit none
  integer, parameter :: str_short  = 8
  integer, parameter :: str_medium = 128
  integer, parameter :: str_long   = 8192

contains

  subroutine dropucase(str)
    implicit none
    
    character(len=*), intent(inout) :: str
    integer :: j

    do j = 1,len(str)
       if(str(j:j).ge."a" .and. str(j:j).le."z") then
          str(j:j) = achar(iachar(str(j:j)) - 32)
       end if
    end do

    return
  end subroutine dropucase

  function dropint2str(val) result(str)
    implicit none
    integer, intent(in) :: val
    character(len=str_medium) :: str   ! adjust length as needed

    write(str,'(I0)') val      ! convert integer to string without leading zeros
    str = adjustl(str)         ! remove any leading spaces
  end function dropint2str

  function dropreal2str(val) result(str)
    use precision
    implicit none
    real(WP), intent(in) :: val
    character(len=str_medium) :: str   ! adjust length as needed

    write(str,'(es20.12)') val      ! convert real to string in scientific notation
    str = adjustl(str)              ! remove any leading spaces
  end function dropreal2str

end module dropstring
 
