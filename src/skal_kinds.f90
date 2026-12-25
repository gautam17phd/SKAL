!> Kinds, physical constants and small utilities used throughout SKAL.
module skal_kinds
  implicit none
  private
  public :: dp, pi, hartree_ev, bohr_ang, imag1, lsym, to_lower, fatal

  integer, parameter :: dp = kind(1.0d0)
  real(dp), parameter :: pi = 3.14159265358979323846_dp
  real(dp), parameter :: hartree_ev = 27.211386245988_dp   ! CODATA 2018
  real(dp), parameter :: bohr_ang = 0.529177210903_dp
  complex(dp), parameter :: imag1 = (0.0_dp, 1.0_dp)
  character(len=1), parameter :: lsym(0:3) = ['s', 'p', 'd', 'f']

contains

  pure function to_lower(s) result(r)
    character(len=*), intent(in) :: s
    character(len=len(s)) :: r
    integer :: i, c
    r = s
    do i = 1, len(s)
      c = iachar(s(i:i))
      if (c >= 65 .and. c <= 90) r(i:i) = achar(c + 32)
    end do
  end function to_lower

  subroutine fatal(msg)
    character(len=*), intent(in) :: msg
    write(*, '(a)') 'SKAL ERROR: '//trim(msg)
    error stop 1
  end subroutine fatal

end module skal_kinds
