!> Geometry: atoms, optional lattice (columns of lat are the lattice vectors), DFTB+ gen format.
!> Internally bohr; gen files are in angstrom.
module skal_geometry
  use skal_kinds, only: dp, pi, bohr_ang, fatal, to_lower
  implicit none
  private
  public :: geo_t, read_gen, recip_vectors

  type :: geo_t
    integer :: nat = 0
    character(len=8), allocatable :: sym(:)
    real(dp), allocatable :: xyz(:, :)          ! (3, nat), bohr
    logical :: periodic = .false.
    real(dp) :: lat(3, 3) = 0.0_dp              ! lat(:, i) = a_i, bohr
  end type geo_t

contains

  subroutine read_gen(path, g)
    character(len=*), intent(in) :: path
    type(geo_t), intent(out) :: g
    character(len=1024) :: line
    character(len=8) :: species(64), typ
    integer :: u, ios, i, idx, isp, nsp, k
    real(dp) :: x(3)
    real(dp), allocatable :: tmp(:, :)
    open(newunit=u, file=path, status='old', action='read', iostat=ios)
    if (ios /= 0) call fatal('cannot open geometry '//trim(path))
    call content_line(u, line)
    read(line, *) g%nat, typ
    typ = to_lower(typ)
    call content_line(u, line)
    call split_words(line, species, nsp)
    allocate(g%sym(g%nat), g%xyz(3, g%nat))
    do i = 1, g%nat
      call content_line(u, line)
      read(line, *) idx, isp, x
      g%sym(i) = species(isp)
      g%xyz(:, i) = x
    end do
    select case (typ(1:1))
    case ('c')
      g%periodic = .false.
    case ('s', 'f')
      g%periodic = .true.
      call content_line(u, line)                ! origin
      do k = 1, 3
        call content_line(u, line)
        read(line, *) g%lat(:, k)
      end do
      if (typ(1:1) == 'f') then
        allocate(tmp(3, g%nat))
        tmp = matmul(g%lat, g%xyz)
        g%xyz = tmp
      end if
    case default
      call fatal('gen type '//trim(typ)//' not supported')
    end select
    close(u)
    g%xyz = g%xyz / bohr_ang
    g%lat = g%lat / bohr_ang
  end subroutine read_gen

  subroutine split_words(line, words, n)
    character(len=*), intent(in) :: line
    character(len=*), intent(out) :: words(:)
    integer, intent(out) :: n
    integer :: i, j
    words = ''
    n = 0
    i = 1
    do while (i <= len_trim(line))
      if (line(i:i) == ' ' .or. line(i:i) == achar(9)) then
        i = i + 1
        cycle
      end if
      j = i
      do while (j <= len_trim(line))
        if (line(j:j) == ' ' .or. line(j:j) == achar(9)) exit
        j = j + 1
      end do
      n = n + 1
      if (n <= size(words)) words(n) = line(i:j - 1)
      i = j
    end do
  end subroutine split_words

  subroutine content_line(u, line)
    integer, intent(in) :: u
    character(len=*), intent(out) :: line
    integer :: ios, h
    do
      read(u, '(a)', iostat=ios) line
      if (ios /= 0) call fatal('unexpected end of gen file')
      h = index(line, '#')
      if (h > 0) line(h:) = ' '
      if (len_trim(line) > 0) return
    end do
  end subroutine content_line

  !> b(:, i) with a_i . b_j = 2 pi delta_ij (1/bohr)
  function recip_vectors(lat) result(b)
    real(dp), intent(in) :: lat(3, 3)
    real(dp) :: b(3, 3), vol
    vol = dot_product(lat(:, 1), cross(lat(:, 2), lat(:, 3)))
    b(:, 1) = 2.0_dp * pi * cross(lat(:, 2), lat(:, 3)) / vol
    b(:, 2) = 2.0_dp * pi * cross(lat(:, 3), lat(:, 1)) / vol
    b(:, 3) = 2.0_dp * pi * cross(lat(:, 1), lat(:, 2)) / vol
  end function recip_vectors

  pure function cross(a, b) result(c)
    real(dp), intent(in) :: a(3), b(3)
    real(dp) :: c(3)
    c = [a(2) * b(3) - a(3) * b(2), a(3) * b(1) - a(1) * b(3), a(1) * b(2) - a(2) * b(1)]
  end function cross

end module skal_geometry
