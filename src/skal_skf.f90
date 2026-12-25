!> Slater-Koster files (plain and extended '@' format) and DFTB+-style interpolation.
!> Columns are keyed by (l1, l2, m) with l1 <= l2: bond-frame integral <A l1 m | B l2 m>, B at +R z.
!> Row i (1-based) of the table is at r = i * dr. Interpolation: 8-point polynomial with 4 points to the
!> right of r; beyond the last grid point a 5th-order polynomial goes smoothly to zero over 1 bohr.
module skal_skf
  use skal_kinds, only: dp, fatal
  implicit none
  private
  public :: skf_t, skf_read, skf_interp, skf_rmax, skf_col, skf_repulsive

  integer, parameter :: n_inter = 8, n_right = 4
  real(dp), parameter :: dist_fudge = 1.0_dp, delta_r = 1.0e-5_dp
  character(len=3), parameter :: simple_cols(10) = &
       ['dd0', 'dd1', 'dd2', 'pd0', 'pd1', 'pp0', 'pp1', 'sd0', 'sp0', 'ss0']
  character(len=3), parameter :: ext_cols(20) = &
       ['ff0', 'ff1', 'ff2', 'ff3', 'df0', 'df1', 'df2', 'dd0', 'dd1', 'dd2', &
        'pf0', 'pf1', 'pd0', 'pd1', 'pp0', 'pp1', 'sf0', 'sd0', 'sp0', 'ss0']

  type :: skf_t
    character(len=512) :: path = ''
    logical :: extended = .false.
    real(dp) :: dr = 0.0_dp
    integer :: ngrid = 0, ncol = 0
    integer :: colidx(0:3, 0:3, 0:3) = 0           ! (l1, l2, m) -> column, 0 if absent
    real(dp), allocatable :: H(:, :), S(:, :)       ! (ngrid, ncol)
    real(dp) :: eps(0:3) = 0, hubbard(0:3) = 0, occ(0:3) = 0, mass = 0
    ! repulsive: spline (preferred, as DFTB+ by default) or polynomial sum_i c_i (rcut - r)^i, i = 2..9
    logical :: has_spline = .false.
    integer :: nspl = 0
    real(dp) :: spl_cut = 0, spl_exp(3) = 0, poly_c(2:9) = 0, poly_cut = 0
    real(dp), allocatable :: spl_r(:, :), spl_c(:, :)   ! (2, nspl) interval ends; (0:5, nspl) coefficients
  end type skf_t

contains

  !> Numbers on an SKF line; commas and 'n*value' repeats allowed. ok = .false. if a token is not numeric
  subroutine parse_numbers(line, vals, n, ok)
    character(len=*), intent(in) :: line
    real(dp), intent(out) :: vals(:)
    integer, intent(out) :: n
    logical, intent(out) :: ok
    character(len=len(line)) :: buf
    character(len=128) :: tok
    integer :: i, j, k, nrep, ios, star
    real(dp) :: v
    buf = line
    do i = 1, len(buf)
      if (buf(i:i) == ',' .or. buf(i:i) == achar(9)) buf(i:i) = ' '
    end do
    n = 0; ok = .true.
    i = 1
    do
      do while (i <= len(buf))
        if (buf(i:i) /= ' ') exit
        i = i + 1
      end do
      if (i > len(buf)) exit
      j = i
      do while (j <= len(buf))
        if (buf(j:j) == ' ') exit
        j = j + 1
      end do
      tok = buf(i:j - 1)
      star = index(tok, '*')
      if (star > 0) then
        read(tok(1:star - 1), *, iostat=ios) nrep
        if (ios /= 0) then; ok = .false.; return; end if
        read(tok(star + 1:), *, iostat=ios) v
        if (ios /= 0) then; ok = .false.; return; end if
        do k = 1, nrep
          n = n + 1
          if (n <= size(vals)) vals(n) = v
        end do
      else
        read(tok, *, iostat=ios) v
        if (ios /= 0) then; ok = .false.; return; end if
        n = n + 1
        if (n <= size(vals)) vals(n) = v
      end if
      i = j
    end do
  end subroutine parse_numbers

  subroutine skf_read(path, homonuclear, t)
    character(len=*), intent(in) :: path
    logical, intent(in) :: homonuclear
    type(skf_t), intent(out) :: t
    character(len=8192) :: line
    real(dp) :: vals(80)
    real(dp), allocatable :: rows(:, :)
    integer :: u, ios, n, ngrid_hdr, nrow, c, l1, l2, m
    logical :: ok, first
    character(len=3) :: name

    t%path = path
    open(newunit=u, file=path, status='old', action='read', iostat=ios)
    if (ios /= 0) call fatal('cannot open SKF file '//trim(path))
    ! --- header
    call next_line(u, line, ios)
    t%extended = (adjustl(line(1:1)) == '@') .or. (index(adjustl(line), '@') == 1)
    if (t%extended) call next_line(u, line, ios)
    call parse_numbers(line, vals, n, ok)
    if (.not. ok .or. n < 2) call fatal('bad grid line in '//trim(path))
    t%dr = vals(1); ngrid_hdr = nint(vals(2))
    if (homonuclear) then
      call next_line(u, line, ios)
      call parse_numbers(line, vals, n, ok)
      if (t%extended) then       ! Ef Ed Ep Es SPE Uf Ud Up Us ff fd fp fs
        t%eps(3:0:-1) = vals(1:4); t%hubbard(3:0:-1) = vals(6:9); t%occ(3:0:-1) = vals(10:13)
      else                       ! Ed Ep Es SPE Ud Up Us fd fp fs
        t%eps(2:0:-1) = vals(1:3); t%hubbard(2:0:-1) = vals(5:7); t%occ(2:0:-1) = vals(8:10)
      end if
    end if
    call next_line(u, line, ios)                    ! mass / repulsive polynomial line
    call parse_numbers(line, vals, n, ok)
    if (ok .and. n >= 10) then
      t%mass = vals(1); t%poly_c(2:9) = vals(2:9); t%poly_cut = vals(10)
    end if
    ! --- table
    t%ncol = merge(20, 10, t%extended)
    allocate(rows(2 * t%ncol, ngrid_hdr))
    nrow = 0
    first = .true.
    do while (nrow < ngrid_hdr)
      call next_line(u, line, ios)
      if (ios /= 0) exit
      if (index(adjustl(line), 'Spline') == 1 .or. index(adjustl(line), 'spline') == 1) exit
      call parse_numbers(line, vals, n, ok)
      if (.not. ok .or. n /= 2 * t%ncol) exit
      nrow = nrow + 1
      rows(:, nrow) = vals(1:2 * t%ncol)
    end do
    call read_spline(u, t)
    close(u)
    if (nrow < n_inter) call fatal('too few table rows in '//trim(path))
    t%ngrid = nrow
    allocate(t%H(nrow, t%ncol), t%S(nrow, t%ncol))
    t%H = transpose(rows(1:t%ncol, 1:nrow))
    t%S = transpose(rows(t%ncol + 1:2 * t%ncol, 1:nrow))
    t%colidx = 0
    do c = 1, t%ncol
      if (t%extended) then
        name = ext_cols(c)
      else
        name = simple_cols(c)
      end if
      l1 = index('spdf', name(1:1)) - 1
      l2 = index('spdf', name(2:2)) - 1
      read(name(3:3), *) m
      t%colidx(l1, l2, m) = c
    end do
  end subroutine skf_read

  !> 'Spline' block: nInt cutoff / a1 a2 a3 / nInt lines 'r0 r1 c0 c1 c2 c3' (last one up to c5)
  subroutine read_spline(u, t)
    integer, intent(in) :: u
    type(skf_t), intent(inout) :: t
    character(len=8192) :: line
    real(dp) :: vals(80)
    integer :: ios, n, i
    logical :: ok
    rewind(u)
    do
      call next_line(u, line, ios)
      if (ios /= 0) return
      if (index(adjustl(line), 'Spline') == 1 .or. index(adjustl(line), 'spline') == 1) exit
    end do
    call next_line(u, line, ios)
    if (ios /= 0) return                            ! empty Spline block: no repulsive
    call parse_numbers(line, vals, n, ok)
    if (.not. ok .or. n < 2) call fatal('bad Spline header in '//trim(t%path))
    t%nspl = nint(vals(1)); t%spl_cut = vals(2)
    call next_line(u, line, ios); call parse_numbers(line, vals, n, ok)
    t%spl_exp = vals(1:3)
    allocate(t%spl_r(2, t%nspl), t%spl_c(0:5, t%nspl))
    t%spl_c = 0
    do i = 1, t%nspl
      call next_line(u, line, ios); call parse_numbers(line, vals, n, ok)
      if (ios /= 0 .or. .not. ok .or. n < 6) call fatal('bad Spline line in '//trim(t%path))
      t%spl_r(:, i) = vals(1:2)
      t%spl_c(0:min(5, n - 3), i) = vals(3:min(8, n))
    end do
    t%has_spline = .true.
  end subroutine read_spline

  !> Pair repulsive energy e(r) and de/dr (hartree, bohr)
  subroutine skf_repulsive(t, r, e, de)
    type(skf_t), intent(in) :: t
    real(dp), intent(in) :: r
    real(dp), intent(out) :: e, de
    integer :: i, k
    real(dp) :: x
    e = 0.0_dp; de = 0.0_dp
    if (t%has_spline) then
      if (r >= t%spl_cut) return
      if (r < t%spl_r(1, 1)) then
        e = exp(-t%spl_exp(1) * r + t%spl_exp(2)) + t%spl_exp(3)
        de = -t%spl_exp(1) * exp(-t%spl_exp(1) * r + t%spl_exp(2))
        return
      end if
      do i = 1, t%nspl
        if (r < t%spl_r(2, i) .or. i == t%nspl) exit
      end do
      x = r - t%spl_r(1, i)
      do k = 5, 0, -1
        e = e * x + t%spl_c(k, i)
      end do
      do k = 5, 1, -1
        de = de * x + k * t%spl_c(k, i)
      end do
    else if (t%poly_cut > 0.0_dp .and. r < t%poly_cut) then
      x = t%poly_cut - r
      do k = 2, 9
        e = e + t%poly_c(k) * x**k
        de = de - k * t%poly_c(k) * x**(k - 1)
      end do
    end if
  end subroutine skf_repulsive

  subroutine next_line(u, line, ios)
    integer, intent(in) :: u
    character(len=*), intent(out) :: line
    integer, intent(out) :: ios
    do
      read(u, '(a)', iostat=ios) line
      if (ios /= 0) return
      if (len_trim(line) > 0) return
    end do
  end subroutine next_line

  integer function skf_col(t, l1, l2, m)
    type(skf_t), intent(in) :: t
    integer, intent(in) :: l1, l2, m
    skf_col = t%colidx(l1, l2, m)
  end function skf_col

  real(dp) function skf_rmax(t)
    type(skf_t), intent(in) :: t
    skf_rmax = t%ngrid * t%dr + dist_fudge
  end function skf_rmax

  !> All H and S columns at distance r (bohr)
  subroutine skf_interp(t, r, h, s)
    type(skf_t), intent(in) :: t
    real(dp), intent(in) :: r
    real(dp), intent(out) :: h(:), s(:)
    real(dp) :: rlast, y0(2 * t%ncol), y1(2 * t%ncol), y2(2 * t%ncol), v(2 * t%ncol), dy(2 * t%ncol), d2y(2 * t%ncol)
    integer :: ind, ilast
    h = 0.0_dp; s = 0.0_dp
    if (r >= skf_rmax(t)) return
    rlast = t%ngrid * t%dr
    if (r <= rlast) then
      ind = int(r / t%dr)
      ilast = max(min(t%ngrid, ind + n_right), n_inter)
      call poly(t, ilast, r, v)
    else
      call poly(t, t%ngrid, rlast - delta_r, y0)
      y1(1:t%ncol) = t%H(t%ngrid, :); y1(t%ncol + 1:) = t%S(t%ngrid, :)
      call poly(t, t%ngrid, rlast + delta_r, y2)
      dy = (y2 - y0) / (2.0_dp * delta_r)
      d2y = (y2 + y0 - 2.0_dp * y1) / delta_r**2
      v = poly5_to_zero(y1, dy, d2y, r - skf_rmax(t), -dist_fudge)
    end if
    h(1:t%ncol) = v(1:t%ncol)
    s(1:t%ncol) = v(t%ncol + 1:)
  end subroutine skf_interp

  subroutine poly(t, ilast, r, v)
    type(skf_t), intent(in) :: t
    integer, intent(in) :: ilast
    real(dp), intent(in) :: r
    real(dp), intent(out) :: v(:)
    real(dp) :: xa(n_inter), w(n_inter)
    integer :: j, m, i0
    i0 = ilast - n_inter
    do j = 1, n_inter
      xa(j) = (i0 + j) * t%dr
    end do
    w = 1.0_dp
    do j = 1, n_inter
      do m = 1, n_inter
        if (m /= j) w(j) = w(j) * (r - xa(m)) / (xa(j) - xa(m))
      end do
    end do
    v(1:t%ncol) = matmul(w, t%H(i0 + 1:ilast, :))
    v(t%ncol + 1:2 * t%ncol) = matmul(w, t%S(i0 + 1:ilast, :))
  end subroutine poly

  elemental real(dp) function poly5_to_zero(y0, dy0, d2y0, x, dx)
    real(dp), intent(in) :: y0, dy0, d2y0, x, dx
    real(dp) :: a1, a2, d, e, f, t
    a1 = dy0 * dx; a2 = d2y0 * dx * dx
    d = 10.0_dp * y0 - 4.0_dp * a1 + 0.5_dp * a2
    e = -15.0_dp * y0 + 7.0_dp * a1 - 1.0_dp * a2
    f = 6.0_dp * y0 - 3.0_dp * a1 + 0.5_dp * a2
    t = x / dx
    poly5_to_zero = ((f * t + e) * t + d) * t**3
  end function poly5_to_zero

end module skal_skf
