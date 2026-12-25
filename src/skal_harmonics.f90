!> Real (tesseral) spherical harmonics in DFTB+ order and sign convention, real Wigner rotation
!> matrices D^l(Q) with Y_l(Q u) = D^l(Q) Y_l(u), and angular-momentum matrices in the real basis.
!>   p: y z x     d: xy yz z2 xz x2-y2     f: y(3x2-y2) xyz yz2 z3 xz2 z(x2-y2) x(x2-3y2)
module skal_harmonics
  use skal_kinds, only: dp, pi, imag1, fatal
  implicit none
  private
  public :: harmonics_init, real_harmonics, wigner, rotation_z_to, lmat_x, lmat_y, lmat_z

  integer, parameter :: npts = 24
  real(dp) :: pts(3, npts)
  real(dp) :: ainv(7, npts, 0:3)          ! pseudo-inverse of Y_l(pts), (2l+1) x npts
  complex(dp), save :: lx(7, 7, 0:3), ly(7, 7, 0:3), lz(7, 7, 0:3)
  logical :: ready = .false.

contains

  subroutine harmonics_init()
    integer :: i, l, n, info
    real(dp) :: z, r, phi, y(7), A(npts, 7), AtA(7, 7), rhs(7, npts)
    integer :: ipiv(7)
    if (ready) return
    do i = 1, npts                        ! Fibonacci sphere: deterministic, well spread
      z = 1.0_dp - (2.0_dp * i - 1.0_dp) / npts
      r = sqrt(max(0.0_dp, 1.0_dp - z * z))
      phi = pi * (3.0_dp - sqrt(5.0_dp)) * i
      pts(:, i) = [r * cos(phi), r * sin(phi), z]
    end do
    ainv = 0.0_dp
    do l = 0, 3
      n = 2 * l + 1
      do i = 1, npts
        call real_harmonics(l, pts(:, i), y)
        A(i, 1:n) = y(1:n)
      end do
      AtA(1:n, 1:n) = matmul(transpose(A(:, 1:n)), A(:, 1:n))
      rhs(1:n, :) = transpose(A(:, 1:n))
      call dgesv(n, npts, AtA, 7, ipiv, rhs, 7, info)
      if (info /= 0) call fatal('harmonics_init: singular fit')
      ainv(1:n, :, l) = rhs(1:n, :)
    end do
    ready = .true.
    lx = 0; ly = 0; lz = 0
    do l = 1, 3
      call generator(l, 1, lx(:, :, l))
      call generator(l, 2, ly(:, :, l))
      call generator(l, 3, lz(:, :, l))
    end do
  end subroutine harmonics_init

  !> Orthonormal real harmonics Y_{l,m}, m = -l..l, at the unit vector u; y(1:2l+1)
  pure subroutine real_harmonics(l, u, y)
    integer, intent(in) :: l
    real(dp), intent(in) :: u(3)
    real(dp), intent(out) :: y(7)
    real(dp) :: x, yy, z
    x = u(1); yy = u(2); z = u(3)
    y = 0.0_dp
    select case (l)
    case (0)
      y(1) = 0.5_dp / sqrt(pi)
    case (1)
      y(1:3) = sqrt(3.0_dp / (4.0_dp * pi)) * [yy, z, x]
    case (2)
      y(1) = 0.5_dp * sqrt(15.0_dp / pi) * x * yy
      y(2) = 0.5_dp * sqrt(15.0_dp / pi) * yy * z
      y(3) = 0.25_dp * sqrt(5.0_dp / pi) * (3.0_dp * z * z - 1.0_dp)
      y(4) = 0.5_dp * sqrt(15.0_dp / pi) * x * z
      y(5) = 0.25_dp * sqrt(15.0_dp / pi) * (x * x - yy * yy)
    case (3)
      y(1) = 0.25_dp * sqrt(35.0_dp / (2.0_dp * pi)) * yy * (3.0_dp * x * x - yy * yy)
      y(2) = 0.5_dp * sqrt(105.0_dp / pi) * x * yy * z
      y(3) = 0.25_dp * sqrt(21.0_dp / (2.0_dp * pi)) * yy * (5.0_dp * z * z - 1.0_dp)
      y(4) = 0.25_dp * sqrt(7.0_dp / pi) * z * (5.0_dp * z * z - 3.0_dp)
      y(5) = 0.25_dp * sqrt(21.0_dp / (2.0_dp * pi)) * x * (5.0_dp * z * z - 1.0_dp)
      y(6) = 0.25_dp * sqrt(105.0_dp / pi) * z * (x * x - yy * yy)
      y(7) = 0.25_dp * sqrt(35.0_dp / (2.0_dp * pi)) * x * (x * x - 3.0_dp * yy * yy)
    end select
  end subroutine real_harmonics

  !> D^l(Q), (2l+1) x (2l+1), exact (the harmonics of one l span a rotation-invariant space)
  subroutine wigner(l, Q, D)
    integer, intent(in) :: l
    real(dp), intent(in) :: Q(3, 3)
    real(dp), intent(out) :: D(7, 7)
    real(dp) :: B(npts, 7), y(7)
    integer :: i, n
    n = 2 * l + 1
    D = 0.0_dp
    if (l == 0) then
      D(1, 1) = 1.0_dp
      return
    end if
    do i = 1, npts
      call real_harmonics(l, matmul(Q, pts(:, i)), y)
      B(i, 1:n) = y(1:n)
    end do
    D(1:n, 1:n) = transpose(matmul(ainv(1:n, :, l), B(:, 1:n)))
  end subroutine wigner

  !> Rotation Q with Q z = u/|u|
  pure function rotation_z_to(u) result(Q)
    real(dp), intent(in) :: u(3)
    real(dp) :: Q(3, 3), w(3), v(3), c, vx(3, 3)
    integer :: i
    w = u / norm2(u)
    c = w(3)
    v = [-w(2), w(1), 0.0_dp]
    Q = 0.0_dp
    do i = 1, 3
      Q(i, i) = 1.0_dp
    end do
    if (norm2(v) < 1.0e-12_dp) then
      if (c < 0.0_dp) then
        Q(2, 2) = -1.0_dp; Q(3, 3) = -1.0_dp
      end if
      return
    end if
    vx = reshape([0.0_dp, v(3), -v(2), -v(3), 0.0_dp, v(1), v(2), -v(1), 0.0_dp], [3, 3])
    Q = Q + vx + matmul(vx, vx) / (1.0_dp + c)
  end function rotation_z_to

  !> L_a = i dD(R_a(t))/dt at t = 0 (D(R_a(t)) = exp(-i t L_a)), 4th-order central difference
  subroutine generator(l, axis, gen)
    integer, intent(in) :: l, axis
    complex(dp), intent(out) :: gen(7, 7)
    real(dp), parameter :: h = 1.0e-3_dp
    real(dp) :: Dp1(7, 7), Dm1(7, 7), Dp2(7, 7), Dm2(7, 7)
    call wigner(l, rot(axis, h), Dp1)
    call wigner(l, rot(axis, -h), Dm1)
    call wigner(l, rot(axis, 2 * h), Dp2)
    call wigner(l, rot(axis, -2 * h), Dm2)
    gen = imag1 * (8.0_dp * (Dp1 - Dm1) - (Dp2 - Dm2)) / (12.0_dp * h)
  end subroutine generator

  pure function rot(axis, t) result(R)
    integer, intent(in) :: axis
    real(dp), intent(in) :: t
    real(dp) :: R(3, 3), c, s
    c = cos(t); s = sin(t)
    R = 0.0_dp
    select case (axis)
    case (1)
      R = reshape([1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, c, s, 0.0_dp, -s, c], [3, 3])
    case (2)
      R = reshape([c, 0.0_dp, -s, 0.0_dp, 1.0_dp, 0.0_dp, s, 0.0_dp, c], [3, 3])
    case default
      R = reshape([c, s, 0.0_dp, -s, c, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3])
    end select
  end function rot

  function lmat_x(l) result(res)
    integer, intent(in) :: l
    complex(dp) :: res(2 * l + 1, 2 * l + 1)
    res = lx(1:2 * l + 1, 1:2 * l + 1, l)
  end function lmat_x

  function lmat_y(l) result(res)
    integer, intent(in) :: l
    complex(dp) :: res(2 * l + 1, 2 * l + 1)
    res = ly(1:2 * l + 1, 1:2 * l + 1, l)
  end function lmat_y

  function lmat_z(l) result(res)
    integer, intent(in) :: l
    complex(dp) :: res(2 * l + 1, 2 * l + 1)
    res = lz(1:2 * l + 1, 1:2 * l + 1, l)
  end function lmat_z

end module skal_harmonics
