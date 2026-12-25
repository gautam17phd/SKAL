!> Window + Sternheimer evaluation of L_itin and Omega for a state n of a window W, without the
!> eigenvectors outside W:
!>   r(Y) = sum_{m not in W} c_m c_m^+ Y / (e_n - e_m)  from  (e_n S - H) r = (1 - S C_W C_W^+) Y
!>   P(Y) = S^-1 Y - C_W C_W^+ Y,    R(Y) = S^-1 H S^-1 Y - C_W E_W C_W^+ Y
!> with p_a = dH_a c_n - e_n/2 dS_a c_n, h_a = dS_a c_n (see the paper, Section 2.4).
!> This module contains the formulas with a DENSE reference backend (LU of the dense matrices), used to
!> validate them against the full sum over states. The production backend for large cells (sparse
!> shift-invert eigensolver + sparse LU or preconditioned iterative solves, e.g. MUMPS/ARPACK) plugs in
!> by replacing solve_S, solve_shifted and the window eigensolver.
module skal_sternheimer
  use skal_kinds, only: dp, imag1, fatal
  use skal_model, only: model_t, model_dhk
  use skal_response, only: kstate_t, degtol
  implicit none
  private
  public :: stern_moments

contains

  !> L_itin and Omega of state n (global index, inside the window w0..w0+nw-1) of the solved kstate ks
  subroutine stern_moments(m, ks, w0, nw, n, L, Om)
    type(model_t), intent(in) :: m
    type(kstate_t), intent(in) :: ks
    integer, intent(in) :: w0, nw, n
    real(dp), intent(out) :: L, Om
    real(dp), parameter :: eta = 1.0e-9_dp
    complex(dp), allocatable :: dH(:, :, :), dS(:, :, :), CW(:, :), X(:, :), rX(:, :), PX(:, :), RmX(:, :), &
                                SLU(:, :), ALU(:, :), tmp(:, :)
    integer, allocatable :: ipS(:), ipA(:)
    real(dp), allocatable :: EW(:)
    complex(dp) :: z, T1, T2
    real(dp) :: en
    integer :: nn, mm, info, a
    nn = ks%n
    en = ks%e(n)
    allocate(dH(nn, nn, 2), dS(nn, nn, 2), CW(nn, nw), EW(nw), X(nn, 4), rX(nn, 4), PX(nn, 4), RmX(nn, 4), &
             SLU(nn, nn), ALU(nn, nn), tmp(nn, 4), ipS(nn), ipA(nn))
    CW = ks%C(:, w0:w0 + nw - 1)
    EW = ks%e(w0:w0 + nw - 1)
    ! ---- explicit part over the window
    L = 0.0_dp; Om = 0.0_dp
    do mm = w0, w0 + nw - 1
      if (abs(ks%e(mm) - en) <= degtol) cycle
      z = ks%v(n, mm, 1) * ks%v(mm, n, 2) - ks%v(n, mm, 2) * ks%v(mm, n, 1)
      L = L + aimag(z) / (en - ks%e(mm))
      Om = Om - 2.0_dp * aimag(ks%v(n, mm, 1) * ks%v(mm, n, 2)) / (en - ks%e(mm))**2
    end do
    ! ---- vectors p_x, p_y, h_x, h_y
    call model_dhk(m, ks%k, dH, dS)
    do a = 1, 2
      X(:, 2 + a) = matmul(dS(:, :, a), ks%C(:, n))
      X(:, a) = matmul(dH(:, :, a), ks%C(:, n)) - 0.5_dp * en * X(:, 2 + a)
    end do
    ! ---- backend: S^-1 and (e_n + i eta) S - H by dense LU
    SLU = ks%S
    call zgetrf(nn, nn, SLU, nn, ipS, info)
    if (info /= 0) call fatal('LU of S failed')
    ALU = cmplx(en, eta, dp) * ks%S - ks%H
    call zgetrf(nn, nn, ALU, nn, ipA, info)
    if (info /= 0) call fatal('LU of shifted matrix failed')
    ! r(X): rhs = (1 - S C_W C_W^+) X, solve, project out the window
    tmp = X - matmul(ks%S, matmul(CW, matmul(conjg(transpose(CW)), X)))
    call zgetrs('N', nn, 4, ALU, nn, ipA, tmp, nn, info)
    rX = tmp - matmul(CW, matmul(conjg(transpose(CW)), matmul(ks%S, tmp)))
    ! P(X) and R(X)
    tmp = X
    call zgetrs('N', nn, 4, SLU, nn, ipS, tmp, nn, info)
    PX = tmp - matmul(CW, matmul(conjg(transpose(CW)), X))
    tmp = matmul(ks%H, tmp)
    call zgetrs('N', nn, 4, SLU, nn, ipS, tmp, nn, info)
    RmX = tmp - matmul(CW, spread(EW, 2, 4) * matmul(conjg(transpose(CW)), X))
    ! ---- complement sums (indices: 1 = p_x, 2 = p_y, 3 = h_x, 4 = h_y)
    T1 = B1(1, 2) - 0.5_dp * (en * B1(3, 2) - BP(3, 2) + en * B1(1, 4) - BP(1, 4)) &
         + 0.25_dp * (en**2 * B1(3, 4) - en * BP(3, 4) - BR(3, 4))
    T2 = B2(1, 2) - 0.5_dp * (en * B2(3, 2) - B1(3, 2) + en * B2(1, 4) - B1(1, 4)) &
         + 0.25_dp * (en**2 * B2(3, 4) - 2.0_dp * en * B1(3, 4) + BP(3, 4))
    L = L + 2.0_dp * aimag(T1)
    Om = Om - 2.0_dp * aimag(T2)
  contains
    complex(dp) function B1(i, j)
      integer, intent(in) :: i, j
      B1 = dot_product(X(:, i), rX(:, j))
    end function B1
    complex(dp) function BP(i, j)
      integer, intent(in) :: i, j
      BP = dot_product(X(:, i), PX(:, j))
    end function BP
    complex(dp) function BR(i, j)
      integer, intent(in) :: i, j
      BR = dot_product(X(:, i), RmX(:, j))
    end function BR
    complex(dp) function B2(i, j)
      integer, intent(in) :: i, j
      B2 = dot_product(rX(:, i), matmul(ks%S, rX(:, j)))
    end function B2
  end subroutine stern_moments

end module skal_sternheimer
