!> Eigenstates at one k and the response quantities built from the analytic velocity matrix
!>   v^a_nm = c_n^+ [dH_a - (e_n + e_m)/2 dS_a] c_m          (a = x, y; atomic units)
!>   L_itin(n) = (1/i) sum_{m/=n} (v^x_nm v^y_mn - v^y_nm v^x_mn) / (e_n - e_m)
!>   L_atom(n) = c_n^+ Lz_onsite c_n,   Sigma(n) = c_n^+ (sigma_z (x) S) c_n,   g = L_itin + L_atom + Sigma
!>   Omega(n)  = -2 Im sum_{m/=n} v^x_nm v^y_mn / (e_n - e_m)^2           (bohr^2)
!>   Omega_s   = -2 Im sum_{n occ, m unocc} j_nm v^y_mn / (e_n - e_m)^2, j = {Sigma, v^x}/2
!>   P+- = (v^x_cv +- i v^y_cv)/sqrt(2),  eta = (|P+|^2 - |P-|^2)/(|P+|^2 + |P-|^2)
!> Degenerate sets are rotated to eigenstates of Sigma (SOC) or L_atom (no SOC), which resolves
!> valleys folded onto the same k; partners inside a set are left out of the sums.
module skal_response
  use skal_kinds, only: dp, imag1, fatal
  use skal_model, only: model_t, model_hk, model_dhk, model_lz_onsite, model_sigma_z
  implicit none
  private
  public :: kstate_t, solve_k, resolve_degenerate, compute_velocity, l_itin, omega_n, &
            expect_diag, spin_berry, optical, degtol

  real(dp), parameter :: degtol = 1.0e-6_dp

  type :: kstate_t
    integer :: n = 0
    real(dp) :: k(3) = 0.0_dp
    real(dp), allocatable :: e(:)
    complex(dp), allocatable :: C(:, :), S(:, :), H(:, :), v(:, :, :)
    real(dp), allocatable :: latom(:), sigma(:)
  end type kstate_t

contains

  !> Diagonalise H(k) c = e S(k) c. vectors=.false.: eigenvalues only.
  subroutine solve_k(m, k, ks, vectors)
    type(model_t), intent(in) :: m
    real(dp), intent(in) :: k(3)
    type(kstate_t), intent(inout) :: ks
    logical, intent(in) :: vectors
    complex(dp), allocatable :: A(:, :), B(:, :), work(:)
    real(dp), allocatable :: rwork(:)
    integer, allocatable :: iwork(:)
    integer :: n, info, lwork, lrwork, liwork
    complex(dp) :: wq(1)
    real(dp) :: rq(1)
    integer :: iq(1)
    character :: jobz
    n = m%nstates
    ks%n = n; ks%k = k
    if (allocated(ks%e)) deallocate(ks%e)
    allocate(ks%e(n), A(n, n), B(n, n))
    call model_hk(m, k, A, B)
    if (vectors) then
      if (allocated(ks%S)) deallocate(ks%S)
      if (allocated(ks%H)) deallocate(ks%H)
      allocate(ks%S(n, n), ks%H(n, n))
      ks%S = B; ks%H = A
    end if
    jobz = merge('V', 'N', vectors)
    call zhegvd(1, jobz, 'U', n, A, n, B, n, ks%e, wq, -1, rq, -1, iq, -1, info)
    lwork = int(real(wq(1))); lrwork = int(rq(1)); liwork = iq(1)
    allocate(work(lwork), rwork(lrwork), iwork(liwork))
    call zhegvd(1, jobz, 'U', n, A, n, B, n, ks%e, work, lwork, rwork, lrwork, iwork, liwork, info)
    if (info /= 0) call fatal('zhegvd failed (S not positive definite?)')
    if (vectors) then
      if (allocated(ks%C)) deallocate(ks%C)
      call move_alloc(A, ks%C)
    end if
  end subroutine solve_k

  !> Rotate degenerate sets to eigenstates of Sigma (SOC) or L_atom (no SOC); fill latom, sigma.
  !> With lo, hi only the sets touching states lo..hi are rotated and only their latom, sigma are filled
  !> (cost ~ n^2 (hi - lo) instead of n^3); sums over the other states are invariant under such rotations.
  subroutine resolve_degenerate(m, ks, lo, hi)
    type(model_t), intent(in) :: m
    type(kstate_t), intent(inout) :: ks
    integer, intent(in), optional :: lo, hi
    complex(dp), allocatable :: Op(:, :), OC(:, :), M2(:, :), work(:), Lz(:, :), Sz(:, :)
    real(dp), allocatable :: w(:), rwork(:)
    integer :: i, j, n, g, info, lwork, wa, wb, nw
    n = ks%n
    wa = 1; wb = n
    if (present(lo)) wa = max(1, lo)
    if (present(hi)) wb = min(n, hi)
    do while (wa > 1)                                     ! extend to complete degenerate sets
      if (ks%e(wa) - ks%e(wa - 1) >= degtol) exit
      wa = wa - 1
    end do
    do while (wb < n)
      if (ks%e(wb + 1) - ks%e(wb) >= degtol) exit
      wb = wb + 1
    end do
    nw = wb - wa + 1
    allocate(Lz(n, n), Sz(n, n), OC(n, nw))
    call model_lz_onsite(m, Lz)
    if (m%soc) then
      call model_sigma_z(m, ks%S, Sz)
    else
      Sz = 0
    end if
    allocate(Op(n, n))
    if (m%soc) then
      Op = Sz
    else
      Op = Lz
    end if
    i = wa
    do while (i <= wb)
      j = i
      do while (j < wb)
        if (ks%e(j + 1) - ks%e(j) >= degtol) exit
        j = j + 1
      end do
      g = j - i + 1
      if (g > 1) then
        allocate(M2(g, g), w(g), rwork(3 * g), work(4 * g))
        M2 = matmul(conjg(transpose(ks%C(:, i:j))), matmul(Op, ks%C(:, i:j)))
        M2 = 0.5_dp * (M2 + conjg(transpose(M2)))
        lwork = 4 * g
        call zheev('V', 'U', g, M2, g, w, work, lwork, rwork, info)
        ks%C(:, i:j) = matmul(ks%C(:, i:j), M2)
        deallocate(M2, w, rwork, work)
      end if
      i = j + 1
    end do
    if (allocated(ks%latom)) deallocate(ks%latom, ks%sigma)
    allocate(ks%latom(n), ks%sigma(n))
    ks%latom = 0.0_dp; ks%sigma = 0.0_dp
    call zgemm('N', 'N', n, nw, n, (1.0_dp, 0.0_dp), Lz, n, ks%C(:, wa:wb), n, (0.0_dp, 0.0_dp), OC, n)
    do i = wa, wb
      ks%latom(i) = real(dot_product(ks%C(:, i), OC(:, i - wa + 1)))
    end do
    if (m%soc) then
      call zgemm('N', 'N', n, nw, n, (1.0_dp, 0.0_dp), Sz, n, ks%C(:, wa:wb), n, (0.0_dp, 0.0_dp), OC, n)
      do i = wa, wb
        ks%sigma(i) = real(dot_product(ks%C(:, i), OC(:, i - wa + 1)))
      end do
    end if
  end subroutine resolve_degenerate

  !> Velocity matrix v(n, n, 2). With lo, hi only rows and columns lo..hi are filled (v is Hermitian):
  !> enough for l_itin, omega_n and optical of states in lo..hi, at cost ~ n^2 (hi - lo) instead of n^3.
  subroutine compute_velocity(m, ks, lo, hi)
    type(model_t), intent(in) :: m
    type(kstate_t), intent(inout) :: ks
    integer, intent(in), optional :: lo, hi
    complex(dp), allocatable :: dH(:, :, :), dS(:, :, :), T(:, :), A(:, :), B(:, :)
    integer :: n, ia, i, j, wa, wb, nw
    n = ks%n
    wa = 1; wb = n
    if (present(lo)) wa = max(1, lo)
    if (present(hi)) wb = min(n, hi)
    nw = wb - wa + 1
    allocate(dH(n, n, 2), dS(n, n, 2), T(nw, n), A(nw, n), B(nw, n))
    call model_dhk(m, ks%k, dH, dS)
    if (allocated(ks%v)) deallocate(ks%v)
    allocate(ks%v(n, n, 2))
    if (nw < n) ks%v = 0
    do ia = 1, 2
      ! rows wa..wb:  C_W^+ dH C  and  C_W^+ dS C
      call zgemm('C', 'N', nw, n, n, (1.0_dp, 0.0_dp), ks%C(:, wa:wb), n, dH(:, :, ia), n, (0.0_dp, 0.0_dp), T, nw)
      call zgemm('N', 'N', nw, n, n, (1.0_dp, 0.0_dp), T, nw, ks%C, n, (0.0_dp, 0.0_dp), A, nw)
      call zgemm('C', 'N', nw, n, n, (1.0_dp, 0.0_dp), ks%C(:, wa:wb), n, dS(:, :, ia), n, (0.0_dp, 0.0_dp), T, nw)
      call zgemm('N', 'N', nw, n, n, (1.0_dp, 0.0_dp), T, nw, ks%C, n, (0.0_dp, 0.0_dp), B, nw)
      do j = 1, n
        do i = wa, wb
          ks%v(i, j, ia) = A(i - wa + 1, j) - 0.5_dp * (ks%e(i) + ks%e(j)) * B(i - wa + 1, j)
        end do
      end do
      if (nw < n) then                                   ! columns from Hermiticity
        do j = wa, wb
          ks%v(:, j, ia) = conjg(ks%v(j, :, ia))
        end do
      end if
    end do
  end subroutine compute_velocity

  real(dp) function l_itin(ks, n)
    type(kstate_t), intent(in) :: ks
    integer, intent(in) :: n
    integer :: mm
    complex(dp) :: z
    l_itin = 0.0_dp
    do mm = 1, ks%n
      if (abs(ks%e(mm) - ks%e(n)) <= degtol) cycle
      z = ks%v(n, mm, 1) * ks%v(mm, n, 2) - ks%v(n, mm, 2) * ks%v(mm, n, 1)
      l_itin = l_itin + aimag(z) / (ks%e(n) - ks%e(mm))
    end do
  end function l_itin

  real(dp) function omega_n(ks, n)
    type(kstate_t), intent(in) :: ks
    integer, intent(in) :: n
    integer :: mm
    omega_n = 0.0_dp
    do mm = 1, ks%n
      if (abs(ks%e(mm) - ks%e(n)) <= degtol) cycle
      omega_n = omega_n - 2.0_dp * aimag(ks%v(n, mm, 1) * ks%v(mm, n, 2)) / (ks%e(n) - ks%e(mm))**2
    end do
  end function omega_n

  !> Re <c_n | A | c_n> for a dense operator A
  real(dp) function expect_diag(ks, A, n)
    type(kstate_t), intent(in) :: ks
    complex(dp), intent(in) :: A(:, :)
    integer, intent(in) :: n
    expect_diag = real(dot_product(ks%C(:, n), matmul(A, ks%C(:, n))))
  end function expect_diag

  !> Spin Berry curvature of the nocc lowest states (bohr^2); requires SOC
  real(dp) function spin_berry(m, ks, nocc)
    type(model_t), intent(in) :: m
    type(kstate_t), intent(in) :: ks
    integer, intent(in) :: nocc
    complex(dp), allocatable :: Sz(:, :), T(:, :), Sig(:, :), js(:, :)
    integer :: n, i, j
    n = ks%n
    spin_berry = 0.0_dp
    if (.not. m%soc) return
    allocate(Sz(n, n), T(n, n), Sig(n, n), js(n, n))
    call model_sigma_z(m, ks%S, Sz)
    call zgemm('N', 'N', n, n, n, (1.0_dp, 0.0_dp), Sz, n, ks%C, n, (0.0_dp, 0.0_dp), T, n)
    call zgemm('C', 'N', n, n, n, (1.0_dp, 0.0_dp), ks%C, n, T, n, (0.0_dp, 0.0_dp), Sig, n)
    js = 0.5_dp * (matmul(Sig, ks%v(:, :, 1)) + matmul(ks%v(:, :, 1), Sig))
    do i = 1, nocc
      do j = nocc + 1, n
        spin_berry = spin_berry - 2.0_dp * aimag(js(i, j) * ks%v(j, i, 2)) / (ks%e(i) - ks%e(j))**2
      end do
    end do
  end function spin_berry

  !> |P+|^2, |P-|^2 (atomic units) and eta for the transition i -> j
  subroutine optical(ks, i, j, pp, pm, eta)
    type(kstate_t), intent(in) :: ks
    integer, intent(in) :: i, j
    real(dp), intent(out) :: pp, pm, eta
    pp = abs((ks%v(j, i, 1) + imag1 * ks%v(j, i, 2)) / sqrt(2.0_dp))**2
    pm = abs((ks%v(j, i, 1) - imag1 * ks%v(j, i, 2)) / sqrt(2.0_dp))**2
    if (pp + pm > 1.0e-14_dp) then
      eta = (pp - pm) / (pp + pm)
    else
      eta = 0.0_dp
    end if
  end subroutine optical

end module skal_response
