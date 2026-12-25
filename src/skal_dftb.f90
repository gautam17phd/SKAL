!> Self-consistent-charge DFTB for molecules and periodic cells (Ewald, k-points): Mulliken shell charges, gamma-function
!> electrostatics (DFTB2), optional shell-resolved Hubbard U, Fermi (Mermin) smearing, non-collinear spin
!> polarisation in the spinor basis (works with or without spin-orbit coupling), repulsive energy from the
!> SK files, analytic forces, and geometry optimisation (BFGS with step control, or FIRE).
!>
!> Energy (Mermin free energy F = E - T S):
!>   E = Tr(rho H0) + 1/2 sum_ij dq_i gamma_ij dq_j + 1/2 sum_A sum_ll' W_All' m_Al . m_Al' + E_rep
!> H0 includes on-site SOC. Shell populations are Mulliken: q_mu = Re sum_nu S_mu,nu Tr_spin rho_nu,mu.
!> Hamiltonian: H_mu s, nu s' = H0 + 1/2 S_mu,nu [ (V_mu + V_nu) delta_ss' + (V^k_mu + V^k_nu) sigma^k_ss' ]
!>   with V = gamma dq (charge) and V^k = W m^k (spin), per shell.
!> Forces: F_A = -dE/dR_A = -[ Tr(rho dH0) + sum (Y - W_E) dS + dq dq dgamma + dE_rep ], where
!>   W_E is the energy-weighted density matrix and Y the shift-weighted density (see force_pairs).
!> Conventions follow DFTB+ (non-shell-resolved SCC uses the Hubbard U of the first (s) shell), so results
!> can be compared one-to-one with DFTB+ using the same SK files.
module skal_dftb
  use skal_kinds, only: dp, pi, hartree_ev, bohr_ang, imag1, fatal, lsym
  use skal_skf, only: skf_repulsive, skf_rmax
  use skal_model, only: model_t, model_hk, model_set_potential, model_pair_deriv, model_shells, model_move, maxsp
  use skal_parallel, only: par_mine, par_sum_r, par_root, par_wtime
  implicit none
  private
  public :: dftb_opts_t, dftb_res_t, dftb_run, dftb_relax, dftb_print

  type :: dftb_opts_t
    logical :: scc = .true., shell_resolved = .false., spin = .false., forces = .true.
    real(dp) :: charge = 0.0_dp, kT = 0.0_dp, tol = 1.0e-7_dp, mix = 0.2_dp
    integer :: kgrid(3) = 1                                 ! k-point grid (periodic)
    real(dp) :: kshift(3) = 0.0_dp                          ! grid shift, k = (j + shift) / n
    integer :: maxiter = 300, hist = 8, verbose = 0
    real(dp) :: W(0:3, 0:3, maxsp) = 0.0_dp                 ! spin constants (hartree)
    real(dp), allocatable :: init_mag(:, :)                 ! (3, nat) initial moments (electrons)
  end type dftb_opts_t

  type :: dftb_res_t
    logical :: converged = .false.
    integer :: iters = 0, nshell = 0, nstates = 0, nk = 1
    real(dp) :: e_h0 = 0, e_scc = 0, e_spin = 0, e_rep = 0, ts = 0, e_total = 0, e_mermin = 0, e_t0 = 0
    real(dp) :: e_band = 0, ef = 0, nelec = 0
    real(dp), allocatable :: x(:)                           ! mixing vector (shell dq, then shell m^x,y,z)
    real(dp), allocatable :: q(:), dq(:), mag(:, :), f(:, :), eig(:), occ(:), qshell(:)
    real(dp), allocatable :: vorb(:)                        ! SCC charge potential per orbital (hartree)
    real(dp), allocatable :: fill(:)                        ! occupation fraction per state (0..1), all k
  end type dftb_res_t

contains

  ! =================================================================== gamma function (DFTB2)
  real(dp) function gamma_ab(Ua, Ub, R) result(g)
    real(dp), intent(in) :: Ua, Ub, R
    real(dp) :: ta, tb, s, ta2, tb2
    ta = 3.2_dp * Ua; tb = 3.2_dp * Ub
    if (min(ta, tb) < 1.0e-10_dp) then              ! no Hubbard U given: bare Coulomb between sites
      g = 0.0_dp
      if (R > 1.0e-8_dp) g = 1.0_dp / R
      return
    end if
    if (R < 1.0e-8_dp) then
      g = 0.5_dp * (ta * tb / (ta + tb) + ta**2 * tb**2 / (ta + tb)**3)
      return
    end if
    if (abs(ta - tb) < 1.0e-5_dp) then
      ta = 0.5_dp * (ta + tb)
      s = exp(-ta * R) * (1.0_dp / R + 11.0_dp * ta / 16.0_dp + 3.0_dp * ta**2 * R / 16.0_dp + ta**3 * R**2 / 48.0_dp)
    else
      ta2 = ta * ta; tb2 = tb * tb
      s = exp(-ta * R) * (tb2 * tb2 * ta / (2.0_dp * (ta2 - tb2)**2) - (tb2**3 - 3.0_dp * tb2 * tb2 * ta2) / ((ta2 - tb2)**3 * R)) &
        + exp(-tb * R) * (ta2 * ta2 * tb / (2.0_dp * (tb2 - ta2)**2) - (ta2**3 - 3.0_dp * ta2 * ta2 * tb2) / ((tb2 - ta2)**3 * R))
    end if
    g = 1.0_dp / R - s
  end function gamma_ab

  real(dp) function dgamma_ab(Ua, Ub, R) result(dg)
    real(dp), intent(in) :: Ua, Ub, R
    real(dp), parameter :: h = 1.0e-5_dp
    dg = (gamma_ab(Ua, Ub, R + h) - gamma_ab(Ua, Ub, R - h)) / (2.0_dp * h)
  end function dgamma_ab

  ! =================================================================== helpers
  !> generalised Hermitian eigenproblem; H is overwritten by the eigenvectors
  subroutine geneig(H, S, e)
    complex(dp), intent(inout) :: H(:, :)
    complex(dp), intent(in) :: S(:, :)
    real(dp), intent(out) :: e(:)
    complex(dp), allocatable :: B(:, :), work(:)
    real(dp), allocatable :: rwork(:)
    integer, allocatable :: iwork(:)
    complex(dp) :: wq(1)
    real(dp) :: rq(1)
    integer :: iq(1), n, info
    n = size(H, 1)
    allocate(B(n, n)); B = S
    call zhegvd(1, 'V', 'U', n, H, n, B, n, e, wq, -1, rq, -1, iq, -1, info)
    allocate(work(int(real(wq(1)))), rwork(int(rq(1))), iwork(iq(1)))
    call zhegvd(1, 'V', 'U', n, H, n, B, n, e, work, size(work), rwork, size(rwork), iwork, size(iwork), info)
    if (info /= 0) call fatal('zhegvd failed in SCC (overlap not positive definite?)')
  end subroutine geneig

  !> Occupations f in [0, 1] for states e with weights wt (degeneracy x k-point weight), Fermi level ef and
  !> entropy sent (units of kB; sum over states of wt * s(f))
  subroutine fermi(e, wt, ne, kT, f, ef, sent)
    real(dp), intent(in) :: e(:), wt(:), ne, kT
    real(dp), intent(out) :: f(:), ef, sent
    real(dp) :: lo, hi, mu, n, x, wsum
    integer, allocatable :: idx(:)
    integer :: i, it, j, k, ns
    ns = size(e)
    f = 0; sent = 0
    if (kT <= 1.0e-12_dp) then                       ! zero temperature, degenerate levels shared equally
      allocate(idx(ns))
      call sort_index(e, idx)
      n = ne
      i = 1
      do while (i <= ns .and. n > 1.0e-12_dp)
        j = i
        do while (j < ns)
          if (e(idx(j + 1)) - e(idx(i)) > 1.0e-7_dp) exit
          j = j + 1
        end do
        wsum = sum(wt(idx(i:j)))
        x = min(1.0_dp, n / wsum)
        f(idx(i:j)) = x
        n = n - x * wsum
        ef = e(idx(i))
        i = j + 1
      end do
      if (n > 1.0e-8_dp) call fatal('not enough states for the electrons')
      return
    end if
    lo = minval(e) - 50.0_dp * kT - 1.0_dp; hi = maxval(e) + 50.0_dp * kT + 1.0_dp
    do it = 1, 300
      mu = 0.5_dp * (lo + hi)
      n = 0
      do k = 1, ns
        n = n + wt(k) * occ1((e(k) - mu) / kT)
      end do
      if (n > ne) then
        hi = mu
      else
        lo = mu
      end if
      if (hi - lo < 1.0e-15_dp) exit
    end do
    ef = 0.5_dp * (lo + hi)
    do k = 1, ns
      f(k) = occ1((e(k) - ef) / kT)
      if (f(k) > 1.0e-15_dp .and. f(k) < 1.0_dp - 1.0e-15_dp) &
           sent = sent - wt(k) * (f(k) * log(f(k)) + (1.0_dp - f(k)) * log(1.0_dp - f(k)))
    end do
  contains
    real(dp) function occ1(y)
      real(dp), intent(in) :: y
      if (y > 40.0_dp) then
        occ1 = 0.0_dp
      else if (y < -40.0_dp) then
        occ1 = 1.0_dp
      else
        occ1 = 1.0_dp / (1.0_dp + exp(y))
      end if
    end function occ1
  end subroutine fermi

  subroutine sort_index(a, idx)
    real(dp), intent(in) :: a(:)
    integer, intent(out) :: idx(:)
    integer :: i, j, t
    idx = [(i, i = 1, size(a))]
    do i = 2, size(a)                                  ! insertion sort (spectra are nearly sorted per k)
      t = idx(i); j = i - 1
      do while (j >= 1)
        if (a(idx(j)) <= a(t)) exit
        idx(j + 1) = idx(j); j = j - 1
      end do
      idx(j + 1) = t
    end do
  end subroutine sort_index

  !> Pulay/Anderson (DIIS) mixing on the vector x (input) with residual r = x_out - x_in.
  !> The history is restarted when the residual grows well above the best one kept (the extrapolation
  !> has left the linear regime), which keeps long histories stable for slow spin-rotation modes.
  subroutine mixer(x, r, Xh, Rh, nh, hist, beta, it)
    real(dp), intent(inout) :: x(:)
    real(dp), intent(in) :: r(:), beta
    real(dp), intent(inout) :: Xh(:, :), Rh(:, :)
    integer, intent(inout) :: nh
    integer, intent(in) :: hist, it
    real(dp), allocatable :: A(:, :), b(:), c(:)
    integer, allocatable :: ipiv(:)
    integer :: i, j, n, info
    real(dp) :: rbest, tr
    if (nh > 0) then
      rbest = huge(1.0_dp)
      do i = 1, nh
        rbest = min(rbest, norm2(Rh(:, i)))
      end do
      if (norm2(r) > 4.0_dp * rbest) nh = 0
    end if
    if (nh == hist) then
      Xh(:, 1:hist - 1) = Xh(:, 2:hist); Rh(:, 1:hist - 1) = Rh(:, 2:hist); nh = hist - 1
    end if
    nh = nh + 1
    Xh(:, nh) = x; Rh(:, nh) = r
    if (nh < 2 .or. it < 3) then
      x = x + beta * r
      return
    end if
    n = nh + 1
    allocate(A(n, n), b(n), c(n), ipiv(n))
    do i = 1, nh
      do j = 1, nh
        A(i, j) = dot_product(Rh(:, i), Rh(:, j))
      end do
    end do
    tr = 0
    do i = 1, nh
      tr = tr + A(i, i)
    end do
    do i = 1, nh
      A(i, i) = A(i, i) + 1.0e-12_dp * tr / nh + 1.0e-30_dp
    end do
    A(1:nh, n) = 1.0_dp; A(n, 1:nh) = 1.0_dp; A(n, n) = 0.0_dp
    b = 0.0_dp; b(n) = 1.0_dp
    call dgesv(n, 1, A, n, ipiv, b, n, info)
    if (info /= 0) then
      x = x + beta * r; nh = 0
      return
    end if
    c = b
    x = 0.0_dp
    do i = 1, nh
      x = x + c(i) * (Xh(:, i) + beta * Rh(:, i))
    end do
  end subroutine mixer

  ! =================================================================== lattice sums and the gamma matrix
  !> translation range covering distance rc (bohr)
  subroutine trange(m, rc, nmax)
    type(model_t), intent(in) :: m
    real(dp), intent(in) :: rc
    integer, intent(out) :: nmax(3)
    integer :: k
    nmax = 0
    if (.not. m%geo%periodic) return
    do k = 1, 3
      nmax(k) = ceiling(rc * norm2(m%recip(:, k)) / (2.0_dp * pi)) + 1
    end do
  end subroutine trange

  !> Coulomb potential phi(a, b) of unit point charges and its gradient with respect to r = R_b - R_a:
  !> 1/r for molecules; Ewald sum (with neutralising background) for periodic cells, where phi(a, a) is
  !> the interaction with the periodic images of a.
  subroutine coulomb(m, phi, gphi)
    type(model_t), intent(in) :: m
    real(dp), intent(out) :: phi(:, :), gphi(:, :, :)
    real(dp) :: vol, eta, rc, gc, v(3), R, T(3), G(3), g2, fac, arg, dphi, rab(3)
    integer :: a, b, n1, n2, n3, nmax(3), gmax(3), nat, k
    nat = m%geo%nat
    phi = 0; gphi = 0
    if (.not. m%geo%periodic) then
      do a = 1, nat
        do b = 1, nat
          if (a == b) cycle
          v = m%geo%xyz(:, b) - m%geo%xyz(:, a); R = norm2(v)
          phi(a, b) = 1.0_dp / R
          gphi(:, a, b) = -v / R**3
        end do
      end do
      return
    end if
    vol = abs(dot_product(m%geo%lat(:, 1), cross3(m%geo%lat(:, 2), m%geo%lat(:, 3))))
    eta = sqrt(pi) / vol**(1.0_dp / 3.0_dp)
    rc = 6.0_dp / eta; gc = 12.0_dp * eta
    call trange(m, rc, nmax)
    do n1 = -nmax(1), nmax(1)
      do n2 = -nmax(2), nmax(2)
        do n3 = -nmax(3), nmax(3)
          T = n1 * m%geo%lat(:, 1) + n2 * m%geo%lat(:, 2) + n3 * m%geo%lat(:, 3)
          do a = 1, nat
            do b = 1, nat
              v = m%geo%xyz(:, b) + T - m%geo%xyz(:, a); R = norm2(v)
              if (R < 1.0e-8_dp .or. R > rc) cycle
              phi(a, b) = phi(a, b) + erfc(eta * R) / R
              dphi = -(erfc(eta * R) / R**2 + 2.0_dp * eta / sqrt(pi) * exp(-(eta * R)**2) / R)
              gphi(:, a, b) = gphi(:, a, b) + dphi * v / R
            end do
          end do
        end do
      end do
    end do
    do k = 1, 3
      gmax(k) = ceiling(gc * norm2(m%geo%lat(:, k)) / (2.0_dp * pi)) + 1
    end do
    do n1 = -gmax(1), gmax(1)
      do n2 = -gmax(2), gmax(2)
        do n3 = -gmax(3), gmax(3)
          if (n1 == 0 .and. n2 == 0 .and. n3 == 0) cycle
          G = n1 * m%recip(:, 1) + n2 * m%recip(:, 2) + n3 * m%recip(:, 3)
          g2 = dot_product(G, G)
          if (g2 > gc * gc) cycle
          fac = 4.0_dp * pi / vol * exp(-g2 / (4.0_dp * eta * eta)) / g2
          do a = 1, nat
            do b = 1, nat
              rab = m%geo%xyz(:, b) - m%geo%xyz(:, a)
              arg = dot_product(G, rab)
              phi(a, b) = phi(a, b) + fac * cos(arg)
              gphi(:, a, b) = gphi(:, a, b) - fac * sin(arg) * G
            end do
          end do
        end do
      end do
    end do
    phi = phi - pi / (eta * eta * vol)
    do a = 1, nat
      phi(a, a) = phi(a, a) - 2.0_dp * eta / sqrt(pi)
    end do
  end subroutine coulomb

  pure function cross3(a, b) result(c)
    real(dp), intent(in) :: a(3), b(3)
    real(dp) :: c(3)
    c = [a(2) * b(3) - a(3) * b(2), a(3) * b(1) - a(1) * b(3), a(1) * b(2) - a(2) * b(1)]
  end function cross3

  !> short-range part of gamma: S(R) = 1/R - gamma(R), R > 0
  real(dp) function sgam(Ua, Ub, R)
    real(dp), intent(in) :: Ua, Ub, R
    sgam = 1.0_dp / R - gamma_ab(Ua, Ub, R)
  end function sgam

  !> Shell gamma matrix (periodic: lattice-summed) and, if wanted, its gradient with respect to
  !> r = R_b - R_a for shells on different atoms a, b:
  !>   gamma_ij = phi_ab - sum_T' S(U_i, U_j, |r + T|) + delta_ab gamma(U_i, U_j, 0)
  subroutine gamma_matrix(m, Ush, shat, nsh, Gam, dG)
    type(model_t), intent(in) :: m
    real(dp), intent(in) :: Ush(:)
    integer, intent(in) :: shat(:), nsh
    real(dp), intent(out) :: Gam(:, :)
    real(dp), intent(out), optional :: dG(:, :, :)
    real(dp), allocatable :: phi(:, :), gphi(:, :, :)
    real(dp), parameter :: h = 1.0e-5_dp
    real(dp) :: rs, T(3), v(3), R, s, gs(3), ds
    integer :: i, j, a, b, n1, n2, n3, nmax(3), i2
    integer, allocatable :: uid(:)
    allocate(phi(m%geo%nat, m%geo%nat), gphi(3, m%geo%nat, m%geo%nat))
    call coulomb(m, phi, gphi)
    rs = 40.0_dp / (3.2_dp * minval(Ush))                 ! exp(-tau R) < 1e-17
    call trange(m, rs, nmax)
    Gam = 0
    if (present(dG)) dG = 0
    ! shells of one atom with equal U share their gamma values: uid(i) = first such shell
    allocate(uid(nsh))
    do i = 1, nsh
      uid(i) = i
      do i2 = 1, i - 1
        if (shat(i2) == shat(i) .and. Ush(i2) == Ush(i)) then
          uid(i) = i2; exit
        end if
      end do
    end do
    do i = 1, nsh
      a = shat(i)
      do j = 1, nsh
        b = shat(j)
        if (uid(i) /= i .or. uid(j) /= j) then            ! (uid(i), uid(j)) comes earlier in this loop
          Gam(i, j) = Gam(uid(i), uid(j))
          if (present(dG)) dG(:, i, j) = dG(:, uid(i), uid(j))
          cycle
        end if
        s = 0; gs = 0
        do n1 = -nmax(1), nmax(1)
          do n2 = -nmax(2), nmax(2)
            do n3 = -nmax(3), nmax(3)
              T = n1 * m%geo%lat(:, 1) + n2 * m%geo%lat(:, 2) + n3 * m%geo%lat(:, 3)
              v = m%geo%xyz(:, b) + T - m%geo%xyz(:, a); R = norm2(v)
              if (R < 1.0e-8_dp .or. R > rs) cycle
              s = s + sgam(Ush(i), Ush(j), R)
              if (present(dG) .and. a /= b) then
                ds = (sgam(Ush(i), Ush(j), R + h) - sgam(Ush(i), Ush(j), R - h)) / (2.0_dp * h)
                gs = gs + ds * v / R
              end if
            end do
          end do
        end do
        Gam(i, j) = phi(a, b) - s
        if (a == b) Gam(i, j) = Gam(i, j) + gamma_ab(Ush(i), Ush(j), 0.0_dp)
        if (present(dG) .and. a /= b) dG(:, i, j) = gphi(:, a, b) - gs
      end do
    end do
  end subroutine gamma_matrix

  ! =================================================================== k-points
  !> Monkhorst-Pack style grid as DFTB+ SupercellFolding: k_i = (j + shift_i) / n_i, equal weights.
  !> Molecules: Gamma only.
  subroutine kpoints(m, grid, shift, kp, wk)
    type(model_t), intent(in) :: m
    integer, intent(in) :: grid(3)
    real(dp), intent(in) :: shift(3)
    real(dp), allocatable, intent(out) :: kp(:, :), wk(:)
    integer :: i, j, l, n, g(3)
    g = max(grid, 1)
    if (.not. m%geo%periodic) g = 1
    allocate(kp(3, product(g)), wk(product(g)))
    n = 0
    do i = 0, g(1) - 1
      do j = 0, g(2) - 1
        do l = 0, g(3) - 1
          n = n + 1
          kp(:, n) = ([real(i, dp), real(j, dp), real(l, dp)] + shift) / real(g, dp)
          if (.not. m%geo%periodic) kp(:, n) = 0
        end do
      end do
    end do
    wk = 1.0_dp / n
  end subroutine kpoints

  !> H0(k) (with on-site SOC) and S(k) in the basis used for the SCC (spinor if SOC or spin)
  subroutine hk_full(m, k, spinor, H0, S)
    type(model_t), intent(in) :: m
    real(dp), intent(in) :: k(3)
    logical, intent(in) :: spinor
    complex(dp), intent(out) :: H0(:, :), S(:, :)
    integer :: n
    n = m%norb
    if (m%soc) then
      call model_hk(m, k, H0, S)
    else
      call model_hk(m, k, H0(1:n, 1:n), S(1:n, 1:n))
      if (spinor) then
        H0(n + 1:, n + 1:) = H0(1:n, 1:n); S(n + 1:, n + 1:) = S(1:n, 1:n)
        H0(1:n, n + 1:) = 0; H0(n + 1:, 1:n) = 0; S(1:n, n + 1:) = 0; S(n + 1:, 1:n) = 0
      end if
    end if
  end subroutine hk_full

  !> H = H0 + 1/2 S (V_mu + V_nu) [+ 1/2 S (V^k_mu + V^k_nu) sigma^k]
  subroutine add_shift(H, S, norb, spinor, Vorb, Vkorb)
    complex(dp), intent(inout) :: H(:, :)
    complex(dp), intent(in) :: S(:, :)
    integer, intent(in) :: norb
    logical, intent(in) :: spinor
    real(dp), intent(in) :: Vorb(:), Vkorb(:, :)
    integer :: mu, nu
    real(dp) :: x0, vx, vy, vz
    do nu = 1, norb
      do mu = 1, norb
        x0 = 0.5_dp * (Vorb(mu) + Vorb(nu))
        if (spinor) then
          vx = 0.5_dp * (Vkorb(1, mu) + Vkorb(1, nu)); vy = 0.5_dp * (Vkorb(2, mu) + Vkorb(2, nu))
          vz = 0.5_dp * (Vkorb(3, mu) + Vkorb(3, nu))
          H(mu, nu) = H(mu, nu) + S(mu, nu) * (x0 + vz)
          H(norb + mu, norb + nu) = H(norb + mu, norb + nu) + S(mu, nu) * (x0 - vz)
          H(mu, norb + nu) = H(mu, norb + nu) + S(mu, nu) * cmplx(vx, -vy, dp)
          H(norb + mu, nu) = H(norb + mu, nu) + S(mu, nu) * cmplx(vx, vy, dp)
        else
          H(mu, nu) = H(mu, nu) + S(mu, nu) * x0
        end if
      end do
    end do
  end subroutine add_shift

  ! =================================================================== the SCC calculation
  subroutine dftb_run(m, o, r)
    type(model_t), intent(inout) :: m
    type(dftb_opts_t), intent(in) :: o
    type(dftb_res_t), intent(inout) :: r
    integer, allocatable :: osh(:), shat(:), shl(:), mine(:)
    integer :: nsh, norb, ns, i, j, it, nh, nx, sp, mu, nk, nloc, ik, il
    logical :: spinor
    logical, save :: warned(maxsp, 0:3) = .false.
    real(dp) :: g, ne, sent, ef, dnorm, etmp(1), tt(6)
    real(dp), allocatable :: Ush(:), q0(:), Gam(:, :), dG(:, :, :), V0(:), Vk(:, :), qsh(:), msh(:, :), xin(:), xout(:)
    real(dp), allocatable :: Xh(:, :), Rh(:, :), Vorb(:), Vkorb(:, :), kp(:, :), wk(:), eall(:, :), wt(:, :), fall(:, :)
    real(dp), allocatable :: qk(:), mk(:, :), f1(:)
    complex(dp), allocatable :: H0k(:, :, :), Sk(:, :, :), C(:, :, :), rho(:, :), H(:, :)

    call model_shells(m, osh, shat, shl, nsh)
    norb = m%norb
    spinor = m%soc .or. o%spin
    ns = merge(2 * norb, norb, spinor)
    g = merge(1.0_dp, 2.0_dp, spinor)
    ! --- shell data
    allocate(Ush(nsh), q0(nsh))
    do i = 1, nsh
      sp = m%spec(shat(i))
      q0(i) = m%tab(sp, sp)%occ(shl(i))
      if (o%shell_resolved) then
        Ush(i) = m%tab(sp, sp)%hubbard(shl(i))
      else
        Ush(i) = m%tab(sp, sp)%hubbard(0)               ! DFTB+: first shell's U for all shells
      end if
      if (Ush(i) < 1.0e-6_dp) then                      ! a zero U gives no on-site charging penalty at all
        if (.not. warned(sp, shl(i)) .and. par_root()) write(*, '(a)') '  WARNING: Hubbard U of '// &
             trim(m%spname(sp))//' '//lsym(shl(i))//' is zero in the SK file; using the largest U of that atom instead'
        warned(sp, shl(i)) = .true.
        Ush(i) = maxval(m%tab(sp, sp)%hubbard(0:m%lmax(sp)))
      end if
    end do
    ne = sum(q0) - o%charge
    r%nelec = ne
    tt(1) = par_wtime()
    allocate(Gam(nsh, nsh))
    if (o%forces .and. o%scc) then
      allocate(dG(3, nsh, nsh))
      call gamma_matrix(m, Ush, shat, nsh, Gam, dG)
    else
      call gamma_matrix(m, Ush, shat, nsh, Gam)
    end if
    tt(2) = par_wtime()
    ! --- k-points (cyclic over MPI ranks), H0(k) and S(k) once per geometry
    call kpoints(m, o%kgrid, o%kshift, kp, wk)
    nk = size(wk)
    allocate(mine(nk))
    nloc = 0
    do ik = 1, nk
      if (par_mine(ik)) then
        nloc = nloc + 1; mine(nloc) = ik
      end if
    end do
    call model_set_potential(m, [(0.0_dp, i = 1, m%geo%nat)])
    allocate(H0k(ns, ns, max(nloc, 1)), Sk(ns, ns, max(nloc, 1)), C(ns, ns, max(nloc, 1)), H(ns, ns), rho(ns, ns))
    allocate(eall(ns, nk), wt(ns, nk), fall(ns, nk), f1(ns * nk))
    do il = 1, nloc
      call hk_full(m, kp(:, mine(il)), spinor, H0k(:, :, il), Sk(:, :, il))
    end do
    do ik = 1, nk
      wt(:, ik) = g * wk(ik)
    end do
    tt(3) = par_wtime()
    ! --- mixing vector: shell dq (+ shell moments)
    nx = nsh
    if (o%spin) nx = 4 * nsh
    allocate(xin(nx), xout(nx), Xh(nx, o%hist), Rh(nx, o%hist), qsh(nsh), msh(3, nsh), V0(nsh), Vk(3, nsh))
    allocate(Vorb(norb), Vkorb(3, norb), qk(nsh), mk(3, nsh))
    if (allocated(r%x)) then
      if (size(r%x) /= nx) deallocate(r%x)
    end if
    if (allocated(r%x)) then
      xin = r%x
    else
      xin = 0.0_dp
      if (o%spin .and. allocated(o%init_mag)) then        ! initial moments on each atom's highest shell
        do i = 1, nsh
          if (i == nsh) then
            xin(nsh + 3 * (i - 1) + 1:nsh + 3 * i) = o%init_mag(:, shat(i))
          else if (shat(i + 1) /= shat(i)) then
            xin(nsh + 3 * (i - 1) + 1:nsh + 3 * i) = o%init_mag(:, shat(i))
          end if
        end do
      end if
    end if
    nh = 0
    r%converged = .not. o%scc .and. .not. o%spin
    do it = 1, merge(o%maxiter, 1, o%scc .or. o%spin)
      call potentials(xin)
      ! diagonalise all local k-points; gather eigenvalues for the Fermi level
      eall = 0
      do il = 1, nloc
        C(:, :, il) = H0k(:, :, il)
        call add_shift(C(:, :, il), Sk(:, :, il), norb, spinor, Vorb, Vkorb)
        call geneig(C(:, :, il), Sk(:, :, il), eall(:, mine(il)))
      end do
      call par_sum_r(eall, size(eall))
      call fermi(reshape(eall, [ns * nk]), reshape(wt, [ns * nk]), ne, o%kT, f1, ef, sent)
      fall = reshape(f1, [ns, nk])
      ! Mulliken populations, k-weighted
      qsh = 0; msh = 0
      do il = 1, nloc
        ik = mine(il)
        call density(C(:, :, il), g * fall(:, ik), rho)
        call populations(rho, Sk(:, :, il), norb, spinor, osh, nsh, qk, mk)
        qsh = qsh + wk(ik) * qk; msh = msh + wk(ik) * mk
      end do
      call par_sum_r(qsh, nsh); call par_sum_r(msh, 3 * nsh)
      xout(1:nsh) = qsh - q0
      if (o%spin) then
        do i = 1, nsh
          xout(nsh + 3 * (i - 1) + 1:nsh + 3 * i) = msh(:, i)
        end do
      end if
      dnorm = maxval(abs(xout - xin))
      r%iters = it
      if (o%verbose >= 2 .and. par_root()) write(*, '(a,i4,a,es10.3,a,f14.8)') '    SCC ', it, &
           '  max |dq_out - dq_in| ', dnorm, '  E_F (eV) ', ef * hartree_ev
      if (.not. (o%scc .or. o%spin)) exit
      if (dnorm < o%tol) then
        r%converged = .true.
        exit
      end if
      call mixer(xin, xout - xin, Xh, Rh, nh, o%hist, o%mix, it)
    end do
    if (.not. r%converged .and. (o%scc .or. o%spin) .and. par_root()) write(*, '(a,i0,a)') &
         '  WARNING: SCC not converged in ', o%maxiter, ' iterations'
    r%x = xout
    tt(4) = par_wtime()
    ! --- energies from the output density
    r%nshell = nsh; r%nstates = ns
    r%e_h0 = 0
    do il = 1, nloc
      ik = mine(il)
      call density(C(:, :, il), g * fall(:, ik), rho)
      r%e_h0 = r%e_h0 + wk(ik) * real(sum(rho * transpose(H0k(:, :, il))), dp)
    end do
    etmp(1) = r%e_h0
    call par_sum_r(etmp, 1)
    r%e_h0 = etmp(1)
    r%e_scc = 0.0_dp
    if (o%scc) r%e_scc = 0.5_dp * dot_product(xout(1:nsh), matmul(Gam, xout(1:nsh)))
    r%e_spin = 0.0_dp
    if (o%spin) then
      do i = 1, nsh
        do j = 1, nsh
          if (shat(i) /= shat(j)) cycle
          r%e_spin = r%e_spin + 0.5_dp * o%W(shl(i), shl(j), m%spec(shat(i))) * &
               dot_product(xout(nsh + 3 * (i - 1) + 1:nsh + 3 * i), xout(nsh + 3 * (j - 1) + 1:nsh + 3 * j))
        end do
      end do
    end if
    if (allocated(r%f)) deallocate(r%f)
    allocate(r%f(3, m%geo%nat))
    call repulsive(m, r%e_rep, r%f)
    r%ts = o%kT * sent
    r%e_total = r%e_h0 + r%e_scc + r%e_spin + r%e_rep
    r%e_mermin = r%e_total - r%ts
    r%e_t0 = r%e_total - 0.5_dp * r%ts
    r%e_band = sum(wt * fall * eall)
    r%ef = ef
    r%eig = reshape(eall, [ns * nk]); r%occ = reshape(wt * fall, [ns * nk]); r%fill = reshape(fall, [ns * nk])
    r%nk = nk
    ! atom charges and moments
    if (allocated(r%q)) deallocate(r%q, r%dq, r%mag, r%qshell)
    allocate(r%q(m%geo%nat), r%dq(m%geo%nat), r%mag(3, m%geo%nat), r%qshell(nsh))
    r%q = 0; r%dq = 0; r%mag = 0
    r%qshell = qsh
    do i = 1, nsh
      r%q(shat(i)) = r%q(shat(i)) + qsh(i)
      r%dq(shat(i)) = r%dq(shat(i)) + qsh(i) - q0(i)
      if (spinor) r%mag(:, shat(i)) = r%mag(:, shat(i)) + msh(:, i)
    end do
    ! potentials consistent with the output charges (exact at convergence); kept for band-structure tasks
    call potentials(xout)
    r%vorb = Vorb
    ! --- forces
    tt(5) = par_wtime()
    if (o%forces) then
      call band_forces()
      if (o%scc) call gamma_forces()
    else
      r%f = 0
    end if
    tt(6) = par_wtime()
    if (o%verbose >= 2 .and. par_root()) write(*, '(a,5f9.3)') '  timings (s): gamma, H(k)/S(k), SCC loop, energies, forces', &
         tt(2:6) - tt(1:5)
  contains
    subroutine potentials(x)
      real(dp), intent(in) :: x(:)
      integer :: i_, j_
      V0 = 0; Vk = 0
      if (o%scc) V0 = matmul(Gam, x(1:nsh))
      if (o%spin) then
        do i_ = 1, nsh
          do j_ = 1, nsh
            if (shat(i_) /= shat(j_)) cycle
            Vk(:, i_) = Vk(:, i_) + o%W(shl(i_), shl(j_), m%spec(shat(i_))) * x(nsh + 3 * (j_ - 1) + 1:nsh + 3 * j_)
          end do
        end do
      end if
      do mu = 1, norb
        Vorb(mu) = V0(osh(mu)); Vkorb(:, mu) = Vk(:, osh(mu))
      end do
    end subroutine potentials

    subroutine gamma_forces()
      integer :: a_, b_, i_, j_
      real(dp) :: gv(3)
      do i_ = 1, nsh
        a_ = shat(i_)
        do j_ = 1, nsh
          b_ = shat(j_)
          if (a_ >= b_) cycle
          gv = xout(i_) * xout(j_) * dG(:, i_, j_)        ! dE/dR_b = sum dq dq grad gamma(r_ab)
          r%f(:, b_) = r%f(:, b_) - gv
          r%f(:, a_) = r%f(:, a_) + gv
        end do
      end do
    end subroutine gamma_forces

    !> -dE/dR from H0, S: real-space weighted densities per pair block, then the SK block derivatives
    subroutine band_forces()
      integer :: np, cap, a_, b_, n1, n2, n3, nmax(3), p, ii, jj, mu_, nu_, nA, nB, spa, spb
      integer, allocatable :: pa(:), pb(:), t1(:)
      real(dp), allocatable :: t3(:, :)
      real(dp), allocatable :: pd(:, :), GHp(:, :, :), GSp(:, :, :), fl(:, :)
      real(dp) :: T(3), d(3), dist, rmax, kc(3), Hb(16, 16), Sb(16, 16), dH(16, 16, 3), dS(16, 16, 3), dEdd(3)
      complex(dp), allocatable :: We(:, :)
      complex(dp) :: ph, n0, nxx, nyy, nzz, y
      ! pair list (a <= b; a = b only with lexicographically positive T), as in the model
      rmax = 0
      do a_ = 1, m%nsp
        do b_ = 1, m%nsp
          rmax = max(rmax, skf_rmax(m%tab(a_, b_)))
        end do
      end do
      call trange(m, rmax, nmax)
      cap = 64; np = 0
      allocate(pa(cap), pb(cap), pd(3, cap))
      do a_ = 1, m%geo%nat
        do n1 = -nmax(1), nmax(1)
          do n2 = -nmax(2), nmax(2)
            do n3 = -nmax(3), nmax(3)
              T = n1 * m%geo%lat(:, 1) + n2 * m%geo%lat(:, 2) + n3 * m%geo%lat(:, 3)
              do b_ = a_, m%geo%nat
                if (b_ == a_ .and. .not. lexpos(n1, n2, n3)) cycle
                d = m%geo%xyz(:, b_) + T - m%geo%xyz(:, a_)
                dist = norm2(d)
                spa = m%spec(a_); spb = m%spec(b_)
                if (dist >= max(skf_rmax(m%tab(spa, spb)), skf_rmax(m%tab(spb, spa)))) cycle
                if (np == cap) then
                  cap = 2 * cap
                  allocate(t1(cap)); t1(1:np) = pa(1:np); call move_alloc(t1, pa)
                  allocate(t1(cap)); t1(1:np) = pb(1:np); call move_alloc(t1, pb)
                  allocate(t3(3, cap)); t3(:, 1:np) = pd(:, 1:np); call move_alloc(t3, pd)
                end if
                np = np + 1; pa(np) = a_; pb(np) = b_; pd(:, np) = d
              end do
            end do
          end do
        end do
      end do
      allocate(GHp(16, 16, np), GSp(16, 16, np), We(ns, ns))
      GHp = 0; GSp = 0
      do il = 1, nloc
        ik = mine(il)
        kc = 0
        if (m%geo%periodic) kc = matmul(m%recip, kp(:, ik))
        call density(C(:, :, il), g * fall(:, ik), rho)
        call density(C(:, :, il), g * fall(:, ik) * eall(:, ik), We)
        do p = 1, np
          ph = exp(imag1 * dot_product(kc, pd(:, p))) * wk(ik)
          nA = (m%lmax(m%spec(pa(p))) + 1)**2; nB = (m%lmax(m%spec(pb(p))) + 1)**2
          do jj = 1, nB
            nu_ = m%off(pb(p)) + jj - 1
            do ii = 1, nA
              mu_ = m%off(pa(p)) + ii - 1
              if (spinor) then
                n0 = rho(nu_, mu_) + rho(norb + nu_, norb + mu_)
                nxx = rho(nu_, norb + mu_) + rho(norb + nu_, mu_)
                nyy = imag1 * rho(nu_, norb + mu_) - imag1 * rho(norb + nu_, mu_)
                nzz = rho(nu_, mu_) - rho(norb + nu_, norb + mu_)
                y = 0.5_dp * (Vorb(mu_) + Vorb(nu_)) * n0 + 0.5_dp * ((Vkorb(1, mu_) + Vkorb(1, nu_)) * nxx &
                    + (Vkorb(2, mu_) + Vkorb(2, nu_)) * nyy + (Vkorb(3, mu_) + Vkorb(3, nu_)) * nzz) &
                    - (We(nu_, mu_) + We(norb + nu_, norb + mu_))
              else
                n0 = rho(nu_, mu_)
                y = 0.5_dp * (Vorb(mu_) + Vorb(nu_)) * n0 - We(nu_, mu_)
              end if
              GHp(ii, jj, p) = GHp(ii, jj, p) + real(n0 * ph)
              GSp(ii, jj, p) = GSp(ii, jj, p) + real(y * ph)
            end do
          end do
        end do
      end do
      call par_sum_r(GHp, size(GHp)); call par_sum_r(GSp, size(GSp))
      allocate(fl(3, m%geo%nat)); fl = 0
      do p = 1, np
        if (.not. par_mine(p)) cycle
        if (pa(p) == pb(p)) cycle                         ! an atom and its own image: no net force
        spa = m%spec(pa(p)); spb = m%spec(pb(p))
        call model_pair_deriv(m, spa, spb, pd(:, p), Hb, Sb, dH, dS)
        nA = (m%lmax(spa) + 1)**2; nB = (m%lmax(spb) + 1)**2
        dEdd = 0
        do jj = 1, nB
          do ii = 1, nA
            dEdd = dEdd + 2.0_dp * (GHp(ii, jj, p) * dH(ii, jj, :) + GSp(ii, jj, p) * dS(ii, jj, :))
          end do
        end do
        fl(:, pa(p)) = fl(:, pa(p)) + dEdd
        fl(:, pb(p)) = fl(:, pb(p)) - dEdd
      end do
      call par_sum_r(fl, size(fl))
      r%f = r%f + fl
    end subroutine band_forces
  end subroutine dftb_run

  pure logical function lexpos(n1, n2, n3)
    integer, intent(in) :: n1, n2, n3
    lexpos = (n1 > 0) .or. (n1 == 0 .and. (n2 > 0 .or. (n2 == 0 .and. n3 > 0)))
  end function lexpos

  subroutine density(C, w, rho)
    complex(dp), intent(in) :: C(:, :)
    real(dp), intent(in) :: w(:)
    complex(dp), intent(out) :: rho(:, :)
    complex(dp), allocatable :: Cw(:, :)
    integer :: i, n, nocc
    n = size(C, 1)
    nocc = 0
    do i = 1, size(w)
      if (abs(w(i)) > 1.0e-14_dp) nocc = i
    end do
    allocate(Cw(n, max(nocc, 1)))
    do i = 1, nocc
      Cw(:, i) = C(:, i) * w(i)
    end do
    rho = 0
    if (nocc > 0) call zgemm('N', 'C', n, n, nocc, (1.0_dp, 0.0_dp), Cw, n, C, n, (0.0_dp, 0.0_dp), rho, n)
  end subroutine density

  !> Mulliken shell charges q and moments m^k (k = x, y, z) from the (spinor) density matrix at one k:
  !>   q_mu = Re sum_nu S_mu,nu Tr_spin rho_nu,mu,   m^k_mu = Re sum_nu S_mu,nu Tr(sigma^k rho_nu,mu)
  subroutine populations(rho, S, norb, spinor, osh, nsh, q, mg)
    complex(dp), intent(in) :: rho(:, :), S(:, :)
    integer, intent(in) :: norb, osh(:), nsh
    logical, intent(in) :: spinor
    real(dp), intent(out) :: q(nsh), mg(3, nsh)
    integer :: mu, nu
    complex(dp) :: uu, dd, ud, du, s_
    q = 0; mg = 0
    do mu = 1, norb
      do nu = 1, norb
        s_ = S(mu, nu)
        if (s_ == (0.0_dp, 0.0_dp)) cycle
        if (spinor) then
          uu = rho(nu, mu); dd = rho(norb + nu, norb + mu); ud = rho(nu, norb + mu); du = rho(norb + nu, mu)
          q(osh(mu)) = q(osh(mu)) + real(s_ * (uu + dd))
          mg(1, osh(mu)) = mg(1, osh(mu)) + real(s_ * (ud + du))
          mg(2, osh(mu)) = mg(2, osh(mu)) + real(s_ * (imag1 * ud - imag1 * du))
          mg(3, osh(mu)) = mg(3, osh(mu)) + real(s_ * (uu - dd))
        else
          q(osh(mu)) = q(osh(mu)) + real(s_ * rho(nu, mu))
        end if
      end do
    end do
  end subroutine populations

  !> Repulsive energy over all pairs and periodic images, and its forces (added to f, which is reset)
  subroutine repulsive(m, er, f)
    type(model_t), intent(in) :: m
    real(dp), intent(out) :: er, f(:, :)
    integer :: a, b, spa, spb, i, j, n1, n2, n3, nmax(3)
    real(dp) :: e, de, rc, T(3), d(3), dist, w
    f = 0; er = 0
    rc = 0
    do i = 1, m%nsp
      do j = 1, m%nsp
        if (m%tab(i, j)%has_spline) then
          rc = max(rc, m%tab(i, j)%spl_cut)
        else
          rc = max(rc, m%tab(i, j)%poly_cut)
        end if
      end do
    end do
    call trange(m, rc, nmax)
    do a = 1, m%geo%nat
      do b = a, m%geo%nat
        spa = min(m%spec(a), m%spec(b)); spb = max(m%spec(a), m%spec(b))
        do n1 = -nmax(1), nmax(1)
          do n2 = -nmax(2), nmax(2)
            do n3 = -nmax(3), nmax(3)
              if (a == b .and. .not. lexpos(n1, n2, n3)) cycle
              T = n1 * m%geo%lat(:, 1) + n2 * m%geo%lat(:, 2) + n3 * m%geo%lat(:, 3)
              d = m%geo%xyz(:, b) + T - m%geo%xyz(:, a)
              dist = norm2(d)
              if (dist > rc) cycle
              call skf_repulsive(m%tab(spa, spb), dist, e, de)
              er = er + e
              if (a /= b) then
                f(:, b) = f(:, b) - de * d / dist
                f(:, a) = f(:, a) + de * d / dist
              end if
            end do
          end do
        end do
      end do
    end do
  end subroutine repulsive

  ! =================================================================== reporting
  subroutine dftb_print(m, o, r, unit)
    type(model_t), intent(in) :: m
    type(dftb_opts_t), intent(in) :: o
    type(dftb_res_t), intent(in) :: r
    integer, intent(in) :: unit
    integer :: a
    real(dp) :: eh, el
    write(unit, '(a)') '  -------------------------------------------------------------------------'
    if (o%scc .or. o%spin) then
      write(unit, '(a,a,1x,i0,a)') '  SCC ', trim(merge('converged    ', 'NOT converged', r%converged)), r%iters, ' iterations'
    end if
    write(unit, '(a,f0.6,a)') '  electrons                ', r%nelec
    write(unit, '(a,f20.10,a,f18.8,a)') '  Fermi level        ', r%ef, ' Ha ', r%ef * hartree_ev, ' eV'
    if (any(r%fill > 1.0e-3_dp .and. r%fill < 1.0_dp - 1.0e-3_dp) .and. r%nk > 1) then
      write(unit, '(a)') '  band gap            none: partially filled states on the k grid (metal)'
    else if (any(r%fill >= 0.5_dp) .and. any(r%fill < 0.5_dp)) then
      eh = maxval(r%eig, mask=r%fill >= 0.5_dp); el = minval(r%eig, mask=r%fill < 0.5_dp)
      if (r%nk > 1) then
        write(unit, '(a,f18.8,a)') '  band gap           ', max(el - eh, 0.0_dp) * hartree_ev, &
             ' eV  (on the k grid)'
      else
        write(unit, '(a,f18.8,a)') '  HOMO-LUMO gap      ', (el - eh) * hartree_ev, ' eV  (states by occupation)'
      end if
    end if
    write(unit, '(a,f20.10,a,f18.8,a)') '  band energy        ', r%e_band, ' Ha ', r%e_band * hartree_ev, ' eV'
    write(unit, '(a,f20.10,a,f18.8,a)') '  E(H0 + SOC)        ', r%e_h0, ' Ha ', r%e_h0 * hartree_ev, ' eV'
    write(unit, '(a,f20.10,a,f18.8,a)') '  E(SCC)             ', r%e_scc, ' Ha ', r%e_scc * hartree_ev, ' eV'
    if (o%spin) write(unit, '(a,f20.10,a,f18.8,a)') '  E(spin)            ', r%e_spin, ' Ha ', r%e_spin * hartree_ev, ' eV'
    write(unit, '(a,f20.10,a,f18.8,a)') '  E(repulsive)       ', r%e_rep, ' Ha ', r%e_rep * hartree_ev, ' eV'
    write(unit, '(a,f20.10,a,f18.8,a)') '  total energy       ', r%e_total, ' Ha ', r%e_total * hartree_ev, ' eV'
    if (o%kT > 0) then
      write(unit, '(a,f20.10,a,f18.8,a)') '  -TS                ', -r%ts, ' Ha ', -r%ts * hartree_ev, ' eV'
      write(unit, '(a,f20.10,a,f18.8,a)') '  Mermin free energy ', r%e_mermin, ' Ha ', r%e_mermin * hartree_ev, ' eV'
      write(unit, '(a,f20.10,a,f18.8,a)') '  extrapolated to 0K ', r%e_t0, ' Ha ', r%e_t0 * hartree_ev, ' eV'
    end if
    write(unit, '(a)') '  atom  species      charge (e)   net charge' // merge('   moment mx, my, mz (muB)', &
         '                          ', allocated(r%mag) .and. (o%spin .or. m%soc))
    do a = 1, m%geo%nat
      if (o%spin .or. m%soc) then
        write(unit, '(i6,2x,a8,2f13.6,3f11.5)') a, m%geo%sym(a), r%q(a), -r%dq(a), r%mag(:, a)
      else
        write(unit, '(i6,2x,a8,2f13.6)') a, m%geo%sym(a), r%q(a), -r%dq(a)
      end if
    end do
    if (o%spin .or. m%soc) write(unit, '(a,3f11.5)') '  total moment (muB)                         ', sum(r%mag, dim=2)
    if (allocated(r%f)) then
      write(unit, '(a)') '  forces (Ha/bohr)                                      (eV/A)'
      do a = 1, m%geo%nat
        write(unit, '(i6,2x,a4,3es15.6,3x,3f11.6)') a, m%geo%sym(a), r%f(:, a), r%f(:, a) * hartree_ev / bohr_ang
      end do
      write(unit, '(a,es12.4,a)') '  max |force component| ', maxval(abs(r%f)), ' Ha/bohr'
    end if
  end subroutine dftb_print

  ! =================================================================== geometry optimisation
  !> BFGS (inverse Hessian, step capped per atom; rejected uphill steps shrink the trust step) or FIRE.
  !> Converged when the largest force component is below fmax (Ha/bohr). Trajectory to traj (xyz, angstrom).
  subroutine dftb_relax(m, o, r, method, fmax, maxsteps, maxstep, traj, fixed)
    type(model_t), intent(inout) :: m
    type(dftb_opts_t), intent(in) :: o
    type(dftb_res_t), intent(inout) :: r
    character(len=*), intent(in) :: method, traj
    real(dp), intent(in) :: fmax, maxstep
    integer, intent(in) :: maxsteps
    logical, intent(in) :: fixed(:)
    integer :: n, it, u, a, i
    real(dp), allocatable :: x(:), g(:), Hi(:, :), s(:), y(:), xold(:), gold(:), v(:), mask(:)
    real(dp) :: e, eold, trust, sy, fnorm, dt, alpha, P
    integer :: npos
    logical :: io
    io = par_root()
    n = 3 * m%geo%nat
    allocate(x(n), g(n), Hi(n, n), s(n), y(n), xold(n), gold(n), v(n), mask(n))
    do a = 1, m%geo%nat
      mask(3 * a - 2:3 * a) = merge(0.0_dp, 1.0_dp, fixed(a))
    end do
    x = reshape(m%geo%xyz, [n])
    if (io) open(newunit=u, file=traj, status='replace')
    call evaluate()
    trust = maxstep
    Hi = 0; do i = 1, n; Hi(i, i) = 1.0_dp / 0.5_dp; end do        ! ~ 0.5 Ha/bohr^2 bond stiffness
    v = 0; dt = 0.25_dp * 41.34_dp / 10.0_dp; alpha = 0.1_dp; npos = 0
    if (io) write(*, '(a)') '  step        energy (Ha)          dE (Ha)     max |F| (Ha/bohr)   step (bohr)'
    if (io) write(*, '(i6,f22.10,13x,es14.4)') 0, e, maxval(abs(g))
    do it = 1, maxsteps
      fnorm = maxval(abs(g))
      if (fnorm < fmax) exit
      xold = x; gold = g; eold = e
      select case (trim(method))
      case ('fire')
        P = -dot_product(v, g)
        if (P > 0) then
          v = (1 - alpha) * v + alpha * norm2(v) * (-g) / max(norm2(g), 1.0e-30_dp)
          npos = npos + 1
          if (npos > 5) then; dt = min(1.1_dp * dt, 10.0_dp * 4.134_dp); alpha = 0.99_dp * alpha; end if
        else
          v = 0; dt = 0.5_dp * dt; alpha = 0.1_dp; npos = 0
        end if
        v = (v - dt * g) * mask                                   ! unit masses (bohr, hartree, au time)
        s = dt * v
        call cap(s, trust)
        x = x + s
        call evaluate()
      case default                                                ! bfgs
        s = -matmul(Hi, g) * mask
        if (dot_product(s, g) >= 0) then                          ! not a descent direction: reset
          Hi = 0; do i = 1, n; Hi(i, i) = 2.0_dp; end do
          s = -matmul(Hi, g) * mask
        end if
        call cap(s, trust)
        x = x + s
        call evaluate()
        if (e > eold + 1.0e-7_dp) then                            ! uphill: reject, shrink, reset curvature
          x = xold; trust = 0.5_dp * trust
          Hi = 0; do i = 1, n; Hi(i, i) = 1.0_dp; end do
          call evaluate()
          if (io) write(*, '(a,f8.4,a)') '        (step rejected, trust radius ', trust, ' bohr)'
          if (trust < 1.0e-4_dp) exit
          cycle
        end if
        trust = min(maxstep, 1.5_dp * trust)
        y = g - gold
        sy = dot_product(s, y)
        if (sy > 1.0e-12_dp) call bfgs_update(Hi, s, y, sy)
      end select
      if (io) write(*, '(i6,f22.10,es14.4,es14.4,f14.5)') it, e, e - eold, maxval(abs(g)), maxval(abs(s))
    end do
    if (io) close(u)
    if (maxval(abs(g)) < fmax) then
      if (io) write(*, '(a,i0,a)') '  geometry converged after ', it - 1, ' steps'
    else
      if (io) write(*, '(a)') '  WARNING: geometry NOT converged'
    end if
  contains
    subroutine evaluate()
      call model_move(m, reshape(x, [3, m%geo%nat]))
      call dftb_run(m, o, r)
      e = merge(r%e_mermin, r%e_total, o%kT > 0)
      g = -reshape(r%f, [n]) * mask
      if (io) write(u, '(i0)') m%geo%nat
      if (io) write(u, '(a,f20.10,a,es12.4)') 'E(Ha)= ', e, '  max|F|(Ha/bohr)= ', maxval(abs(g))
      do a = 1, m%geo%nat
        if (io) write(u, '(a4,3f16.8)') m%geo%sym(a), m%geo%xyz(:, a) * bohr_ang
      end do
      flush(u)
    end subroutine evaluate
    subroutine cap(st, tr)
      real(dp), intent(inout) :: st(:)
      real(dp), intent(in) :: tr
      real(dp) :: big
      integer :: k
      big = 0
      do k = 1, size(st) / 3
        big = max(big, norm2(st(3 * k - 2:3 * k)))
      end do
      if (big > tr) st = st * (tr / big)
    end subroutine cap
    subroutine bfgs_update(Hm, sv, yv, syv)
      real(dp), intent(inout) :: Hm(:, :)
      real(dp), intent(in) :: sv(:), yv(:), syv
      real(dp), allocatable :: Hy(:)
      real(dp) :: yHy
      integer :: p, q
      allocate(Hy(size(sv)))
      Hy = matmul(Hm, yv)
      yHy = dot_product(yv, Hy)
      do q = 1, size(sv)
        do p = 1, size(sv)
          Hm(p, q) = Hm(p, q) + (syv + yHy) * sv(p) * sv(q) / syv**2 - (Hy(p) * sv(q) + sv(p) * Hy(q)) / syv
        end do
      end do
    end subroutine bfgs_update
  end subroutine dftb_relax

end module skal_dftb
