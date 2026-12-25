!> Tight-binding model: species and SK tables, neighbour list, two-centre elements stored in
!> coordinate (COO) format with their bond vectors (atom gauge), on-site SOC, SCC potential hook,
!> and dense Bloch matrices H(k), S(k) and their analytic Cartesian k-gradients.
!>
!>   H_mu,nu(k) = sum_T exp(i k.d) H_mu,nu(d),  d = R_b + T - R_a
!>   dH/dk_a    = sum_T i d_a exp(i k.d) H_mu,nu(d)
!>   H_SO       = sum_atoms,shells xi_l L.S  (S = sigma/2), spinor order [all up | all down]
module skal_model
  use skal_kinds, only: dp, pi, imag1, fatal, lsym
  use skal_skf, only: skf_t, skf_read, skf_interp, skf_rmax, skf_col
  use skal_geometry, only: geo_t, recip_vectors
  use skal_harmonics, only: harmonics_init, wigner, rotation_z_to, lmat_x, lmat_y, lmat_z
  implicit none
  private
  public :: model_t, model_setup, model_hk, model_dhk, model_set_potential, model_lz_onsite, &
            model_sigma_z, model_layers, maxsp, model_move, model_pair_deriv, model_shells

  integer, parameter :: maxsp = 16

  type :: model_t
    type(geo_t) :: geo
    integer :: nsp = 0
    character(len=8) :: spname(maxsp) = ''
    integer :: lmax(maxsp) = 0
    real(dp) :: xi(0:3, maxsp) = 0.0_dp       ! SOC constants (hartree) per shell
    type(skf_t), allocatable :: tab(:, :)
    real(dp) :: eps(0:3, maxsp) = 0.0_dp
    integer, allocatable :: spec(:), off(:)  ! species per atom; first orbital of atom (1-based), off(nat+1)=norb+1
    integer :: norb = 0, nspin = 1, nstates = 0
    real(dp) :: nelec = 0.0_dp, nocc = 0.0_dp
    logical :: soc = .false.
    real(dp) :: recip(3, 3) = 0.0_dp
    integer :: nel = 0, npairs = 0
    integer, allocatable :: row(:), col(:)
    real(dp), allocatable :: hv(:), sv(:), h0(:), dv(:, :)
  end type model_t

contains

  !> Read SK tables, build the neighbour list and all two-centre elements.
  !> skf(A, B) file names are prefix // A // sep // B // suffix.
  subroutine model_setup(m, geo, spname, lmax, prefix, sep, suffix, soc, xi)
    type(model_t), intent(inout) :: m
    type(geo_t), intent(in) :: geo
    character(len=*), intent(in) :: spname(:), prefix, sep, suffix
    integer, intent(in) :: lmax(:)
    logical, intent(in) :: soc
    real(dp), intent(in) :: xi(0:, :)
    integer :: a, i, j
    character(len=1024) :: fn

    call harmonics_init()
    m%geo = geo
    m%nsp = size(spname)
    if (m%nsp > maxsp) call fatal('too many species')
    m%spname(1:m%nsp) = spname
    m%lmax(1:m%nsp) = lmax
    m%soc = soc
    m%xi(:, 1:m%nsp) = xi(:, 1:m%nsp)
    allocate(m%tab(m%nsp, m%nsp))
    do i = 1, m%nsp
      do j = 1, m%nsp
        fn = trim(prefix)//trim(spname(i))//trim(sep)//trim(spname(j))//trim(suffix)
        call skf_read(fn, i == j, m%tab(i, j))
      end do
      m%eps(:, i) = m%tab(i, i)%eps
    end do
    do i = 1, m%nsp                                   ! electrons in shells above lmax would be lost
      if (lmax(i) < 3) then
        if (sum(m%tab(i, i)%occ(lmax(i) + 1:3)) > 1.0e-8_dp) then
          write(*, '(a)') '  WARNING: '//trim(spname(i))//': the SK file has valence electrons in shells above lmax = '// &
               lsym(lmax(i))//' (occupations s p d f: '//trim(occstr(m%tab(i, i)%occ))//'); they are left out.'
          write(*, '(a)') '           Set lmax to '//lsym(maxloc(merge(1, 0, m%tab(i, i)%occ > 1.0e-8_dp), dim=1, &
               back=.true.) - 1)//' (as MaxAngularMomentum in DFTB+) unless this is intended.'
        end if
      end if
    end do
    ! --- orbitals
    allocate(m%spec(geo%nat), m%off(geo%nat + 1))
    m%off(1) = 1
    m%nelec = 0.0_dp
    do a = 1, geo%nat
      m%spec(a) = 0
      do i = 1, m%nsp
        if (trim(geo%sym(a)) == trim(spname(i))) m%spec(a) = i
      end do
      if (m%spec(a) == 0) call fatal('atom '//trim(geo%sym(a))//' has no species entry')
      m%off(a + 1) = m%off(a) + (m%lmax(m%spec(a)) + 1)**2
      m%nelec = m%nelec + sum(m%tab(m%spec(a), m%spec(a))%occ(0:m%lmax(m%spec(a))))
    end do
    m%norb = m%off(geo%nat + 1) - 1
    m%nspin = merge(2, 1, soc)
    m%nstates = m%nspin * m%norb
    m%nocc = merge(m%nelec, 0.5_dp * m%nelec, soc)
    call model_build(m)
  end subroutine model_setup

  !> New atomic positions (bohr, same atoms and lattice): rebuild neighbour list and elements
  subroutine model_move(m, xyz)
    type(model_t), intent(inout) :: m
    real(dp), intent(in) :: xyz(:, :)
    m%geo%xyz = xyz
    call model_build(m)
  end subroutine model_move

  !> Neighbour list and all two-centre elements for the current geometry
  subroutine model_build(m)
    type(model_t), intent(inout) :: m
    integer :: a, b, i, j, k, ia, n1, n2, n3, nmax(3), cap, nA, nB
    real(dp) :: rcut, frac(3), fmin(3), fmax(3), T(3), d(3), dist, Hb(16, 16), Sb(16, 16)
    real(dp), allocatable :: minv(:, :)
    associate(geo => m%geo)
    if (allocated(m%row)) deallocate(m%row, m%col, m%hv, m%sv, m%dv)
    if (allocated(m%h0)) deallocate(m%h0)
    ! --- neighbour search
    rcut = 0.0_dp
    do i = 1, m%nsp
      do j = 1, m%nsp
        rcut = max(rcut, skf_rmax(m%tab(i, j)))
      end do
    end do
    nmax = 0
    if (geo%periodic) then
      m%recip = recip_vectors(geo%lat)
      allocate(minv(3, 3))
      minv = transpose(m%recip) / (2.0_dp * pi)        ! frac = minv @ xyz
      fmin = huge(1.0_dp); fmax = -huge(1.0_dp)
      do a = 1, geo%nat
        frac = matmul(minv, geo%xyz(:, a))
        fmin = min(fmin, frac); fmax = max(fmax, frac)
      end do
      do k = 1, 3
        nmax(k) = ceiling(rcut * norm2(m%recip(:, k)) / (2.0_dp * pi) + (fmax(k) - fmin(k)))
      end do
    end if
    cap = 4 * m%norb * 16
    allocate(m%row(cap), m%col(cap), m%hv(cap), m%sv(cap), m%dv(3, cap))
    m%nel = 0
    do a = 1, geo%nat                                   ! on-site
      nA = (m%lmax(m%spec(a)) + 1)**2
      Hb = 0; Sb = 0
      ia = 0
      do i = 0, m%lmax(m%spec(a))
        do k = 1, 2 * i + 1
          ia = ia + 1
          Hb(ia, ia) = m%eps(i, m%spec(a)); Sb(ia, ia) = 1.0_dp
        end do
      end do
      call push_block(m, cap, m%off(a), m%off(a), nA, nA, Hb, Sb, [0.0_dp, 0.0_dp, 0.0_dp], .false.)
    end do
    m%npairs = 0
    do a = 1, geo%nat
      do n1 = -nmax(1), nmax(1)
        do n2 = -nmax(2), nmax(2)
          do n3 = -nmax(3), nmax(3)
            T = n1 * geo%lat(:, 1) + n2 * geo%lat(:, 2) + n3 * geo%lat(:, 3)
            do b = 1, geo%nat
              if (b < a) cycle
              if (b == a .and. .not. lex_positive(n1, n2, n3)) cycle
              d = geo%xyz(:, b) + T - geo%xyz(:, a)
              dist = norm2(d)
              if (dist < 1.0e-8_dp) call fatal('overlapping atoms')
              if (dist >= max(skf_rmax(m%tab(m%spec(a), m%spec(b))), skf_rmax(m%tab(m%spec(b), m%spec(a))))) cycle
              nA = (m%lmax(m%spec(a)) + 1)**2; nB = (m%lmax(m%spec(b)) + 1)**2
              call pair_block(m, m%spec(a), m%spec(b), d, Hb, Sb)
              call push_block(m, cap, m%off(a), m%off(b), nA, nB, Hb, Sb, d, .true.)
              m%npairs = m%npairs + 2
            end do
          end do
        end do
      end do
    end do
    allocate(m%h0(m%nel))
    m%h0 = m%hv(1:m%nel)
    end associate
  end subroutine model_build

  !> d/dd of the pair blocks <A mu | B nu>(d) by central differences of the SK evaluation
  !> (as DFTB+ does); dH(:,:,c), dS(:,:,c) for the Cartesian component c of d
  subroutine model_pair_deriv(m, A, B, d, Hb, Sb, dH, dS)
    type(model_t), intent(in) :: m
    integer, intent(in) :: A, B
    real(dp), intent(in) :: d(3)
    real(dp), intent(out) :: Hb(16, 16), Sb(16, 16), dH(16, 16, 3), dS(16, 16, 3)
    real(dp), parameter :: h = 1.0e-5_dp
    real(dp) :: Hp(16, 16), Sp(16, 16), Hm(16, 16), Sm(16, 16), e(3)
    integer :: c
    call pair_block(m, A, B, d, Hb, Sb)
    do c = 1, 3
      e = 0; e(c) = h
      call pair_block(m, A, B, d + e, Hp, Sp)
      call pair_block(m, A, B, d - e, Hm, Sm)
      dH(:, :, c) = (Hp - Hm) / (2 * h)
      dS(:, :, c) = (Sp - Sm) / (2 * h)
    end do
  end subroutine model_pair_deriv

  !> Shell index (1-based, running over all atoms) of every orbital, and the atom of every shell
  subroutine model_shells(m, orb_shell, shell_atom, shell_l, nshell)
    type(model_t), intent(in) :: m
    integer, allocatable, intent(out) :: orb_shell(:), shell_atom(:), shell_l(:)
    integer, intent(out) :: nshell
    integer :: a, l, k, o
    nshell = 0
    do a = 1, m%geo%nat
      nshell = nshell + m%lmax(m%spec(a)) + 1
    end do
    allocate(orb_shell(m%norb), shell_atom(nshell), shell_l(nshell))
    nshell = 0; o = 0
    do a = 1, m%geo%nat
      do l = 0, m%lmax(m%spec(a))
        nshell = nshell + 1
        shell_atom(nshell) = a; shell_l(nshell) = l
        do k = 1, 2 * l + 1
          o = o + 1
          orb_shell(o) = nshell
        end do
      end do
    end do
  end subroutine model_shells

  function occstr(o) result(r)
    real(dp), intent(in) :: o(0:3)
    character(len=40) :: r
    write(r, '(4(f0.2,1x))') o
  end function occstr

  pure logical function lex_positive(n1, n2, n3)
    integer, intent(in) :: n1, n2, n3
    lex_positive = (n1 > 0) .or. (n1 == 0 .and. (n2 > 0 .or. (n2 == 0 .and. n3 > 0)))
  end function lex_positive

  !> Append an (nA x nB) block at (oa, ob) with bond vector d; with both=.true. also its transpose at
  !> (ob, oa) with -d, which keeps H(k) exactly Hermitian.
  subroutine push_block(m, cap, oa, ob, nA, nB, Hb, Sb, d, both)
    type(model_t), intent(inout) :: m
    integer, intent(inout) :: cap
    integer, intent(in) :: oa, ob, nA, nB
    real(dp), intent(in) :: Hb(16, 16), Sb(16, 16), d(3)
    logical, intent(in) :: both
    integer :: i, j
    do i = 1, nA
      do j = 1, nB
        if (Hb(i, j) == 0.0_dp .and. Sb(i, j) == 0.0_dp) cycle
        call add(oa + i - 1, ob + j - 1, Hb(i, j), Sb(i, j), d)
        if (both) call add(ob + j - 1, oa + i - 1, Hb(i, j), Sb(i, j), -d)
      end do
    end do
  contains
    subroutine add(r, c, h, s, dd)
      integer, intent(in) :: r, c
      real(dp), intent(in) :: h, s, dd(3)
      integer, allocatable :: ti(:)
      real(dp), allocatable :: tr(:), t3(:, :)
      if (m%nel == cap) then
        cap = 2 * cap
        allocate(ti(cap)); ti(1:m%nel) = m%row(1:m%nel); call move_alloc(ti, m%row)
        allocate(ti(cap)); ti(1:m%nel) = m%col(1:m%nel); call move_alloc(ti, m%col)
        allocate(tr(cap)); tr(1:m%nel) = m%hv(1:m%nel); call move_alloc(tr, m%hv)
        allocate(tr(cap)); tr(1:m%nel) = m%sv(1:m%nel); call move_alloc(tr, m%sv)
        allocate(t3(3, cap)); t3(:, 1:m%nel) = m%dv(:, 1:m%nel); call move_alloc(t3, m%dv)
      end if
      m%nel = m%nel + 1
      m%row(m%nel) = r; m%col(m%nel) = c; m%hv(m%nel) = h; m%sv(m%nel) = s; m%dv(:, m%nel) = dd
    end subroutine add
  end subroutine push_block

  !> H0 and S blocks <A mu | B nu> for atom A at the origin and B at d
  subroutine pair_block(m, A, B, d, Hb, Sb)
    type(model_t), intent(in) :: m
    integer, intent(in) :: A, B
    real(dp), intent(in) :: d(3)
    real(dp), intent(out) :: Hb(16, 16), Sb(16, 16)
    real(dp) :: hAB(20), sAB(20), hBA(20), sBA(20), Q(3, 3), D3(7, 7, 0:3), FH(7, 7), FS(7, 7), vh, vs, sgn
    integer :: l1, l2, mm, j, ia, ib, n1, n2, lm, k
    Hb = 0; Sb = 0
    call skf_interp(m%tab(A, B), norm2(d), hAB, sAB)
    call skf_interp(m%tab(B, A), norm2(d), hBA, sBA)
    Q = rotation_z_to(d)
    lm = max(m%lmax(A), m%lmax(B))
    do k = 0, lm
      call wigner(k, Q, D3(:, :, k))
    end do
    ia = 0
    do l1 = 0, m%lmax(A)
      n1 = 2 * l1 + 1
      ib = 0
      do l2 = 0, m%lmax(B)
        n2 = 2 * l2 + 1
        FH = 0; FS = 0
        do mm = 0, min(l1, l2)
          if (l1 <= l2) then
            j = skf_col(m%tab(A, B), l1, l2, mm)
            if (j == 0) call fatal('missing SK column '//lsym(l1)//lsym(l2))
            vh = hAB(j); vs = sAB(j)
          else
            j = skf_col(m%tab(B, A), l2, l1, mm)
            if (j == 0) call fatal('missing SK column '//lsym(l2)//lsym(l1))
            sgn = merge(1.0_dp, -1.0_dp, mod(l1 + l2, 2) == 0)
            vh = sgn * hBA(j); vs = sgn * sBA(j)
          end if
          FH(mm + l1 + 1, mm + l2 + 1) = vh; FS(mm + l1 + 1, mm + l2 + 1) = vs
          if (mm > 0) then
            FH(-mm + l1 + 1, -mm + l2 + 1) = vh; FS(-mm + l1 + 1, -mm + l2 + 1) = vs
          end if
        end do
        Hb(ia + 1:ia + n1, ib + 1:ib + n2) = matmul(matmul(D3(1:n1, 1:n1, l1), FH(1:n1, 1:n2)), &
                                                    transpose(D3(1:n2, 1:n2, l2)))
        Sb(ia + 1:ia + n1, ib + 1:ib + n2) = matmul(matmul(D3(1:n1, 1:n1, l1), FS(1:n1, 1:n2)), &
                                                    transpose(D3(1:n2, 1:n2, l2)))
        ib = ib + n2
      end do
      ia = ia + n1
    end do
  end subroutine pair_block

  !> SCC shift H += 1/2 S (V_mu + V_nu), V per atom (hartree) or, with per_orbital, per orbital;
  !> also enters dH/dk through dS/dk
  subroutine model_set_potential(m, V, per_orbital)
    type(model_t), intent(inout) :: m
    real(dp), intent(in) :: V(:)
    logical, intent(in), optional :: per_orbital
    integer :: e, a
    real(dp), allocatable :: u(:)
    allocate(u(m%norb))
    if (present(per_orbital)) then
      if (per_orbital) then
        u = V(1:m%norb)
      else
        do a = 1, m%geo%nat
          u(m%off(a):m%off(a + 1) - 1) = V(a)
        end do
      end if
    else
      do a = 1, m%geo%nat
        u(m%off(a):m%off(a + 1) - 1) = V(a)
      end do
    end if
    do e = 1, m%nel
      m%hv(e) = m%h0(e) + 0.5_dp * m%sv(e) * (u(m%row(e)) + u(m%col(e)))
    end do
  end subroutine model_set_potential

  !> Dense H(k), S(k) (nstates x nstates); k in units of the reciprocal lattice vectors
  subroutine model_hk(m, k, H, S)
    type(model_t), intent(in) :: m
    real(dp), intent(in) :: k(3)
    complex(dp), intent(out) :: H(:, :), S(:, :)
    real(dp) :: kc(3)
    complex(dp) :: ph
    integer :: e, n
    kc = 0.0_dp
    if (m%geo%periodic) kc = matmul(m%recip, k)
    H = 0; S = 0
    n = m%norb
    do e = 1, m%nel
      ph = exp(imag1 * dot_product(kc, m%dv(:, e)))
      H(m%row(e), m%col(e)) = H(m%row(e), m%col(e)) + m%hv(e) * ph
      S(m%row(e), m%col(e)) = S(m%row(e), m%col(e)) + m%sv(e) * ph
    end do
    if (m%soc) then
      H(n + 1:2 * n, n + 1:2 * n) = H(1:n, 1:n)
      S(n + 1:2 * n, n + 1:2 * n) = S(1:n, 1:n)
      call add_soc(m, H)
    end if
  end subroutine model_hk

  !> Analytic dH/dk_a, dS/dk_a for a = 1, 2 (x, y), Cartesian (bohr * hartree, bohr)
  subroutine model_dhk(m, k, dH, dS)
    type(model_t), intent(in) :: m
    real(dp), intent(in) :: k(3)
    complex(dp), intent(out) :: dH(:, :, :), dS(:, :, :)
    real(dp) :: kc(3)
    complex(dp) :: ph
    integer :: e, a, n
    kc = 0.0_dp
    if (m%geo%periodic) kc = matmul(m%recip, k)
    dH = 0; dS = 0
    n = m%norb
    do e = 1, m%nel
      ph = exp(imag1 * dot_product(kc, m%dv(:, e)))
      do a = 1, 2
        dH(m%row(e), m%col(e), a) = dH(m%row(e), m%col(e), a) + imag1 * m%dv(a, e) * m%hv(e) * ph
        dS(m%row(e), m%col(e), a) = dS(m%row(e), m%col(e), a) + imag1 * m%dv(a, e) * m%sv(e) * ph
      end do
    end do
    if (m%soc) then
      dH(n + 1:2 * n, n + 1:2 * n, :) = dH(1:n, 1:n, :)
      dS(n + 1:2 * n, n + 1:2 * n, :) = dS(1:n, 1:n, :)
    end if
  end subroutine model_dhk

  !> Add xi L.S = (xi/2) [[Lz, Lx - i Ly], [Lx + i Ly, -Lz]] on every atom and shell
  subroutine add_soc(m, H)
    type(model_t), intent(in) :: m
    complex(dp), intent(inout) :: H(:, :)
    integer :: a, l, o, n, nl
    real(dp) :: x
    n = m%norb
    do a = 1, m%geo%nat
      o = m%off(a)
      do l = 0, m%lmax(m%spec(a))
        nl = 2 * l + 1
        x = m%xi(l, m%spec(a))
        if (l > 0 .and. x /= 0.0_dp) then
          H(o:o + nl - 1, o:o + nl - 1) = H(o:o + nl - 1, o:o + nl - 1) + 0.5_dp * x * lmat_z(l)
          H(n + o:n + o + nl - 1, n + o:n + o + nl - 1) = H(n + o:n + o + nl - 1, n + o:n + o + nl - 1) &
               - 0.5_dp * x * lmat_z(l)
          H(o:o + nl - 1, n + o:n + o + nl - 1) = H(o:o + nl - 1, n + o:n + o + nl - 1) &
               + 0.5_dp * x * (lmat_x(l) - imag1 * lmat_y(l))
          H(n + o:n + o + nl - 1, o:o + nl - 1) = H(n + o:n + o + nl - 1, o:o + nl - 1) &
               + 0.5_dp * x * (lmat_x(l) + imag1 * lmat_y(l))
        end if
        o = o + nl
      end do
    end do
  end subroutine add_soc

  !> Block-diagonal on-site L_z (spin-doubled with SOC), dense nstates x nstates
  subroutine model_lz_onsite(m, Lop)
    type(model_t), intent(in) :: m
    complex(dp), intent(out) :: Lop(:, :)
    integer :: a, l, o, nl, n
    Lop = 0
    n = m%norb
    do a = 1, m%geo%nat
      o = m%off(a)
      do l = 0, m%lmax(m%spec(a))
        nl = 2 * l + 1
        if (l > 0) then
          Lop(o:o + nl - 1, o:o + nl - 1) = lmat_z(l)
          if (m%soc) Lop(n + o:n + o + nl - 1, n + o:n + o + nl - 1) = lmat_z(l)
        end if
        o = o + nl
      end do
    end do
  end subroutine model_lz_onsite

  !> sigma_z (x) S in the spinor basis (exact spin operator with overlap); S is the spinor S(k)
  subroutine model_sigma_z(m, S, Sz)
    type(model_t), intent(in) :: m
    complex(dp), intent(in) :: S(:, :)
    complex(dp), intent(out) :: Sz(:, :)
    integer :: n
    n = m%norb
    Sz = 0
    Sz(1:n, 1:n) = S(1:n, 1:n)
    Sz(n + 1:2 * n, n + 1:2 * n) = -S(n + 1:2 * n, n + 1:2 * n)
  end subroutine model_sigma_z

  !> Layer index of every atom from gaps > gap (bohr) in z; returns number of layers
  subroutine model_layers(m, gap, layer, nlay)
    type(model_t), intent(in) :: m
    real(dp), intent(in) :: gap
    integer, intent(out) :: layer(:), nlay
    integer :: i, j, idx(m%geo%nat), tmp
    real(dp) :: z(m%geo%nat)
    z = m%geo%xyz(3, :)
    idx = [(i, i = 1, m%geo%nat)]
    do i = 2, m%geo%nat                           ! insertion sort by z
      tmp = idx(i); j = i - 1
      do while (j >= 1)
        if (z(idx(j)) <= z(tmp)) exit
        idx(j + 1) = idx(j); j = j - 1
      end do
      idx(j + 1) = tmp
    end do
    nlay = 1
    layer(idx(1)) = 1
    do i = 2, m%geo%nat
      if (z(idx(i)) - z(idx(i - 1)) > gap) nlay = nlay + 1
      layer(idx(i)) = nlay
    end do
  end subroutine model_layers

end module skal_model
