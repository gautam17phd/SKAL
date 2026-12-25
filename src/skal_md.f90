!> Born–Oppenheimer molecular dynamics on the SCC-DFTB surface (molecules and periodic cells).
!>
!> Integrators: velocity Verlet (NVE); Berendsen velocity rescaling; Nosé–Hoover chain (Martyna–Tuckerman–
!> Klein, Trotter split, length 3); Langevin (BAOAB, Leimkuhler–Matthews). The potential energy is the Mermin
!> free energy (the total energy at T_el = 0), whose exact gradient the forces are. The SCC cycle of each
!> step starts from charges extrapolated linearly from the two previous steps. Periodic atoms are wrapped into the cell for the energy
!> evaluation; the trajectory keeps unwrapped positions (useful for diffusion coefficients).
!>
!> Units inside: bohr, hartree, electron masses, atomic time. Input: fs, K, amu.
module skal_md
  use skal_kinds, only: dp, pi, hartree_ev, bohr_ang, fatal, to_lower
  use skal_model, only: model_t, model_move
  use skal_dftb, only: dftb_opts_t, dftb_res_t, dftb_run
  use skal_parallel, only: par_root, par_sum_r
  implicit none
  private
  public :: md_t, dftb_md, element_mass

  real(dp), parameter :: fs_au = 41.341373335182_dp           ! atomic time units per fs
  real(dp), parameter :: amu_me = 1822.888486209_dp           ! electron masses per amu
  real(dp), parameter :: kb_ha = 3.166811563455e-6_dp         ! hartree per kelvin

  type md_t
    integer :: steps = 1000, nprint = 1, seed = 0, nchain = 3
    real(dp) :: dt = 0.5_dp                                  ! fs
    real(dp) :: temp = 300.0_dp                              ! K: initial velocities and thermostat target
    real(dp) :: tau = 100.0_dp                               ! fs: thermostat time constant (Langevin: 1/friction)
    character(len=16) :: thermostat = 'none'                 ! none | berendsen | nose-hoover | langevin
    logical :: init_vel = .true.                             ! Maxwell–Boltzmann start (else use v0)
    character(len=256) :: prefix = 'skal'
    real(dp), allocatable :: mass(:)                         ! amu, per atom
    real(dp), allocatable :: v0(:, :)                        ! bohr / au time, per atom (if init_vel = .false.)
    logical, allocatable :: fixed(:)
  end type md_t

contains

  subroutine dftb_md(m, o, r, p)
    type(model_t), intent(inout) :: m
    type(dftb_opts_t), intent(in) :: o
    type(dftb_res_t), intent(inout) :: r
    type(md_t), intent(inout) :: p
    integer :: nat, a, it, ndf, nfree, ut, ul, j, nc
    real(dp), allocatable :: x(:, :), v(:, :), f(:, :), ms(:), xi(:, :), xprev(:)
    real(dp) :: dt, kT, ek, epot, ebath, tinst, tsum, esum, c1, c2, lam, ek0, e0
    real(dp) :: q(8), vxi(8), xis(8)
    logical :: io, nhc, lang, ber
    character(len=16) :: th

    io = par_root()
    nat = m%geo%nat
    th = to_lower(p%thermostat)
    if (th == 'nvt') th = 'nose-hoover'
    if (th == 'nosehoover' .or. th == 'nhc') th = 'nose-hoover'
    nhc = th == 'nose-hoover'; lang = th == 'langevin'; ber = th == 'berendsen'
    if (.not. (nhc .or. lang .or. ber .or. th == 'none' .or. th == 'nve')) &
         call fatal('md_thermostat must be none, berendsen, nose-hoover or langevin')
    if ((nhc .or. lang .or. ber) .and. p%temp <= 0) call fatal('a thermostat needs md_temp > 0')
    dt = p%dt * fs_au
    kT = kb_ha * p%temp
    allocate(ms(nat), x(3, nat), v(3, nat), f(3, nat), xi(3, nat))
    if (.not. allocated(p%fixed)) then
      allocate(p%fixed(nat)); p%fixed = .false.
    end if
    ms = p%mass * amu_me
    if (any(ms <= 0)) call fatal('MD needs a positive mass for every atom (md_mass)')
    nfree = count(.not. p%fixed)
    ndf = 3 * nfree
    if (count(p%fixed) == 0 .and. .not. lang) ndf = ndf - 3              ! centre-of-mass motion removed
    if (ndf < 1) call fatal('MD: no degrees of freedom')
    x = m%geo%xyz

    ! ---- initial velocities
    if (p%init_vel) then
      call random_init(p%seed)
      v = 0
      if (p%temp > 0) then
        call gauss(xi)
        do a = 1, nat
          v(:, a) = xi(:, a) * sqrt(kb_ha * p%temp / ms(a))
        end do
      end if
    else
      v = p%v0
    end if
    call clean(v)
    if (p%init_vel .and. p%temp > 0) then                                ! exact initial temperature
      ek = kinetic(v)
      if (ek > 0) v = v * sqrt(0.5_dp * ndf * kb_ha * p%temp / ek)
    end if

    ! ---- thermostat state
    nc = max(1, min(p%nchain, 8))
    vxi = 0; xis = 0
    q = kT * (p%tau * fs_au)**2
    q(1) = ndf * q(1)
    c1 = exp(-dt / (p%tau * fs_au)); c2 = sqrt(1.0_dp - c1 * c1)
    ebath = 0

    call force(x, epot)
    ek = kinetic(v)
    e0 = epot + ek
    if (io) then
      open(newunit=ut, file=trim(p%prefix)//'_md.xyz', status='replace')
      open(newunit=ul, file=trim(p%prefix)//'_md.dat', status='replace')
      write(ul, '(a)') '# SKAL MD   thermostat '//trim(th)
      write(ul, '(a,i0)') '# atoms = ', nat
      write(ul, '(a,f8.4,a,f10.2,a,f10.2,a,i0)') '# dt(fs) = ', p%dt, '   T0(K) = ', p%temp, '   tau(fs) = ', p%tau, &
           '   degrees of freedom = ', ndf
      write(ul, '(a)') '#  step     time(fs)        E_pot(Ha)          E_kin(Ha)       T(K)     E_conserved(Ha)  ' // &
           '  drift(Ha/atom)  SCC_iter'
      write(*, '(a,a,a,f0.3,a,f0.1,a,i0,a)') '  MD: thermostat ', trim(th), ', dt ', p%dt, ' fs, T0 ', p%temp, &
           ' K, ', p%steps, ' steps'
      write(*, '(a)') '      step   time (fs)        E_pot (Ha)       T (K)    E_conserved (Ha)   drift (Ha/atom)'
    end if
    tsum = 0; esum = 0
    call report(0)

    do it = 1, p%steps
      if (lang) then                                       ! BAOAB
        v = v + 0.5_dp * dt * acc(f)
        x = x + 0.5_dp * dt * v
        ek0 = kinetic(v)
        call gauss(xi)
        do a = 1, nat
          v(:, a) = c1 * v(:, a) + c2 * sqrt(kT / ms(a)) * xi(:, a)
        end do
        call clean(v, keep_com=.true.)
        ebath = ebath + ek0 - kinetic(v)
        x = x + 0.5_dp * dt * v
        call force(x, epot)
        v = v + 0.5_dp * dt * acc(f)
      else
        if (nhc) call nhc_half(v)
        v = v + 0.5_dp * dt * acc(f)
        x = x + dt * v
        call force(x, epot)
        v = v + 0.5_dp * dt * acc(f)
        if (nhc) call nhc_half(v)
        if (ber) then
          ek0 = kinetic(v)
          tinst = 2.0_dp * ek0 / (ndf * kb_ha)
          lam = sqrt(max(0.0_dp, 1.0_dp + dt / (p%tau * fs_au) * (p%temp / max(tinst, 1.0e-10_dp) - 1.0_dp)))
          lam = min(max(lam, 0.8_dp), 1.25_dp)
          v = v * lam
          ebath = ebath + ek0 - kinetic(v)
        end if
      end if
      call report(it)
    end do

    if (io) then
      close(ut); close(ul)
      write(*, '(a,f12.3,a,f16.10,a)') '  MD averages: T ', tsum / max(p%steps, 1), ' K   E_pot ', &
           esum / max(p%steps, 1), ' Ha'
      write(*, '(a)') '  wrote '//trim(p%prefix)//'_md.xyz (extended xyz: positions A, velocities A/fs) and ' &
           //trim(p%prefix)//'_md.dat'
    end if
    p%v0 = v
    m%geo%xyz = x                                          ! final (unwrapped) positions
    call model_move(m, wrapped(x))

  contains

    subroutine force(xx, e)
      real(dp), intent(in) :: xx(:, :)
      real(dp), intent(out) :: e
      real(dp), allocatable :: xcur(:)
      call model_move(m, wrapped(xx))
      if (allocated(r%x)) then                             ! linear extrapolation of the SCC charges
        xcur = r%x
        if (allocated(xprev)) then
          if (size(xprev) == size(xcur)) r%x = 2.0_dp * xcur - xprev
        end if
        xprev = xcur
      end if
      call dftb_run(m, o, r)
      if (.not. r%converged .and. (o%scc .or. o%spin) .and. io) &
           write(*, '(a)') '  WARNING: SCC not converged in this MD step (energy conservation will suffer)'
      e = r%e_mermin
      f = r%f
      do a = 1, nat
        if (p%fixed(a)) f(:, a) = 0
      end do
    end subroutine force

    function acc(ff) result(aa)
      real(dp), intent(in) :: ff(:, :)
      real(dp) :: aa(3, size(ff, 2))
      integer :: b
      do b = 1, size(ff, 2)
        aa(:, b) = ff(:, b) / ms(b)
      end do
    end function acc

    real(dp) function kinetic(vv)
      real(dp), intent(in) :: vv(:, :)
      integer :: b
      kinetic = 0
      do b = 1, nat
        kinetic = kinetic + 0.5_dp * ms(b) * dot_product(vv(:, b), vv(:, b))
      end do
    end function kinetic

    !> zero velocities of fixed atoms; remove the centre-of-mass velocity (no fixed atoms)
    subroutine clean(vv, keep_com)
      real(dp), intent(inout) :: vv(:, :)
      logical, intent(in), optional :: keep_com
      real(dp) :: pc(3)
      integer :: b
      do b = 1, nat
        if (p%fixed(b)) vv(:, b) = 0
      end do
      if (present(keep_com)) then
        if (keep_com) return
      end if
      if (count(p%fixed) > 0) return
      pc = 0
      do b = 1, nat
        pc = pc + ms(b) * vv(:, b)
      end do
      do b = 1, nat
        vv(:, b) = vv(:, b) - pc / sum(ms)
      end do
    end subroutine clean

    !> Nosé–Hoover chain, half step dt/2 (Martyna, Tuckerman, Tobias, Klein, Mol. Phys. 87, 1117 (1996))
    subroutine nhc_half(vv)
      real(dp), intent(inout) :: vv(:, :)
      real(dp) :: g, k2, s, h
      integer :: jj
      h = 0.5_dp * dt
      k2 = 2.0_dp * kinetic(vv)
      g = gforce(nc, k2)
      vxi(nc) = vxi(nc) + 0.25_dp * dt * g
      do jj = nc - 1, 1, -1
        vxi(jj) = vxi(jj) * exp(-0.125_dp * dt * vxi(jj + 1))
        vxi(jj) = vxi(jj) + 0.25_dp * dt * gforce(jj, k2)
        vxi(jj) = vxi(jj) * exp(-0.125_dp * dt * vxi(jj + 1))
      end do
      s = exp(-h * vxi(1))
      vv = vv * s; k2 = k2 * s * s
      xis(1:nc) = xis(1:nc) + h * vxi(1:nc)
      do jj = 1, nc - 1
        vxi(jj) = vxi(jj) * exp(-0.125_dp * dt * vxi(jj + 1))
        vxi(jj) = vxi(jj) + 0.25_dp * dt * gforce(jj, k2)
        vxi(jj) = vxi(jj) * exp(-0.125_dp * dt * vxi(jj + 1))
      end do
      vxi(nc) = vxi(nc) + 0.25_dp * dt * gforce(nc, k2)
    end subroutine nhc_half

    real(dp) function gforce(jj, k2)
      integer, intent(in) :: jj
      real(dp), intent(in) :: k2
      if (jj == 1) then
        gforce = (k2 - ndf * kT) / q(1)
      else
        gforce = (q(jj - 1) * vxi(jj - 1)**2 - kT) / q(jj)
      end if
    end function gforce

    real(dp) function conserved()
      conserved = epot + kinetic(v) + ebath
      if (nhc) conserved = conserved + sum(0.5_dp * q(1:nc) * vxi(1:nc)**2) + ndf * kT * xis(1) &
           + kT * sum(xis(2:nc))
    end function conserved

    subroutine report(step)
      integer, intent(in) :: step
      real(dp) :: ekk, ec
      integer :: b
      ekk = kinetic(v)
      tinst = 2.0_dp * ekk / (ndf * kb_ha)
      ec = conserved()
      if (step > 0) then
        tsum = tsum + tinst; esum = esum + epot
      end if
      if (.not. io) return
      write(ul, '(i8,f13.3,2f19.10,f11.3,f19.10,es16.6,i6)') step, step * p%dt, epot, ekk, tinst, ec, &
           (ec - e0) / nat, r%iters
      if (mod(step, max(p%nprint, 1)) /= 0 .and. step /= p%steps) return
      write(ut, '(i0)') nat
      if (m%geo%periodic) then
        write(ut, '(a,9f14.8,a,f0.3,a,f0.10,a,f0.3)') 'Lattice="', m%geo%lat * bohr_ang, &
             '" Properties=species:S:1:pos:R:3:vel:R:3 time_fs=', step * p%dt, ' energy_Ha=', epot, ' T_K=', tinst
      else
        write(ut, '(a,f0.3,a,f0.10,a,f0.3)') 'Properties=species:S:1:pos:R:3:vel:R:3 time_fs=', step * p%dt, &
             ' energy_Ha=', epot, ' T_K=', tinst
      end if
      do b = 1, nat
        write(ut, '(a4,3f16.8,3es18.8)') m%geo%sym(b), x(:, b) * bohr_ang, v(:, b) * bohr_ang * fs_au
      end do
      flush(ut); flush(ul)
      write(*, '(i10,f12.3,f19.10,f11.2,f19.10,es14.4)') step, step * p%dt, epot, tinst, ec, (ec - e0) / nat
    end subroutine report

    !> positions folded into the cell (fractional coordinates in [0, 1))
    function wrapped(xx) result(xw)
      real(dp), intent(in) :: xx(:, :)
      real(dp) :: xw(3, size(xx, 2)), fr(3)
      integer :: b, k
      xw = xx
      if (.not. m%geo%periodic) return
      do b = 1, size(xx, 2)
        do k = 1, 3
          fr(k) = dot_product(m%recip(:, k), xx(:, b)) / (2.0_dp * pi)
        end do
        fr = fr - floor(fr)
        xw(:, b) = matmul(m%geo%lat, fr)
      end do
    end function wrapped

    !> standard normal numbers, drawn on rank 0 and shared (identical trajectories on every rank)
    subroutine gauss(g)
      real(dp), intent(out) :: g(:, :)
      real(dp) :: u1, u2
      integer :: b, k
      g = 0
      if (io) then
        do b = 1, size(g, 2)
          do k = 1, 3
            call random_number(u1); call random_number(u2)
            g(k, b) = sqrt(-2.0_dp * log(max(u1, 1.0e-300_dp))) * cos(2.0_dp * pi * u2)
          end do
        end do
      end if
      call par_sum_r(g, size(g))
    end subroutine gauss
  end subroutine dftb_md

  subroutine random_init(seed)
    integer, intent(in) :: seed
    integer :: n, i
    integer, allocatable :: s(:)
    call random_seed(size=n)
    allocate(s(n))
    if (seed > 0) then
      s = [(seed * 7919 + 104729 * i, i = 1, n)]
      call random_seed(put=s)
    else
      call random_seed()
    end if
  end subroutine random_init

  !> Standard atomic weight (amu) by element symbol; 0 if unknown
  real(dp) function element_mass(sym) result(w)
    character(len=*), intent(in) :: sym
    character(len=2), parameter :: el(103) = [character(len=2) :: 'H', 'He', 'Li', 'Be', 'B', 'C', 'N', 'O', 'F', &
         'Ne', 'Na', 'Mg', 'Al', 'Si', 'P', 'S', 'Cl', 'Ar', 'K', 'Ca', 'Sc', 'Ti', 'V', 'Cr', 'Mn', 'Fe', 'Co', 'Ni', &
         'Cu', 'Zn', 'Ga', 'Ge', 'As', 'Se', 'Br', 'Kr', 'Rb', 'Sr', 'Y', 'Zr', 'Nb', 'Mo', 'Tc', 'Ru', 'Rh', 'Pd', &
         'Ag', 'Cd', 'In', 'Sn', 'Sb', 'Te', 'I', 'Xe', 'Cs', 'Ba', 'La', 'Ce', 'Pr', 'Nd', 'Pm', 'Sm', 'Eu', 'Gd', &
         'Tb', 'Dy', 'Ho', 'Er', 'Tm', 'Yb', 'Lu', 'Hf', 'Ta', 'W', 'Re', 'Os', 'Ir', 'Pt', 'Au', 'Hg', 'Tl', 'Pb', &
         'Bi', 'Po', 'At', 'Rn', 'Fr', 'Ra', 'Ac', 'Th', 'Pa', 'U', 'Np', 'Pu', 'Am', 'Cm', 'Bk', 'Cf', 'Es', 'Fm', &
         'Md', 'No', 'Lr']
    real(dp), parameter :: wt(103) = [1.008_dp, 4.0026_dp, 6.94_dp, 9.0122_dp, 10.81_dp, 12.011_dp, 14.007_dp, &
         15.999_dp, 18.998_dp, 20.180_dp, 22.990_dp, 24.305_dp, 26.982_dp, 28.085_dp, 30.974_dp, 32.06_dp, 35.45_dp, &
         39.948_dp, 39.098_dp, 40.078_dp, 44.956_dp, 47.867_dp, 50.942_dp, 51.996_dp, 54.938_dp, 55.845_dp, &
         58.933_dp, 58.693_dp, 63.546_dp, 65.38_dp, 69.723_dp, 72.630_dp, 74.922_dp, 78.971_dp, 79.904_dp, &
         83.798_dp, 85.468_dp, 87.62_dp, 88.906_dp, 91.224_dp, 92.906_dp, 95.95_dp, 98.0_dp, 101.07_dp, 102.91_dp, &
         106.42_dp, 107.87_dp, 112.41_dp, 114.82_dp, 118.71_dp, 121.76_dp, 127.60_dp, 126.90_dp, 131.29_dp, &
         132.91_dp, 137.33_dp, 138.91_dp, 140.12_dp, 140.91_dp, 144.24_dp, 145.0_dp, 150.36_dp, 151.96_dp, &
         157.25_dp, 158.93_dp, 162.50_dp, 164.93_dp, 167.26_dp, 168.93_dp, 173.05_dp, 174.97_dp, 178.49_dp, &
         180.95_dp, 183.84_dp, 186.21_dp, 190.23_dp, 192.22_dp, 195.08_dp, 196.97_dp, 200.59_dp, 204.38_dp, &
         207.2_dp, 208.98_dp, 209.0_dp, 210.0_dp, 222.0_dp, 223.0_dp, 226.0_dp, 227.0_dp, 232.04_dp, 231.04_dp, &
         238.03_dp, 237.0_dp, 244.0_dp, 243.0_dp, 247.0_dp, 247.0_dp, 251.0_dp, 252.0_dp, 257.0_dp, 258.0_dp, &
         259.0_dp, 266.0_dp]
    integer :: i
    character(len=2) :: s
    s = adjustl(sym)
    if (len_trim(s) == 2) s(2:2) = achar(iachar(s(2:2)) + merge(32, 0, iachar(s(2:2)) <= 90 .and. iachar(s(2:2)) >= 65))
    w = 0
    do i = 1, size(el)
      if (trim(el(i)) == trim(s)) then
        w = wt(i); return
      end if
    end do
  end function element_mass
end module skal_md
