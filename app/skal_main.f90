!> SKAL — Slater–Koster Atomistic Library
!> Driver: reads the &skal namelist (default file skal.in, or the first command-line argument).
!>
!> tasks
!>   bands        band structure along a k-path (+ <sigma_z> with SOC), Fermi level / gap on a grid
!>   response     at listed k-points: band-edge table (E, L_itin, L_atom, Sigma, g, Omega, layer weights)
!>                and optical table (|P+|^2, |P-|^2, eta) for all valence -> conduction pairs shown
!>   berrymap     Berry curvature over a kx-ky window (occupied, top valence, lowest conduction, spin)
!>                and the Chern number / valley integrals on a full-BZ grid
!>   stern_check  window + Sternheimer evaluation vs full sum over states (validation of the formulas)
!>   scc          (molecules) SCC-DFTB energy, Mulliken charges, spin moments and analytic forces
!>   opt          (molecules) geometry optimisation (BFGS or FIRE) with SCC-DFTB forces
!>   force_check  (molecules) analytic forces vs central finite differences of the energy
!> MPI: k-points (and map points) are distributed over ranks; results are summed on all ranks and
!> written by rank 0.
program skal
  use skal_kinds, only: dp, pi, hartree_ev, bohr_ang, fatal, lsym, to_lower
  use skal_parallel
  use, intrinsic :: iso_fortran_env, only: output_unit
  use skal_skf, only: skf_rmax
  use skal_geometry, only: geo_t, read_gen
  use skal_model, only: model_t, model_setup, model_set_potential, model_layers, maxsp, model_move
  use skal_response
  use skal_sternheimer, only: stern_moments
  use skal_dftb, only: dftb_opts_t, dftb_res_t, dftb_run, dftb_relax, dftb_print
  use skal_md, only: md_t, dftb_md, element_mass
  use skal_banner, only: banner_lines
  implicit none

  integer, parameter :: maxk = 64
  ! ------------------------------------------------------------------ namelist
  character(len=32) :: task = 'bands'
  character(len=512) :: geometry = 'geo.gen', skf_prefix = './', skf_separator = '-', skf_suffix = '.skf'
  character(len=512) :: potential_file = '', out_prefix = 'skal'
  character(len=8) :: species(maxsp) = '', lmax(maxsp) = ''
  logical :: soc = .false.
  real(dp) :: soc_xi(0:3, maxsp) = 0.0_dp            ! hartree, per species: s p d f
  integer :: npath = 0, npts = 60, grid(3) = [12, 12, 1], nk = 0, nshow = 4, map_n = 61, chern_n = 48
  real(dp) :: kpath(3, maxk) = 0.0_dp, klist(3, maxk) = 0.0_dp, kvalley(3) = [1.0_dp / 3, -1.0_dp / 3, 0.0_dp]
  character(len=8) :: labels(maxk) = ''
  real(dp) :: layer_gap = 2.5_dp                      ! angstrom
  integer :: nwin = 16
  integer :: verbose = 0                              ! 0 quiet, 1 setup + progress, 2 + timings per step
  ! --- SCC-DFTB, spin, optimisation (molecules)
  integer, parameter :: maxat = 4096
  logical :: scc = .true., shell_resolved = .false., spin_pol = .false.
  real(dp) :: charge = 0.0_dp, temperature = 0.0_dp, scc_tol = 1.0e-7_dp, mix_param = 0.25_dp
  integer :: max_scc = 500, mix_hist = 40
  real(dp) :: spin_w(0:3, 0:3, maxsp) = 0.0_dp         ! hartree, per species, shell x shell
  real(dp) :: init_spin(3, maxat) = 0.0_dp            ! initial moment per atom (electrons, x y z)
  character(len=16) :: opt_method = 'bfgs'
  real(dp) :: opt_fmax = 1.0e-4_dp, opt_maxstep = 0.2_dp   ! hartree/bohr, bohr
  integer :: opt_steps = 200, fixed_atoms(maxat) = 0
  logical :: scc_first = .false.                      ! bands/response/berrymap on the converged SCC potential
  ! --- molecular dynamics
  integer :: md_steps = 1000, md_print = 1, md_seed = 0, md_chain = 3
  real(dp) :: md_dt = 0.5_dp, md_temp = 300.0_dp, md_tau = 100.0_dp     ! fs, K, fs
  character(len=16) :: md_thermostat = 'none'
  real(dp) :: md_mass(maxsp) = 0.0_dp                 ! amu per species (default: SK file, else standard weight)
  character(len=512) :: md_velocities = ''            ! restart: velocities (A/fs), one line per atom
  integer :: kgrid(3) = [1, 1, 1]                     ! SCC k-point grid (periodic), k = (j + kshift) / kgrid
  real(dp) :: kshift(3) = 0.0_dp
  namelist /skal_input/ task, geometry, skf_prefix, skf_separator, skf_suffix, potential_file, out_prefix, &
       species, lmax, soc, soc_xi, npath, npts, kpath, labels, grid, nk, klist, nshow, layer_gap, kvalley, &
       map_n, chern_n, nwin, verbose, scc, shell_resolved, spin_pol, charge, temperature, scc_tol, mix_param, &
       max_scc, mix_hist, spin_w, init_spin, opt_method, opt_fmax, opt_maxstep, opt_steps, fixed_atoms, &
       kgrid, kshift, scc_first, md_steps, md_print, md_seed, md_chain, md_dt, md_temp, md_tau, md_thermostat, &
       md_mass, md_velocities

  type(geo_t) :: geo
  type(model_t) :: m
  character(len=512) :: infile
  integer :: nsp, i, u, ios, lm(maxsp)
  real(dp) :: t0, tk = 0.0_dp
  real(dp), allocatable :: V(:)

  call par_init()
  t0 = par_wtime()
  infile = 'skal.in'
  if (command_argument_count() >= 1) call get_command_argument(1, infile)
  open(newunit=u, file=infile, status='old', action='read', iostat=ios)
  if (ios /= 0) call fatal('cannot open input '//trim(infile))
  read(u, nml=skal_input, iostat=ios)
  if (ios /= 0) call fatal('error reading namelist &skal_input in '//trim(infile))
  close(u)

  nsp = count(len_trim(species) > 0)
  do i = 1, nsp
    lm(i) = index('spdf', trim(to_lower(lmax(i)))) - 1
    if (lm(i) < 0) call fatal('lmax must be s, p, d or f')
  end do
  call read_gen(geometry, geo)
  if (par_root()) call print_banner()
  if (verbose >= 1 .and. par_root()) write(*, '(a)') '  reading '//trim(geometry)//' and SK tables ...'
  call model_setup(m, geo, species(1:nsp), lm(1:nsp), skf_prefix, skf_separator, skf_suffix, soc, soc_xi(:, 1:nsp))
  if (len_trim(potential_file) > 0) then
    allocate(V(geo%nat))
    open(newunit=u, file=potential_file, status='old', action='read')
    read(u, *) V
    close(u)
    call model_set_potential(m, V)
  end if
  if (par_root()) then
    write(*, '(a,i0,a,i0,a,i0,a,f0.1,a,i0,a,i0,a)') '  ', geo%nat, ' atoms, ', m%norb, ' orbitals, ', m%nstates, &
         ' states, ', m%nelec, ' electrons, ', m%npairs, ' pair blocks, ', par_size(), ' MPI rank(s)'
    if (soc) write(*, '(a)') '  spin-orbit coupling on'
  end if
  if (verbose >= 1 .and. par_root()) call report_setup()
  if (scc_first) call prepare_scc_potential()

  select case (trim(to_lower(task)))
  case ('bands')
    call task_bands()
  case ('response')
    call task_response()
  case ('berrymap')
    call task_berrymap()
  case ('stern_check')
    call task_stern_check()
  case ('scc', 'energy', 'forces')
    call task_scc()
  case ('opt', 'optimise', 'optimize', 'relax')
    call task_opt()
  case ('md', 'dynamics')
    call task_md()
  case ('force_check')
    call task_force_check()
  case default
    call fatal('unknown task '//trim(task))
  end select
  if (par_root()) write(*, '(a,f0.2,a)') '  wall time ', par_wtime() - t0, ' s'
  call par_finalize()

contains

  integer function nocc_int()
    nocc_int = nint(m%nocc)
  end function nocc_int

  !> verbose >= 1: one line per work item (every ~5% of them at level 1 for long loops), from every rank
  subroutine progress(label, i, n, dt)
    character(len=*), intent(in) :: label
    integer, intent(in) :: i, n
    real(dp), intent(in) :: dt
    integer :: every
    if (verbose < 1) return
    every = 1
    if (verbose == 1) every = max(1, n / 20)
    if (mod(i - 1, every) /= 0 .and. i /= n) return
    write(output_unit, '(a,i0,a,a,1x,i0,a,i0,a,f0.3,a)') '  [rank ', par_rank(), '] ', label, i, ' / ', n, &
         '   ', dt, ' s'
    flush(output_unit)
  end subroutine progress

  !> verbose >= 2: time of one step; t is reset to now
  subroutine stage(label, t)
    character(len=*), intent(in) :: label
    real(dp), intent(inout) :: t
    real(dp) :: now
    now = par_wtime()
    if (verbose >= 2) then
      write(output_unit, '(a,i0,a,a,f0.3,a)') '  [rank ', par_rank(), ']     ', label//' ', now - t, ' s'
      flush(output_unit)
    end if
    t = now
  end subroutine stage

  !> verbose >= 1: model and run summary
  subroutine report_setup()
    integer :: i, j, nkwork
    real(dp) :: rc, mem
    character(len=8) :: lmaxs
    write(*, '(a)') '  -------------------------------------------------------------------------'
    write(*, '(a)') '  species  lmax  on-site energies s p d f (eV)              valence e   SOC xi s p d f (eV)'
    do i = 1, m%nsp
      lmaxs = lsym(m%lmax(i))
      write(*, '(2x,a8,1x,a4,1x,4f9.4,3x,f8.3,3x,4f8.4)') m%spname(i), lmaxs, m%eps(:, i) * hartree_ev, &
           sum(m%tab(i, i)%occ(0:m%lmax(i))), m%xi(:, i) * hartree_ev
    end do
    rc = 0.0_dp
    do i = 1, m%nsp
      do j = 1, m%nsp
        write(*, '(a,a,a,f0.4,a,i0,a,f0.2,a)') '  SK table ', trim(m%tab(i, j)%path), ': dr = ', m%tab(i, j)%dr, &
             ' bohr, ', m%tab(i, j)%ngrid, ' points, cutoff ', skf_rmax(m%tab(i, j)) * bohr_ang, ' A'
        rc = max(rc, skf_rmax(m%tab(i, j)))
      end do
    end do
    write(*, '(a,f0.2,a,i0,a)') '  neighbour cutoff ', rc * bohr_ang, ' A; ', m%nel, ' stored two-centre elements'
    do i = 1, m%nsp
      do j = i, m%nsp
        associate(t => m%tab(i, j))
        if (t%has_spline) then
          write(*, '(a,a,a,a,a,i0,a,f0.3,a,f0.3,a)') '  repulsive ', trim(m%spname(i)), '-', trim(m%spname(j)), &
               ': spline, ', t%nspl, ' intervals, from ', t%spl_r(1, 1) * bohr_ang, ' to ', t%spl_cut * bohr_ang, ' A'
        else if (t%poly_cut > 0.0_dp .and. any(t%poly_c /= 0.0_dp)) then
          write(*, '(a,a,a,a,a,f0.3,a)') '  repulsive ', trim(m%spname(i)), '-', trim(m%spname(j)), &
               ': polynomial, cutoff ', t%poly_cut * bohr_ang, ' A'
        else
          write(*, '(a,a,a,a,a)') '  repulsive ', trim(m%spname(i)), '-', trim(m%spname(j)), ': NONE in the SK file (zero)'
        end if
        end associate
      end do
    end do
    do i = 1, m%nsp
      write(*, '(a,a,a,4f9.4,a,4f7.3)') '  Hubbard U ', trim(m%spname(i)), ' (s p d f, Ha):', m%tab(i, i)%hubbard, &
           '   occupations:', m%tab(i, i)%occ
    end do
    if (geo%periodic) write(*, '(a,3f10.4)') '  lattice vector lengths (A):', [(norm2(geo%lat(:, i)) * bohr_ang, i = 1, 3)]
    write(*, '(a,f0.1)') '  occupied states per k: ', m%nocc
    select case (trim(to_lower(task)))
    case ('bands')
      nkwork = (npath - 1) * npts + 1 + product(grid)
      mem = 3.0_dp
    case ('berrymap')
      nkwork = map_n * map_n + chern_n * chern_n
      mem = 12.0_dp
    case default
      nkwork = nk
      mem = 12.0_dp
    end select
    mem = mem * 16.0_dp * real(m%nstates, dp)**2 / 1024.0_dp**3
    write(*, '(a,a,i0,a,i0,a,f0.2,a)') '  task ', trim(task)//': ', nkwork, ' k-point diagonalisations over ', &
         par_size(), ' rank(s); about ', mem, ' GB of dense matrices per rank'
    write(*, '(a)') '  -------------------------------------------------------------------------'
  end subroutine report_setup

  !> k-path points (fractional) and cumulative distance (1/angstrom)
  subroutine build_path(kp, x)
    real(dp), allocatable, intent(out) :: kp(:, :), x(:)
    integer :: s, j, n
    real(dp) :: t
    if (npath < 2) call fatal('npath >= 2 required')
    n = (npath - 1) * npts + 1
    allocate(kp(3, n), x(n))
    kp(:, 1) = kpath(:, 1)
    n = 1
    do s = 1, npath - 1
      do j = 1, npts
        t = real(j, dp) / npts
        n = n + 1
        kp(:, n) = kpath(:, s) + t * (kpath(:, s + 1) - kpath(:, s))
      end do
    end do
    x(1) = 0.0_dp
    do j = 2, n
      x(j) = x(j - 1) + norm2(matmul(m%recip, kp(:, j) - kp(:, j - 1))) / bohr_ang
    end do
  end subroutine build_path

  !> T = 0 Fermi level on the grid: mid-gap if band nocc lies below band nocc+1 everywhere
  subroutine fermi_level(ef, vbm, cbm, insulator)
    real(dp), intent(out) :: ef, vbm, cbm
    logical, intent(out) :: insulator
    real(dp), allocatable :: E(:, :), eall(:)
    type(kstate_t) :: ks
    integer :: nkg, i1, i2, i3, ik, no, nfill
    real(dp) :: k(3)
    nkg = product(grid)
    allocate(E(m%nstates, nkg))
    E = 0.0_dp
    ik = 0
    do i1 = 0, grid(1) - 1
      do i2 = 0, grid(2) - 1
        do i3 = 0, grid(3) - 1
          ik = ik + 1
          if (.not. par_mine(ik)) cycle
          k = [real(i1, dp) / grid(1), real(i2, dp) / grid(2), real(i3, dp) / grid(3)]
          tk = par_wtime()
          call solve_k(m, k, ks, .false.)
          E(:, ik) = ks%e
          call progress('Fermi grid k-point', ik, nkg, par_wtime() - tk)
        end do
      end do
    end do
    call par_sum_r(E, size(E))
    no = nocc_int()
    vbm = maxval(E(no, :)); cbm = minval(E(no + 1, :))
    insulator = (cbm - vbm > 1.0e-6_dp)
    if (insulator) then
      ef = 0.5_dp * (vbm + cbm)
    else
      eall = pack(E, .true.)
      call sort(eall)
      nfill = int(m%nocc * nkg + 1.0e-9_dp)
      vbm = eall(nfill); cbm = eall(min(nfill + 1, size(eall)))
      ef = 0.5_dp * (vbm + cbm)
    end if
  end subroutine fermi_level

  subroutine sort(a)
    real(dp), intent(inout) :: a(:)
    integer :: i, j
    real(dp) :: t
    do i = 2, size(a)                      ! shell sort would be faster; sizes here are modest
      t = a(i); j = i - 1
      do while (j >= 1)
        if (a(j) <= t) exit
        a(j + 1) = a(j); j = j - 1
      end do
      a(j + 1) = t
    end do
  end subroutine sort

  ! ================================================================== bands
  subroutine task_bands()
    real(dp), allocatable :: kp(:, :), x(:), E(:, :), SZ(:, :)
    type(kstate_t) :: ks
    integer :: nkp, ik, u2, j
    real(dp) :: ef, vbm, cbm
    logical :: ins
    call build_path(kp, x)
    nkp = size(x)
    allocate(E(m%nstates, nkp), SZ(m%nstates, nkp))
    E = 0; SZ = 0
    do ik = 1, nkp
      if (.not. par_mine(ik)) cycle
      tk = par_wtime()
      call solve_k(m, kp(:, ik), ks, soc)
      E(:, ik) = ks%e
      if (soc) then
        call resolve_degenerate(m, ks)
        SZ(:, ik) = ks%sigma
      end if
      call progress('band-path k-point', ik, nkp, par_wtime() - tk)
    end do
    call par_sum_r(E, size(E))
    call par_sum_r(SZ, size(SZ))
    ef = 0.0_dp
    if (geo%periodic) call fermi_level(ef, vbm, cbm, ins)
    if (par_root()) then
      if (geo%periodic) then
        if (ins) then
          write(*, '(a,f12.6,a,f10.6,a)') '  Fermi level (T=0, grid) ', ef * hartree_ev, ' eV; gap ', &
               (cbm - vbm) * hartree_ev, ' eV'
        else
          write(*, '(a,f12.6,a)') '  Fermi level (T=0, grid) ', ef * hartree_ev, ' eV; metallic on this grid'
        end if
      end if
      open(newunit=u2, file=trim(out_prefix)//'_bands.dat', status='replace')
      write(u2, '(a,f14.8,a,i0,a,l1)') '# SKAL bands; E_F(eV) = ', ef * hartree_ev, '  nstates = ', m%nstates, &
           '  soc = ', soc
      write(u2, '(a)', advance='no') '# ticks:'
      do j = 1, npath
        write(u2, '(1x,a,"=",f0.6)', advance='no') trim(labels(j)), x((j - 1) * npts + 1)
      end do
      write(u2, *)
      write(u2, '(a)') '# columns: k-distance (1/A), E_1 ... E_n (eV); with SOC the next n columns are <sigma_z>'
      do ik = 1, nkp
        write(u2, '(f14.8)', advance='no') x(ik)
        write(u2, '(*(1x,f15.9))', advance='no') E(:, ik) * hartree_ev
        if (soc) write(u2, '(*(1x,f12.8))', advance='no') SZ(:, ik)
        write(u2, *)
      end do
      close(u2)
      write(*, '(a)') '  wrote '//trim(out_prefix)//'_bands.dat'
    end if
  end subroutine task_bands

  ! ================================================================== response
  subroutine task_response()
    type(kstate_t) :: ks
    integer :: ik, n, no, i, j, u2, u3, nlay, idx, nrow, ncol
    integer, allocatable :: layer(:)
    real(dp), allocatable :: tab(:, :, :), opt(:, :, :), w(:)
    real(dp) :: pp, pm, eta, ws, ts
    if (nk < 1) call fatal('response: give nk and klist')
    allocate(layer(geo%nat))
    call model_layers(m, layer_gap / bohr_ang, layer, nlay)
    no = nocc_int()
    nrow = 2 * nshow
    ncol = 7 + nlay
    allocate(tab(ncol, nrow, nk), opt(5, nshow * nshow, nk), w(nlay))
    tab = 0; opt = 0
    do ik = 1, nk
      if (.not. par_mine(ik)) cycle
      tk = par_wtime(); ts = tk
      call solve_k(m, klist(:, ik), ks, .true.)
      call stage('diagonalisation', ts)
      call resolve_degenerate(m, ks, no - nshow + 1, no + nshow)
      call stage('degenerate sets, L_atom, Sigma', ts)
      call compute_velocity(m, ks, no - nshow + 1, no + nshow)
      call stage('velocity matrix (window rows)', ts)
      do i = 1, nrow
        n = no - nshow + i
        call layer_weights(ks, n, layer, nlay, w)
        tab(:, i, ik) = [real(n - no, dp), ks%e(n) * hartree_ev, l_itin(ks, n), ks%latom(n), ks%sigma(n), &
             l_itin(ks, n) + ks%latom(n) + ks%sigma(n), omega_n(ks, n) * bohr_ang**2, w]
      end do
      idx = 0
      do i = no - nshow + 1, no
        do j = no + 1, no + nshow
          idx = idx + 1
          call optical(ks, i, j, pp, pm, eta)
          opt(:, idx, ik) = [real(i - no, dp), real(j - no, dp), (ks%e(j) - ks%e(i)) * hartree_ev, pp, pm]
        end do
      end do
      call stage('moments, Berry curvature, optics', ts)
      call progress('response k-point', ik, nk, par_wtime() - tk)
    end do
    call par_sum_r(tab, size(tab))
    call par_sum_r(opt, size(opt))
    if (.not. par_root()) return
    open(newunit=u2, file=trim(out_prefix)//'_response.dat', status='replace')
    open(newunit=u3, file=trim(out_prefix)//'_optical.dat', status='replace')
    write(u2, '(a,i0,a)') '# SKAL response; layers by z (1 = lowest); n relative to the highest occupied state (0)'
    write(u2, '(a)') '# k  n  E(eV)  L_itin  L_atom  Sigma  g=L+Sigma  Omega(A^2)  layer weights'
    write(u3, '(a)') '# k  v  c  E_c-E_v(eV)  |P+|^2  |P-|^2 (a.u.)  eta'
    do ik = 1, nk
      write(*, '(/,a,3f11.6)') '  k =', klist(:, ik)
      write(*, '(a)') '     n     E(eV)    L_itin    L_atom    Sigma        g    Omega(A^2)   layers'
      do i = nrow, 1, -1
        write(*, '(i6,f10.4,4f10.3,f12.3,3x,*(f5.2,1x))') nint(tab(1, i, ik)), tab(2:, i, ik)
        write(u2, '(i3,i5,f16.10,4f16.10,es20.11,*(1x,f9.6))') ik, nint(tab(1, i, ik)), tab(2:, i, ik)
      end do
      do idx = 1, nshow * nshow
        pp = opt(4, idx, ik); pm = opt(5, idx, ik)
        ws = pp + pm
        eta = 0.0_dp
        if (ws > 1.0e-14_dp) eta = (pp - pm) / ws
        write(u3, '(i3,2i5,f14.8,2es18.9,f12.8)') ik, nint(opt(1, idx, ik)), nint(opt(2, idx, ik)), opt(3, idx, ik), &
             pp, pm, eta
      end do
    end do
    close(u2); close(u3)
    write(*, '(/,a)') '  wrote '//trim(out_prefix)//'_response.dat and '//trim(out_prefix)//'_optical.dat'
    write(*, '(a)') '  exciton g-factor of a bright pair v -> c (same spin, sigma+ valley): g_X = 2 (g_c - g_v)'
  end subroutine task_response

  subroutine layer_weights(ks, n, layer, nlay, w)
    type(kstate_t), intent(in) :: ks
    integer, intent(in) :: n, layer(:), nlay
    real(dp), intent(out) :: w(nlay)
    complex(dp), allocatable :: Sc(:)
    integer :: a, s, o0, o1, sh
    allocate(Sc(ks%n))
    Sc = matmul(ks%S, ks%C(:, n))
    w = 0.0_dp
    do s = 0, m%nspin - 1
      sh = s * m%norb
      do a = 1, geo%nat
        o0 = sh + m%off(a); o1 = sh + m%off(a + 1) - 1
        w(layer(a)) = w(layer(a)) + real(dot_product(ks%C(o0:o1, n), Sc(o0:o1)))
      end do
    end do
  end subroutine layer_weights

  ! ================================================================== Berry curvature map + Chern number
  subroutine task_berrymap()
    type(kstate_t) :: ks
    real(dp), allocatable :: Z(:, :), C(:)
    real(dp) :: kc(3), kf(3), kmax, binv(3, 3), Kc0(3), dA, ch, chK, chKp, dk, dmK, dmKp, Krot(3, 3)
    integer :: ix, iy, ip, no, u2, i1, i2, nkg, r
    no = nocc_int()
    if (.not. geo%periodic) call fatal('berrymap needs a periodic structure')
    binv = transpose(geo%lat) / (2.0_dp * pi)                   ! k_frac = binv @ k_cart
    Kc0 = matmul(m%recip, kvalley)
    kmax = 1.15_dp * norm2(Kc0)
    allocate(Z(4, map_n * map_n))
    Z = 0
    ip = 0
    do iy = 1, map_n
      do ix = 1, map_n
        ip = ip + 1
        if (.not. par_mine(ip)) cycle
        kc = [-kmax + 2 * kmax * (ix - 1) / real(map_n - 1, dp), -kmax + 2 * kmax * (iy - 1) / real(map_n - 1, dp), 0.0_dp]
        kf = matmul(binv, kc)
        tk = par_wtime()
        call point(kf, Z(:, ip))
        call progress('map point', ip, map_n * map_n, par_wtime() - tk)
      end do
    end do
    call par_sum_r(Z, size(Z))
    ! Chern number on a full-BZ grid, split by distance to the three K and three K' images
    nkg = chern_n * chern_n
    allocate(C(3 * nkg))
    C = 0
    do r = 0, 2
      Krot(:, r + 1) = rotz(Kc0, r * 2.0_dp * pi / 3.0_dp)
    end do
    ip = 0
    do i1 = 0, chern_n - 1
      do i2 = 0, chern_n - 1
        ip = ip + 1
        if (.not. par_mine(ip)) cycle
        kf = [real(i1, dp) / chern_n, real(i2, dp) / chern_n, 0.0_dp]
        tk = par_wtime()
        call solve_k(m, kf, ks, .true.)
        call compute_velocity(m, ks)
        call progress('Chern-grid point', ip, nkg, par_wtime() - tk)
        dk = sum([(omega_n(ks, r), r = 1, no)]) * merge(1.0_dp, 2.0_dp, soc)
        kc = fold(matmul(m%recip, kf))
        dmK = minval([(norm2(kc - Krot(:, r)), r = 1, 3)])
        dmKp = minval([(norm2(kc + Krot(:, r)), r = 1, 3)])
        C(ip) = dk
        C(nkg + ip) = merge(dk, 0.0_dp, dmK < dmKp)
        C(2 * nkg + ip) = merge(dk, 0.0_dp, dmK >= dmKp)
      end do
    end do
    call par_sum_r(C, size(C))
    dA = norm2(cross3(m%recip(:, 1), m%recip(:, 2))) / nkg
    ch = sum(C(1:nkg)) * dA / (2 * pi)
    chK = sum(C(nkg + 1:2 * nkg)) * dA / (2 * pi)
    chKp = sum(C(2 * nkg + 1:)) * dA / (2 * pi)
    if (.not. par_root()) return
    open(newunit=u2, file=trim(out_prefix)//'_berry.dat', status='replace')
    write(u2, '(a,3f10.6,a,i0)') '# SKAL Berry curvature map; K = ', kvalley, ' ; n = ', map_n
    write(u2, '(a)') '# kx ky (1/A)  Omega_occ  Omega_v  Omega_c  Omega_spin  (A^2; occ summed over both spins)'
    ip = 0
    do iy = 1, map_n
      do ix = 1, map_n
        ip = ip + 1
        kc = [-kmax + 2 * kmax * (ix - 1) / real(map_n - 1, dp), -kmax + 2 * kmax * (iy - 1) / real(map_n - 1, dp), 0.0_dp]
        write(u2, '(2f13.8,4es18.9)') kc(1:2) / bohr_ang, Z(:, ip) * bohr_ang**2
      end do
      write(u2, *)
    end do
    close(u2)
    write(*, '(a,i0,a,i0,a,f9.5)') '  Chern number of the occupied bands (', chern_n, 'x', chern_n, ' grid): ', ch
    write(*, '(a,f9.5,a,f9.5)') '  half-BZ integrals (1/2pi) Omega_occ: near K ', chK, ', near -K ', chKp
    write(*, '(a)') '  wrote '//trim(out_prefix)//'_berry.dat'
  end subroutine task_berrymap

  subroutine point(kf, z)
    real(dp), intent(in) :: kf(3)
    real(dp), intent(out) :: z(4)
    type(kstate_t) :: ks
    integer :: no, r
    no = nocc_int()
    call solve_k(m, kf, ks, .true.)
    call resolve_degenerate(m, ks)
    call compute_velocity(m, ks)
    z(1) = sum([(omega_n(ks, r), r = 1, no)]) * merge(1.0_dp, 2.0_dp, soc)
    z(2) = omega_n(ks, no)
    z(3) = omega_n(ks, no + 1)
    z(4) = spin_berry(m, ks, no)
  end subroutine point

  function fold(kc) result(f)
    real(dp), intent(in) :: kc(3)
    real(dp) :: f(3), best, t(3)
    integer :: i, j
    best = huge(1.0_dp)
    f = kc
    do i = -1, 1
      do j = -1, 1
        t = kc - i * m%recip(:, 1) - j * m%recip(:, 2)
        if (norm2(t) < best) then
          best = norm2(t); f = t
        end if
      end do
    end do
  end function fold

  pure function rotz(v, t) result(w)
    real(dp), intent(in) :: v(3), t
    real(dp) :: w(3)
    w = [cos(t) * v(1) - sin(t) * v(2), sin(t) * v(1) + cos(t) * v(2), v(3)]
  end function rotz

  pure function cross3(a, b) result(c)
    real(dp), intent(in) :: a(3), b(3)
    real(dp) :: c(3)
    c = [a(2) * b(3) - a(3) * b(2), a(3) * b(1) - a(1) * b(3), a(1) * b(2) - a(2) * b(1)]
  end function cross3

  ! ================================================================== Sternheimer validation
  subroutine task_stern_check()
    type(kstate_t) :: ks
    integer :: no, w0, n, ik, i
    real(dp) :: L, Om, ts
    real(dp), allocatable :: res(:, :, :)
    if (nk < 1) call fatal('stern_check: give nk and klist')
    no = nocc_int()
    w0 = no - nwin / 2 + 1
    if (w0 < 1 .or. w0 + nwin - 1 > m%nstates) call fatal('window does not fit')
    allocate(res(5, 4, nk))
    res = 0
    do ik = 1, nk
      if (.not. par_mine(ik)) cycle
      tk = par_wtime(); ts = tk
      call solve_k(m, klist(:, ik), ks, .true.)
      call stage('diagonalisation', ts)
      call resolve_degenerate(m, ks)
      call compute_velocity(m, ks)
      call stage('degenerate sets + velocity', ts)
      do i = 1, 4
        n = no - 2 + i
        call stern_moments(m, ks, w0, nwin, n, L, Om)
        res(:, i, ik) = [real(n - no, dp), L, l_itin(ks, n), Om * bohr_ang**2, omega_n(ks, n) * bohr_ang**2]
      end do
      call stage('Sternheimer solves (4 states)', ts)
      call progress('stern_check k-point', ik, nk, par_wtime() - tk)
    end do
    call par_sum_r(res, size(res))
    if (.not. par_root()) return
    do ik = 1, nk
      write(*, '(a,3f10.5,a,i0,a,i0,a)') '  k =', klist(:, ik), '  (window ', nwin, ' of ', m%nstates, ' states)'
      write(*, '(a)') '     n   L_itin(Sternheimer)   L_itin(full)    Omega(St.)    Omega(full)  (A^2)'
      do i = 1, 4
        write(*, '(i6,2f18.10,2f15.8)') nint(res(1, i, ik)), res(2:, i, ik)
      end do
      write(*, '(a,es10.2,a,es10.2,a)') '  max deviation: L ', maxval(abs(res(2, :, ik) - res(3, :, ik))), &
           ', Omega ', maxval(abs(res(4, :, ik) - res(5, :, ik))), ' A^2'
    end do
  end subroutine task_stern_check


  ! =================================================================== SCC-DFTB tasks
  !> Converge the SCC charges first and put the resulting potential into the model, so that the
  !> band-structure tasks (bands, response, berrymap, stern_check) see the self-consistent Hamiltonian.
  subroutine prepare_scc_potential()
    type(dftb_opts_t) :: o
    type(dftb_res_t) :: r
    select case (trim(to_lower(task)))
    case ('bands', 'response', 'berrymap', 'stern_check')
    case default
      return
    end select
    if (spin_pol) call fatal('scc_first with spin_pol is not supported yet (the band tasks have no exchange field)')
    if (len_trim(potential_file) > 0) call fatal('give either scc_first or potential_file, not both')
    call dftb_options(o)
    o%forces = .false.
    if (par_root()) write(*, '(a)') '  scc_first: converging SCC charges before the band-structure task'
    call banner_dftb(o)
    call dftb_run(m, o, r)
    if (par_root()) then
      call dftb_print(m, o, r, output_unit)
      call write_scc_dat(o, r)
    end if
    call model_set_potential(m, r%vorb, per_orbital=.true.)
    m%nelec = m%nelec - charge
    m%nocc = merge(m%nelec, 0.5_dp * m%nelec, m%soc)
  end subroutine prepare_scc_potential

  !> ASCII logo when the output is a terminal (not when redirected to a file); SKAL_BANNER=0 turns it off,
  !> SKAL_BANNER=1 forces it (e.g. under mpirun, which usually pipes the output)
  subroutine print_banner()
    use, intrinsic :: iso_c_binding, only: c_int
    interface
      integer(c_int) function c_isatty(fd) bind(C, name='isatty')
        import :: c_int
        integer(c_int), value :: fd
      end function c_isatty
    end interface
    character(len=16) :: env
    integer :: i, st
    call get_environment_variable('SKAL_BANNER', env, status=st)
    if (trim(env) == '1' .or. (c_isatty(1_c_int) == 1 .and. trim(env) /= '0')) then
      write(*, *)
      do i = 1, size(banner_lines)
        write(*, '(2x,a)') trim(banner_lines(i))
      end do
      write(*, '(a)') ''
    else
      write(*, '(a)') 'SKAL — Slater–Koster Atomistic Library'
    end if
  end subroutine print_banner

  subroutine dftb_options(o)
    type(dftb_opts_t), intent(out) :: o
    o%scc = scc; o%shell_resolved = shell_resolved; o%spin = spin_pol
    o%charge = charge; o%kT = temperature * 3.166811563e-6_dp
    o%tol = scc_tol; o%mix = mix_param; o%maxiter = max_scc; o%hist = mix_hist; o%verbose = verbose
    o%W(:, :, 1:m%nsp) = spin_w(:, :, 1:m%nsp)
    o%kgrid = kgrid; o%kshift = kshift
    if (spin_pol) then
      if (geo%nat > maxat) call fatal('too many atoms for init_spin')
      allocate(o%init_mag(3, geo%nat))
      o%init_mag = init_spin(:, 1:geo%nat)
      if (all(spin_w(:, :, 1:m%nsp) == 0.0_dp)) call fatal('spin_pol needs spin constants spin_w(l,l'',species)')
    end if
  end subroutine dftb_options

  subroutine banner_dftb(o)
    type(dftb_opts_t), intent(in) :: o
    if (.not. par_root()) return
    write(*, '(a,l1,a,l1,a,l1,a,l1,a,f0.1,a,f0.3)') '  SCC ', o%scc, '   shell-resolved U ', o%shell_resolved, &
         '   spin ', o%spin, '   SOC ', m%soc, '   T (K) ', temperature, '   charge ', o%charge
    if (m%geo%periodic) write(*, '(a,3i4,a,3f6.3,a,i0,a)') '  k-point grid', o%kgrid, '   shift', o%kshift, &
         '   (', product(max(o%kgrid, 1)), ' k-points)'
  end subroutine banner_dftb

  subroutine task_scc()
    type(dftb_opts_t) :: o
    type(dftb_res_t) :: r
    call dftb_options(o)
    call banner_dftb(o)
    call dftb_run(m, o, r)
    if (.not. par_root()) return
    call dftb_print(m, o, r, output_unit)
    call write_scc_dat(o, r)
  end subroutine task_scc

  subroutine write_scc_dat(o, r)
    type(dftb_opts_t), intent(in) :: o
    type(dftb_res_t), intent(in) :: r
    integer :: u, a
    open(newunit=u, file=trim(out_prefix)//'_scc.dat', status='replace')
    write(u, '(a)') '# SKAL SCC-DFTB'
    write(u, '(a,f22.12)') '# total_energy(Ha) = ', r%e_total
    write(u, '(a,f22.12)') '# mermin_free_energy(Ha) = ', r%e_mermin
    write(u, '(a,f22.12)') '# h0_energy(Ha) = ', r%e_h0
    write(u, '(a,f22.12)') '# scc_energy(Ha) = ', r%e_scc
    write(u, '(a,f22.12)') '# spin_energy(Ha) = ', r%e_spin
    write(u, '(a,f22.12)') '# repulsive(Ha) = ', r%e_rep
    write(u, '(a,f22.12)') '# fermi_level(Ha) = ', r%ef
    write(u, '(a,l1)') '# scc_converged = ', r%converged .or. .not. (o%scc .or. o%spin)
    write(u, '(a)') '# atom  sym  charge(e)  net_charge  mx my mz  Fx Fy Fz (Ha/bohr)'
    do a = 1, geo%nat
      write(u, '(i6,1x,a4,2f14.8,3f12.6,3es20.10)') a, m%geo%sym(a), r%q(a), -r%dq(a), r%mag(:, a), r%f(:, a)
    end do
    close(u)
    write(*, '(a)') '  wrote '//trim(out_prefix)//'_scc.dat'
  end subroutine write_scc_dat

  subroutine task_opt()
    type(dftb_opts_t) :: o
    type(dftb_res_t) :: r
    logical :: fixed(geo%nat)
    integer :: i
    call dftb_options(o)
    call banner_dftb(o)
    fixed = .false.
    do i = 1, maxat
      if (fixed_atoms(i) > 0 .and. fixed_atoms(i) <= geo%nat) fixed(fixed_atoms(i)) = .true.
    end do
    if (par_root()) write(*, '(a,a,a,es9.2,a,f0.3,a)') '  optimiser ', trim(opt_method), ', max |F| < ', opt_fmax, &
         ' Ha/bohr, max step ', opt_maxstep, ' bohr'
    call dftb_relax(m, o, r, trim(to_lower(opt_method)), opt_fmax, opt_steps, opt_maxstep, &
                    trim(out_prefix)//'_opt.xyz', fixed)
    if (.not. par_root()) return
    call dftb_print(m, o, r, output_unit)
    call write_gen(trim(out_prefix)//'_opt.gen')
    call write_scc_dat(o, r)
    call bond_table()
    write(*, '(a)') '  wrote '//trim(out_prefix)//'_opt.gen and '//trim(out_prefix)//'_opt.xyz (trajectory)'
  end subroutine task_opt

  subroutine task_md()
    type(dftb_opts_t) :: o
    type(dftb_res_t) :: r
    type(md_t) :: p
    integer :: a, sp, u, i, ios
    real(dp) :: w
    call dftb_options(o)
    call banner_dftb(o)
    p%steps = md_steps; p%nprint = md_print; p%seed = md_seed; p%nchain = md_chain
    p%dt = md_dt; p%temp = md_temp; p%tau = md_tau; p%thermostat = md_thermostat
    p%prefix = out_prefix
    allocate(p%mass(geo%nat), p%fixed(geo%nat))
    p%fixed = .false.
    do i = 1, maxat
      if (fixed_atoms(i) > 0 .and. fixed_atoms(i) <= geo%nat) p%fixed(fixed_atoms(i)) = .true.
    end do
    do a = 1, geo%nat
      sp = m%spec(a)
      w = md_mass(sp)
      if (w <= 0) w = m%tab(sp, sp)%mass
      if (w <= 0) w = element_mass(m%spname(sp))
      if (w <= 0) call fatal('no mass for '//trim(m%spname(sp))//'; give md_mass')
      p%mass(a) = w
    end do
    if (par_root()) then
      write(*, '(a)', advance='no') '  masses (amu):'
      do sp = 1, m%nsp
        a = findloc(m%spec, sp, dim=1)
        if (a > 0) write(*, '(1x,a,1x,f0.4)', advance='no') trim(m%spname(sp)), p%mass(a)
      end do
      write(*, *)
    end if
    if (len_trim(md_velocities) > 0) then
      allocate(p%v0(3, geo%nat))
      open(newunit=u, file=md_velocities, status='old', action='read', iostat=ios)
      if (ios /= 0) call fatal('cannot open md_velocities '//trim(md_velocities))
      do a = 1, geo%nat
        read(u, *, iostat=ios) p%v0(:, a)
        if (ios /= 0) call fatal('md_velocities: need one line "vx vy vz" (A/fs) per atom')
      end do
      close(u)
      p%v0 = p%v0 / bohr_ang / 41.341373335182_dp
      p%init_vel = .false.
    end if
    call dftb_md(m, o, r, p)
    if (.not. par_root()) return
    call write_gen(trim(out_prefix)//'_md_final.gen')
    open(newunit=u, file=trim(out_prefix)//'_md_vel.dat', status='replace')
    do a = 1, geo%nat
      write(u, '(3es22.12)') p%v0(:, a) * bohr_ang * 41.341373335182_dp
    end do
    close(u)
    write(*, '(a)') '  wrote '//trim(out_prefix)//'_md_final.gen and '//trim(out_prefix)// &
         '_md_vel.dat (restart: geometry = ..._md_final.gen, md_velocities = ..._md_vel.dat)'
  end subroutine task_md

  subroutine task_force_check()
    type(dftb_opts_t) :: o
    type(dftb_res_t) :: r, rp, rm
    real(dp), allocatable :: x0(:, :), x(:, :)
    real(dp) :: h, fd, err
    integer :: a, c
    call dftb_options(o)
    if (par_size() > 1) call fatal('force_check runs on one rank; start without mpirun')
    o%tol = min(o%tol, 1.0e-10_dp)
    call banner_dftb(o)
    call dftb_run(m, o, r)
    x0 = m%geo%xyz
    h = 1.0e-4_dp
    err = 0
    write(*, '(a)') '  atom  c      analytic F          finite-difference F      difference   (Ha/bohr)'
    do a = 1, geo%nat
      do c = 1, 3
        x = x0; x(c, a) = x(c, a) + h
        call model_move(m, x); call dftb_run(m, o, rp)
        x = x0; x(c, a) = x(c, a) - h
        call model_move(m, x); call dftb_run(m, o, rm)
        if (o%kT > 0) then
          fd = -(rp%e_mermin - rm%e_mermin) / (2 * h)
        else
          fd = -(rp%e_total - rm%e_total) / (2 * h)
        end if
        write(*, '(i6,2x,a1,2es22.12,es14.3)') a, 'xyz'(c:c), r%f(c, a), fd, r%f(c, a) - fd
        err = max(err, abs(r%f(c, a) - fd))
      end do
    end do
    call model_move(m, x0)
    write(*, '(a,es10.3,a)') '  max |analytic - finite difference| = ', err, ' Ha/bohr'
  end subroutine task_force_check

  subroutine write_gen(fn)
    character(len=*), intent(in) :: fn
    character(len=8) :: sp(maxsp)
    integer :: u, a, i, n, idx
    n = 0
    do a = 1, geo%nat
      if (.not. any(sp(1:n) == m%geo%sym(a))) then
        n = n + 1; sp(n) = m%geo%sym(a)
      end if
    end do
    open(newunit=u, file=fn, status='replace')
    write(u, '(i0,a)') geo%nat, merge(' S', ' C', m%geo%periodic)
    write(u, '(*(a,1x))') (trim(sp(i)), i = 1, n)
    do a = 1, geo%nat
      idx = findloc(sp(1:n), m%geo%sym(a), dim=1)
      write(u, '(i6,i4,3f18.10)') a, idx, m%geo%xyz(:, a) * bohr_ang
    end do
    if (m%geo%periodic) then
      write(u, '(3f18.10)') 0.0_dp, 0.0_dp, 0.0_dp
      do i = 1, 3
        write(u, '(3f18.10)') m%geo%lat(:, i) * bohr_ang
      end do
    end if
    close(u)
  end subroutine write_gen

  subroutine bond_table()
    integer :: a, b, n1, n2, n3, nn
    real(dp) :: d
    write(*, '(a)') '  interatomic distances below 3.2 A' // trim(merge(' (nearest image)', '                ', m%geo%periodic)) // ':'
    nn = merge(1, 0, m%geo%periodic)
    do a = 1, geo%nat
      do b = a + 1, geo%nat
        d = huge(1.0_dp)
        do n1 = -nn, nn
          do n2 = -nn, nn
            do n3 = -nn, nn
              d = min(d, norm2(m%geo%xyz(:, b) + n1 * m%geo%lat(:, 1) + n2 * m%geo%lat(:, 2) &
                   + n3 * m%geo%lat(:, 3) - m%geo%xyz(:, a)) * bohr_ang)
            end do
          end do
        end do
        if (d < 3.2_dp) write(*, '(4x,a,i0,a,a,i0,f12.5)') trim(m%geo%sym(a)), a, ' - ', trim(m%geo%sym(b)) // '', b, d
      end do
    end do
  end subroutine bond_table

end program skal
