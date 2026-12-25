# SKAL — Slater–Koster Atomistic Library

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/logo/skal_horn_polished_darkbg.png">
    <img src="docs/logo/skal_horn_polished.png" alt="SKÅL: Slater–Koster Atomistic Library" width="600">
  </picture>
</p>

SKAL is a Fortran 2008 + MPI code for density-functional tight binding (DFTB) with spin–orbit
coupling, built for orbital and Berry-phase response of large systems: band structures, orbital
magnetic moments (itinerant + atomic), band and exciton g-factors, Berry curvature, spin Berry
curvature, valley Chern numbers and circular-polarization-resolved optical matrix elements.

Version 0.1.0. The physics and numerics are validated against an independent Python implementation
(see Validation below).

## What it does

| Task | Output |
|---|---|
| `bands` | band structure along a k-path, `<sigma_z>` per state with SOC, T = 0 Fermi level / gap on a grid |
| `response` | at chosen k-points: E, L_itin, L_atom, Sigma, g = L + Sigma, Berry curvature and layer weights of the band-edge states; P+, P-, eta for every valence → conduction pair shown |
| `berrymap` | Berry curvature over a kx–ky window (all occupied, top valence, lowest conduction, spin Berry curvature); Chern number and valley integrals on a full-BZ grid |
| `stern_check` | window + Sternheimer evaluation of L_itin and Omega against the full sum over states |
| `scc` | molecules and periodic cells: SCC-DFTB total / Mermin energy and its parts, Mulliken charges, spin moments, analytic forces |
| `opt` | geometry optimisation of atom positions (BFGS with trust radius, or FIRE; periodic cells at fixed lattice), trajectory and final geometry |
| `force_check` | analytic forces against central finite differences of the energy (molecules and periodic) |
| `md` | Born–Oppenheimer molecular dynamics on the SCC-DFTB surface: NVE, Nosé–Hoover chain, Langevin or Berendsen; molecules and periodic cells (MPI over k) |

Physics:
* Slater–Koster H0, S from standard SKF files (plain and extended `@` format, s–f shells), DFTB+ orbital
  order and interpolation conventions; two-centre blocks by real Wigner rotation (any l).
* On-site SOC, `xi_l L.S` with `S = sigma/2` (same xi as DFTB+ `SpinOrbit`), spinor basis.
* Analytic k-derivatives in the atom gauge, `dH/dk = sum i d e^{ik.d} H(d)`; velocity
  `v = c+ [dH - (e_n+e_m)/2 dS] c` for the non-orthogonal basis.
* Orbital angular momentum: itinerant part from the sum over all states (Wozniak et al., PRB 101,
  235408) + intra-atomic part `c+ Lz c`; spin `<sigma_z>` with the overlap; g = L + Sigma.
* Degenerate states (e.g. K and K' folded onto one supercell k) are resolved into valley components
  by diagonalising Sigma (SOC) or L_atom inside each degenerate set.
* SCC shifts from converged charges: `H += 1/2 S (V_mu + V_nu)` — computed in the same run with `scc_first = .true.`,
  or read per atom from `potential_file`.
* SCC-DFTB (`scc`, `opt`, `force_check`, molecules and periodic cells): DFTB2 self-consistent charges (γ function from the SK Hubbard U,
  optional shell resolution), Pulay/Anderson mixing, Fermi smearing with the Mermin free energy,
  non-collinear spin polarisation in the spinor basis (shell-resolved spin constants W; works with or
  without SOC), repulsive energy from the SK spline (or polynomial), analytic forces
  (H0/S derivatives by central differences of the SK evaluation, as in DFTB+). Conventions follow DFTB+
  (e.g. without shell resolution the s-shell U is used for the whole atom).
* Periodic cells: Ewald sum for the 1/R part of γ (neutralising background for charged cells) plus the
  lattice sum of the short-range part; Monkhorst–Pack grid `kgrid`/`kshift` (as DFTB+ `SupercellFolding`),
  one Fermi level over all k-points, MPI over k-points; forces from the real-space (phase-weighted)
  density and energy-weighted density matrices of every pair block and its images. Stress and lattice
  optimisation are not implemented yet.

## Build

Requirements: a Fortran 2008 compiler (gfortran ≥ 9, ifx/ifort), LAPACK/BLAS, optionally MPI
(OpenMPI, MPICH, Intel MPI), CMake ≥ 3.16 or make.

```bash
# CMake, MPI build (default)
cmake -S . -B build -DSKAL_MPI=ON && cmake --build build -j
# serial
cmake -S . -B build-serial -DSKAL_MPI=OFF && cmake --build build-serial -j
# or plain make
make                         # serial, -llapack -lblas
make MPI=1                   # mpif90
make LAPACK="-lopenblas"     # OpenBLAS
```

macOS (Homebrew): `brew install gcc open-mpi cmake`; CMake finds Apple Accelerate for LAPACK
(with make: `make MPI=1 LAPACK="-framework Accelerate"`).

Run:
```bash
skal input.in                  # serial
mpirun -np 8 skal input.in     # k-points and map points distributed over ranks
```

## Input

One Fortran namelist `&skal_input` (see `examples/`). Units: geometry in angstrom (DFTB+ gen format,
types C, S, F), SOC constants in hartree, k-points in units of the reciprocal lattice vectors.

| Variable | Default | Meaning |
|---|---|---|
| `task` | `'bands'` | `bands`, `response`, `berrymap`, `stern_check` |
| `geometry` | `'geo.gen'` | DFTB+ gen file |
| `skf_prefix`, `skf_separator`, `skf_suffix` | `'./'`, `'-'`, `'.skf'` | SK file names: prefix + A + separator + B + suffix |
| `species`, `lmax` | | element names as in the gen file; max. angular momentum `'s'`…`'f'` |
| `soc`, `soc_xi(0:3, i)` | `.false.`, 0 | SOC on/off; xi for s, p, d, f of species i (hartree) |
| `potential_file` | `''` | optional SCC potentials V_A (hartree), one per atom |
| `npath`, `kpath(3,:)`, `labels`, `npts` | | band path corners, labels, points per segment |
| `grid(3)` | 12 12 1 | grid for the Fermi level (`bands`) |
| `nk`, `klist(3,:)`, `nshow` | | k-points and number of states per side of the gap (`response`, `stern_check`) |
| `layer_gap` | 2.5 | z gap (Å) separating layers for layer weights |
| `kvalley`, `map_n`, `chern_n` | (1/3,−1/3,0), 61, 48 | K point defining the map window; map and Chern grids |
| `nwin` | 16 | window size for `stern_check` |
| `out_prefix` | `'skal'` | prefix of output files |
| `scc`, `shell_resolved` | `.true.`, `.false.` | self-consistent charges; shell-resolved Hubbard U |
| `kgrid(3)`, `kshift(3)` | 1 1 1, 0 0 0 | SCC k-point grid for periodic cells, k = (j + kshift)/kgrid; e.g. `kgrid = 6, 6, 1` |
| `scc_first` | `.false.` | `bands`, `response`, `berrymap`, `stern_check`: converge SCC charges first (with `kgrid`, `charge`, …) and run the task on that Hamiltonian; writes `<prefix>_scc.dat` (not with `spin_pol` yet) |
| `charge`, `temperature` | 0, 0 | total charge (e); electronic temperature (K) for Fermi smearing |
| `scc_tol`, `max_scc`, `mix_param`, `mix_hist` | 1e-7, 500, 0.25, 40 | SCC convergence (max change of shell charges/moments), mixer |
| `spin_pol`, `spin_w(l,l',i)` | `.false.`, 0 | spin polarisation; spin constants W (hartree) between shells l, l' of species i |
| `init_spin(3, atom)` | 0 | initial moment of an atom (electrons; x y z) |
| `opt_method`, `opt_fmax`, `opt_steps`, `opt_maxstep` | `'bfgs'`, 1e-4, 200, 0.2 | optimiser, largest force component (Ha/bohr), steps, max displacement per step (bohr) |
| `fixed_atoms(:)` | | atoms kept fixed during `opt` and `md` |
| `md_steps`, `md_dt` | 1000, 0.5 | number of MD steps; time step (fs) |
| `md_thermostat` | `'none'` | `none` (NVE), `nose-hoover` (chain of `md_chain` = 3), `langevin` (BAOAB), `berendsen` |
| `md_temp`, `md_tau` | 300, 100 | initial (Maxwell–Boltzmann) and bath temperature (K); thermostat time constant (fs; Langevin friction 1/tau) |
| `md_print`, `md_seed` | 1, 0 | write a trajectory frame every n steps; random seed (0: random) |
| `md_mass(i)` | | mass (amu) of species i; default: SK file, else standard atomic weight |
| `md_velocities` | `''` | restart velocities (Å/fs, one line per atom), e.g. `<prefix>_md_vel.dat` |
| `verbose` | 0 | 0 quiet; 1 setup summary (SK tables, cutoff, memory estimate) and progress per k-point from every rank; 2 also the time of each step (diagonalisation, velocity matrix, …) |

Valley convention: in a 60° hexagonal cell (as in `examples/mos2.gen`), K = (1/3, −1/3, 0) and
K' = (−1/3, 1/3, 0). The σ+ valley is the one where eta = +1 for the bright transition; the exciton
g-factor of a bright pair v → c (same spin) there is `g_X = 2 (g_c − g_v)`.

## Banner

When its output goes to a terminal, `skal` starts with an ASCII rendering of the SKÅL horn logo (redirected
output gets a one-line title). `SKAL_BANNER=0` turns it off, `SKAL_BANNER=1` forces it (e.g. under `mpirun`,
which pipes the output). SKAL Studio shows the same art, at higher resolution, as its splash screen.
Both are generated from `docs/logo/skal_horn_natural.png` by `tools/make_ascii_logo.py`.

## Output files

* `<prefix>_bands.dat`: header with E_F and tick positions; columns k-distance (1/Å), all eigenvalues
  (eV), then `<sigma_z>` of all states (SOC).
* `<prefix>_response.dat`: `k n E L_itin L_atom Sigma g Omega(Å²) layer-weights`, n relative to the
  highest occupied state (n = 0).
* `<prefix>_optical.dat`: `k v c E_c−E_v |P+|² |P−|² eta` (atomic units for |P|²).
* `<prefix>_berry.dat`: `kx ky Omega_occ Omega_v Omega_c Omega_spin` (1/Å, Å²), gnuplot block format.
* `<prefix>_scc.dat` (`scc`, `opt`, `scc_first`): energies (Ha) in the header; per atom: charge, net charge, moment,
  force (Ha/bohr).
* `<prefix>_md.dat` (`md`): step, time (fs), E_pot, E_kin (Ha), T (K), conserved energy (Ha; includes the
  thermostat), its drift per atom, SCC iterations. `<prefix>_md.xyz`: extended xyz (positions Å, unwrapped;
  velocities Å/fs; lattice for periodic cells). `<prefix>_md_final.gen`, `<prefix>_md_vel.dat`: restart.
* `<prefix>_opt.gen`, `<prefix>_opt.xyz` (`opt`): final geometry (with lattice for periodic cells); trajectory with energy and max force per frame.

## Validation (`tests/run_tests.sh`)

Reference values come from an independent Python implementation; test parameters are synthetic
Slater-type SK files (not a production set).

| Quantity | Max deviation |
|---|---|
| band energies (SOC) | 8e-10 eV |
| L_itin, L_atom, Sigma, g | ≤ 4e-10 |
| Berry curvature | 4e-9 Å² |
| Chern number, valley integrals | 4e-6 (printed precision) |
| Sternheimer vs full sum | 1e-8 (1e-15 at folded K/K') |
| f orbitals, extended SKF, SOC | 1e-8 eV |
| MPI (1, 3, 4 ranks) | bit-identical maps |

Molecule tasks against DFTB+ (same SK files, same geometry in bohr; mio, pbc and matsci sets). The
remaining differences come from the SK-derivative finite differences (forces) and, with SOC and
smearing, from DFTB+'s Fermi-level tolerance:

| Case | ΔE (Ha) | max ΔF (Ha/bohr) | max Δq (e) |
|---|---|---|---|
| H2O, SCC | < 1e-10 | 1e-9 | < 1e-8 |
| H2O, shell-resolved U | < 1e-10 | 1e-9 | < 1e-8 |
| OH⁻, T = 1000 K | < 1e-10 | 5e-10 | < 1e-8 |
| H2O⁺, spin polarised | < 1e-10 | 1e-9 | < 1e-8 |
| Fe3, spin (d shells), T = 300 K | 7e-10 | 6e-9 | 4e-8 |
| Fe3, SOC (two-component), T = 1000 K | 3e-8 | 2e-8 | 3e-8 |
| TiO2 (Ti d shells), SCC | < 1e-10 | 2e-9 | < 1e-8 |
| H2O optimisation (BFGS vs DFTB+ LBFGS) | final energies identical to 1e-10 | | |

Periodic cells against DFTB+ (`SupercellFolding` grids; distorted cells so that forces are non-zero):

| Case | ΔE (Ha) | max ΔF (Ha/bohr) | max Δq (e) |
|---|---|---|---|
| h-BN monolayer, 6×6×1 (matsci) | 4e-10 | 1e-9 | 1e-8 |
| h-BN, charge +0.2, T = 500 K (neutralising background) | 8e-10 | 1e-9 | 1e-8 |
| Si diamond, 4×4×4 shifted (pbc) | 1e-10 | 1e-11 | < 1e-8 |
| graphene, 9×9×1, T = 1000 K (mio) | 2e-8 | 6e-9 | < 1e-8 |
| rutile TiO2, 3×3×4, shell-resolved U (matsci) | 7e-9 | 2e-9 | 6e-8 |
| bcc Fe, spin polarised, 4×4×4, T = 1000 K (pbc) | 2e-9 | 3e-9 | < 1e-8 |
| bcc Fe, SOC, 3×3×3, T = 1000 K (pbc) | 9e-9 | 1e-9 | < 1e-8 |
| rutile TiO2 optimisation (fixed lattice) vs DFTB+ | final energies agree to 2e-8 | | |
| band energies at Γ and K with `scc_first` (charged h-BN) | < 1e-7 eV | | |

Molecular dynamics against DFTB+ `VelocityVerlet` (same initial velocities): H2O, 100 steps of 0.25 fs, positions
agree to 3e-8 Å and the conserved energy to 1e-10 Ha; h-BN (periodic, 4×4×1, T_el = 500 K), 60 steps of 0.5 fs,
positions to 8e-9 Å. The NVE energy error falls by 4× when the time step is halved (velocity Verlet, dt²).

Spin polarisation and SOC together could not be compared: in our DFTB+ build (current development
version) those runs did not converge (the SCC error stalls, then turns NaN), while SKAL converges them.
That combination is covered by the force/finite-difference test below and by the separate spin and SOC
comparisons above. `tools/compare_dftbplus.py` reruns the comparison (needs DFTB+ and the SK sets).

The regression tests also check analytic forces against finite differences (≤ 1e-8 Ha/bohr, with
charge, smearing, SOC and non-collinear spin; molecule and periodic cell), that a periodic SCC run gives
the same energy serial and under the MPI launcher, that an optimisation converges, that the MD energy error scales as dt², that the Nosé–Hoover conserved
quantity is conserved (periodic + SOC) and that MD trajectories are identical serial and under MPI.

```bash
tests/run_tests.sh build/skal                 # serial
tests/run_tests.sh build/skal mpirun -np 4    # MPI
```

## Status and roadmap

Dense LAPACK diagonalisation per k-point; MPI parallelises over k-points (band tasks and SCC) and map points.
That covers cells up to a few thousand states per k (e.g. the 225-atom twisted bilayer example).

Planned:
* **v0.2 — large cells**: sparse H(k), S(k); shift-invert eigensolver for the band-edge window
  (PARPACK / ARPACK-NG) and sparse LU (MUMPS) or preconditioned iterative solves for the Sternheimer
  complement (`src/skal_sternheimer.f90` already implements the formulas with a dense reference
  backend); MPI over target states.
* Stress tensor and lattice optimisation for periodic SCC (energies, charges and forces are done).
* Spin-polarised SCC potential for the band-structure tasks (`scc_first` with `spin_pol`).
* Real-time electron dynamics; MD with lattice dynamics (barostat, needs the stress tensor).
* DFTB3 (Hubbard derivatives) and onsite corrections.

## Layout

```
src/skal_kinds.f90        kinds, constants
src/skal_parallel.F90     MPI layer (serial stub without -DSKAL_MPI)
src/skal_harmonics.f90    real harmonics, Wigner matrices, L matrices
src/skal_skf.f90          SKF reader, interpolation
src/skal_geometry.f90     gen files, lattice
src/skal_model.f90        neighbour list, SK blocks, SOC, SCC hook, H(k), S(k), dH/dk
src/skal_dftb.f90         SCC-DFTB (molecules, periodic: Ewald, k-points): charges, spin, smearing, energy, forces, optimiser
src/skal_md.f90           molecular dynamics: velocity Verlet, Nosé–Hoover chain, Langevin (BAOAB), Berendsen
src/skal_banner.f90       ASCII logo (generated by tools/make_ascii_logo.py)
src/skal_response.f90     eigenstates, velocity, L, Sigma, Omega, spin Berry curvature, optics
src/skal_sternheimer.f90  window + Sternheimer complement (dense reference backend)
app/skal_main.f90         driver and tasks
examples/                  MoS2 and twisted MoS2/MoSe2 (qn13 + SOC), also with periodic SCC (mos2_scc.in, mos2_bands_scc.in,
                           hetero_scc_response.in); UCl3 optimisation (SCC + spin + SOC)
tests/                     regression tests
```

## Plotting

`tools/plot_bands.py` plots `<prefix>_bands.dat` with matplotlib (spin-coloured with SOC):
```bash
python skal/tools/plot_bands.py mos2_bands.dat --ewin -3 3     # -> mos2_bands.png
```

## GUI: SKAL Studio

`gui/skal_studio.html` is a self-contained browser tool (open it in any browser, no server):
an input builder that writes the `&skal_input` namelist (species, SOC constants in mHa/Ha/eV,
k-path presets for hexagonal cells, task options) and a results viewer for `*_bands.dat`
(spin-coloured bands), `*_response.dat` (band-edge table and an exciton g-factor calculator split
into atomic, itinerant and spin parts), `*_optical.dat` and `*_berry.dat` (Berry curvature maps).
Files are read locally and not uploaded. It opens with example output from the synthetic test
parameters.
