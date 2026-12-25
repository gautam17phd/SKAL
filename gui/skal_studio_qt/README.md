# SKAL Studio (desktop)

A Qt desktop interface for SKAL: build or open structures, write the input, run SKAL
(serial or MPI) with a live log and progress bar, and view the results.

## Install and launch (macOS, Linux, Windows)

    pip install PySide6 PyOpenGL matplotlib numpy   # PyQt6 also works instead of PySide6
    cd skal/gui
    python -m skal_studio_qt                   # optionally: python -m skal_studio_qt ~/skal_projects

The interface is terminal-like (fixed-width font, the ASCII horn and SKÅL at the top of the left panel, tabs `1 structure` …
`4 results`, Alt+1…4 to switch); plots sit on light journal-style pages (serif fonts, ticks inside),
ready for a paper. An ASCII splash screen shows while the app loads; click it to close it,
or start with `--no-splash` / `SKAL_NO_SPLASH=1`.

## Workflow

1. **Project**: choose a project folder. Each job is a subfolder holding `skal.in`,
   `geometry.gen`, the outputs, `skal.log` and `studio.json` (the interface state).
2. **Structure**: shown as Gaussian splats (see below). Open a `.gen` file, or build a TMD monolayer or a commensurate twisted
   heterobilayer (cell search by atom count and strain; R/H type; the 60° partner). The info panel
   gives layers, orbital count, memory per k-point and where the K valleys of each layer fold.
3. **Input**: task, SK-file folder, spin-orbit constants (mHa, Ha or eV; Mo, W, S, Se are pre-filled),
   k-path / k-points (one preset takes the folded valleys from the structure), live `skal.in` preview.
4. **Run**: path to the `skal` executable, optional `mpirun -np N`. Results load when the job ends.
5. **SCC-DFTB** (tasks `scc`, `opt`, `force_check`, `md`; molecules and periodic cells): charge, electronic
   temperature, shell-resolved U, k-point grid and shift for periodic cells, spin polarisation with spin constants (`element l l' W` per line) and initial moments, optimiser settings.
   Results: energies, charges, moments and forces table; optimisation history (energy and max force per
   step) with a button to load the optimised geometry into the Structure tab. For bands, response,
   berrymap and stern_check, "converge SCC charges first" runs SCC with the settings of the SCC page and
   then the task on the self-consistent Hamiltonian. MD: thermostat, temperature, time step, steps; the
   Dynamics tab plots E_pot, T and the conserved-energy drift, and loads the final MD geometry.
6. **Results**: bands coloured by spin, band-edge table (select a valence and a conduction row
   to get g_X = 2(g_c − g_v) split into atomic, itinerant and spin parts), optical transitions with
   circular polarisation η, Berry-curvature maps. Every plot has a toolbar with save-as-PNG/PDF/SVG.

Settings (executable, launcher, SK folder, project) are remembered between sessions.

## A double-clickable macOS app

    pip install pyinstaller
    cd skal/gui
    pyinstaller --windowed --name "SKAL Studio" --collect-submodules skal_studio_qt \
        --add-data skal_studio_qt/splash.txt:skal_studio_qt \
        -p . skal_studio_qt/__main__.py
    # result: dist/SKAL Studio.app

## Gaussian-splat structure view

Each atom is a 3D Gaussian and each bond a chain of elongated Gaussians. They are projected with the EWA
Jacobian (as in 3D Gaussian splatting), sorted by depth and alpha-blended on the GPU (OpenGL 4.1 core with
PyOpenGL). Without PyOpenGL the same picture is rendered on the CPU with numpy (slower; low resolution while
dragging).

- left-drag rotate · right-drag or shift-drag pan · wheel zoom · double-click reset
- click an atom: element, position, layer
- colour by element or by layer, periodic repeat a × b, bonds on/off, atom size, soft ↔ sharp edges,
  opacity (see through to the other layer), orthographic top view for moiré patterns, dark background
- Save image: the current view as PNG

The older matplotlib views are still in the View menu (top, side, 3D scatter).

## 3D view styles

`display ▾` → Style: **solid** (default; lit opaque atoms and capsule bonds with proper overlaps, like
ball-and-stick) or **soft** (the Gaussian splats themselves: fuzzy and translucent; the soft ↔ sharp slider
only applies here).

## Electron density from a Gaussian basis (initial geometry)

`display ▾` → Style **density (basis)** shows the starting (promolecule) density of the structure, built
from a Gaussian basis set of your choice, so you can see how the basis changes the picture before a run:

* **Basis**: STO-1G … STO-6G are built in (Slater orbitals with exponents from Slater's rules, fitted by n
  Gaussians; no download needed, every element). `load BSE file…` reads a basis saved from
  [basissetexchange.org](https://www.basissetexchange.org) in **JSON** format; `download from BSE…` fetches
  one by name for the elements in the structure (e.g. `ANO-RCC-MB`, which covers Th/U/Pu, `cc-pVDZ`,
  `def2-SVP`) and caches it in `~/.skal/basis`. Elements a basis lacks are shown with STO-3G (status line).
* How the orbitals are taken from a basis file: for general contractions (ANO-RCC, cc-pVXZ) the contraction
  that matches each occupied shell *is* the orbital; otherwise the Slater orbital is projected onto the
  basis functions of that angular momentum, so a small basis shows its limits.
* **valence / all electrons**; **Density** sets how opaque a given amount of density looks;
  **Heat colours** colours each Gaussian by its peak density instead of by element.
* Each atom's spherical density 4πr²ρ is refitted onto positive Gaussians (non-negative least squares); those
  are the splats. Positive Gaussians centred on the nucleus cannot make a hollow shell, so the splats are a
  soft picture — **isosurface…** ray-casts the *exact* density of the basis (outer translucent / inner opaque
  levels in e/bohr³, current view) and **compare bases…** plots 4πr²ρ(r) of every species for STO-1G/2G/3G/6G
  and all loaded bases.
* For viewing only: the calculation itself always uses the Slater–Koster files.

## Themes

Two main themes, **sunset** (dark, default) and **daylight** (light): the ASCII horn and the SKÅL logo
are drawn in an orange → yellow → lime gradient, the rest of the interface uses plain colours with one
accent (orange; burnt orange in daylight). Switch with the `[ ☀ light ]` / `[ ☾ dark ]` button under the
logo, view → switch dark / light, or Ctrl+Shift+L. view → theme → other has the older single-colour themes
(gold, glass, phosphor, amber). Plots stay on light journal pages in every theme.

## Building structures (1 structure)

One compact row above the 3D view: `file ▾` (open .gen/.xyz, monolayer, twisted bilayer, new, save as),
`select` / `+ add` tools, the element list, `edit ▾` (delete, set element, insert fragment, select all,
cell, supercell), undo ↶ / redo ↷, the view selector, `display ▾` (colours, bonds, repeats, atom size,
opacity; hidden until needed) and `view ▾` (reset, top, side views, orthographic, save image).

Pick an element, choose `+ add` and click an atom: a new atom is bonded to it at the sum of covalent radii
(bent ~109.5° from a single neighbour, away from several) and stays selected, so further clicks grow a
chain; click empty space for a free atom. Fragments: H₂, H₂O, NH₃, CH₄, CO₂, benzene, pyramidal UCl₃,
uranyl. With `select`, click atoms (shift/cmd-click adds); the right panel edits the coordinates of one
atom, moves or rotates the selection, measures distances (2 atoms), angles (3) and dihedrals (4), and
sets a distance (moving the second atom and everything bonded to it). Keys in the 3D view: A add,
S select, Del delete, Esc clear, Ctrl+A all, Ctrl+Z / Ctrl+Shift+Z (hover the view for the list).

## Trajectories (4 results → trajectory)

MD (`<prefix>_md.xyz`) and optimisation (`<prefix>_opt.xyz`) runs open here, or any (extended) .xyz:
play/pause, step, slider, fps and stride, loop, wrap into the cell. The plots sit below a draggable
bar (drag it to resize them, or `[ hide plots ]` / `[ show plots ]`). The energy, temperature and
conserved-energy drift (optimisations: energy and max |F|) are plotted underneath with a cursor at the
current frame; click or drag on a curve to jump there. Analysis: g(r) for any species pair (minimum
image), mean-squared displacement with a self-diffusion estimate, a distance between two atoms against
time, and "use this frame" / "save this frame".
