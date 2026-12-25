#!/usr/bin/env bash
# SKAL regression tests against reference values computed by an independent Python implementation.
#   tests/run_tests.sh [path/to/skal] [mpirun -np 2]
# Uses synthetic Slater-type SK files (tests/data), not a production parameter set.
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
EXE="${1:-$HERE/../bin/skal}"
shift || true
# the tests run in a temporary directory, so make the executable path absolute
case "$EXE" in /*) ;; *) EXE="$(cd "$(dirname "$EXE")" && pwd)/$(basename "$EXE")" ;; esac
[ -x "$EXE" ] || { echo "SKAL executable not found or not executable: $EXE"; exit 1; }
LAUNCH="$*"
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
cd "$WORK"
cp "$HERE"/data/*.gen .

common() {
cat <<EOF
  skf_prefix = '$HERE/data/'
  species = 'Mo', 'S'
  lmax = 'd', 'p'
  soc = .true.
  soc_xi(:,1) = 0, 0, 0.00339, 0
  soc_xi(:,2) = 0, 0.00292, 0, 0
EOF
}

{ echo "&skal_input"; echo "  task = 'bands'"; echo "  geometry = 'mos2.gen'"; common
  echo "  npath = 4"; echo "  kpath = 0,0,0, 0.5,0,0, 0.333333333333333,-0.333333333333333,0, 0,0,0"
  echo "  labels = 'G','M','K','G'"; echo "  npts = 10"; echo "  grid = 6,6,1"; echo "  out_prefix = 't'"; echo "/"; } > bands.in
{ echo "&skal_input"; echo "  task = 'response'"; echo "  geometry = 'mos2.gen'"; common
  echo "  nk = 2"; echo "  klist = 0.333333333333333,-0.333333333333333,0, 0.1,0.23,0"; echo "  nshow = 3"
  echo "  out_prefix = 't'"; echo "/"; } > resp.in
{ echo "&skal_input"; echo "  task = 'berrymap'"; echo "  geometry = 'mos2.gen'"; common
  echo "  map_n = 11"; echo "  chern_n = 30"; echo "  out_prefix = 't'"; echo "/"; } > berry.in
{ echo "&skal_input"; echo "  task = 'stern_check'"; echo "  geometry = 'm33.gen'"; common
  echo "  nk = 2"; echo "  klist = 0,0,0, 0.13,-0.21,0"; echo "  nwin = 12"; echo "/"; } > stern.in

cat > mos2mol.gen <<'EOF2'
4 C
Mo S
1 1  0.00  0.00  0.00
2 2  1.62  0.95  1.52
3 2  1.55  0.90 -1.60
4 2 -1.70  1.00  0.10
EOF2
for kind in plain spin_soc; do
{ echo "&skal_input"; echo "  task = 'force_check'"; echo "  geometry = 'mos2mol.gen'"; echo "  skf_prefix = '$HERE/data/'"
  echo "  species = 'Mo', 'S'"; echo "  lmax = 'd', 'p'"; echo "  temperature = 500"; echo "  charge = -1"; echo "  scc_tol = 1e-11"
  if [ $kind = spin_soc ]; then
    echo "  soc = .true."; echo "  soc_xi(:,1) = 0, 0, 0.00339, 0"; echo "  soc_xi(:,2) = 0, 0.00292, 0, 0"
    echo "  spin_pol = .true."; echo "  spin_w(2,2,1) = -0.015"; echo "  spin_w(1,1,2) = -0.02"
    echo "  init_spin(:,1) = 0.3, 0, 1"
  fi; echo "/"; } > fc_$kind.in
"$EXE" fc_$kind.in > fc_$kind.out
done
# periodic (Ewald + k-points): distorted MoS2 cell
cat > mos2p.gen <<'EOF2'
3 S
Mo S
1 1  0.03  0.00  0.02
2 2  1.58  0.95  1.50
3 2  1.62  0.91 -1.58
0.0 0.0 0.0
3.16 0.0 0.0
1.58 2.736640931757 0.0
0.0 0.0 20.0
EOF2
for kind in plain spin_soc; do
{ echo "&skal_input"; echo "  task = 'force_check'"; echo "  geometry = 'mos2p.gen'"; echo "  skf_prefix = '$HERE/data/'"
  echo "  species = 'Mo', 'S'"; echo "  lmax = 'd', 'p'"; echo "  temperature = 500"; echo "  charge = -0.2"; echo "  scc_tol = 1e-11"
  echo "  kgrid = 3, 3, 1"; echo "  shell_resolved = .true."; echo "  max_scc = 2000"
  if [ $kind = spin_soc ]; then
    echo "  kshift = 0.5, 0.5, 0"
    echo "  soc = .true."; echo "  soc_xi(:,1) = 0, 0, 0.00339, 0"; echo "  soc_xi(:,2) = 0, 0.00292, 0, 0"
    echo "  spin_pol = .true."; echo "  spin_w(2,2,1) = -0.015"; echo "  spin_w(1,1,2) = -0.02"
    echo "  init_spin(:,1) = 0.3, 0, 1"
  fi; echo "/"; } > pfc_$kind.in
"$EXE" pfc_$kind.in > pfc_$kind.out
done
sed -e "s/force_check/scc/" pfc_plain.in > pscc.in
"$EXE" pscc.in > pscc1.out
$LAUNCH "$EXE" pscc.in > pscc2.out
# molecular dynamics: NVE at two time steps (Verlet error must scale as dt^2), periodic Nose-Hoover chain
for dt in 0.4 0.2; do
{ echo "&skal_input"; echo "  task = 'md'"; echo "  geometry = 'mos2mol.gen'"; echo "  skf_prefix = '$HERE/data/'"
  echo "  species = 'Mo', 'S'"; echo "  lmax = 'd', 'p'"; echo "  temperature = 500"; echo "  charge = -1"; echo "  scc_tol = 1e-10"
  echo "  md_temp = 500"; echo "  md_seed = 5"; echo "  md_dt = $dt"; echo "  md_steps = $(python3 -c "print(int(round(24/$dt)))")"
  echo "  md_print = 1000"; echo "  out_prefix = 'nve$dt'"; echo "/"; } > nve$dt.in
"$EXE" nve$dt.in > nve$dt.out
done
{ echo "&skal_input"; echo "  task = 'md'"; echo "  geometry = 'mos2p.gen'"; echo "  skf_prefix = '$HERE/data/'"
  echo "  species = 'Mo', 'S'"; echo "  lmax = 'd', 'p'"; echo "  temperature = 500"; echo "  kgrid = 2, 2, 1"; echo "  scc_tol = 1e-10"
  echo "  soc = .true."; echo "  soc_xi(:,1) = 0, 0, 0.00339, 0"; echo "  soc_xi(:,2) = 0, 0.00292, 0, 0"
  echo "  md_thermostat = 'nose-hoover'"; echo "  md_temp = 600"; echo "  md_tau = 20"; echo "  md_seed = 9"; echo "  md_dt = 0.5"
  echo "  md_steps = 30"; echo "  out_prefix = 'nhc'"; echo "/"; } > nhc.in
"$EXE" nhc.in > nhc1.out; cp nhc_md.dat nhc1_md.dat
$LAUNCH "$EXE" nhc.in > nhc2.out; cp nhc_md.dat nhc2_md.dat
{ echo "&skal_input"; echo "  task = 'opt'"; echo "  geometry = 'mos2mol.gen'"; echo "  skf_prefix = '$HERE/data/'"
  echo "  species = 'Mo', 'S'"; echo "  lmax = 'd', 'p'"; echo "  temperature = 500"; echo "  charge = -1"
  echo "  opt_fmax = 1e-5"; echo "  out_prefix = 'o'"; echo "/"; } > opt.in
"$EXE" opt.in > opt.out

$LAUNCH "$EXE" bands.in > bands.out
$LAUNCH "$EXE" resp.in > resp.out
$LAUNCH "$EXE" berry.in > berry.out
$LAUNCH "$EXE" stern.in > stern.out

python3 - "$HERE" <<'PY'
import sys, re, numpy as np
ref = sys.argv[1] + "/ref/"
ok = True
def check(name, err, tol):
    global ok
    good = err < tol
    ok &= good
    print(f"[{'PASS' if good else 'FAIL'}] {name}: {err:.2e} (tol {tol:.0e})")
b = np.loadtxt("t_bands.dat"); r = np.loadtxt(ref + "bands_soc.ref")
check("band energies vs reference (eV)", np.abs(b[:, 1:1 + r.shape[1]] - r).max(), 1e-7)
f = np.loadtxt("t_response.dat"); r = np.loadtxt(ref + "response_soc.ref")
cols = {"E": (2, 2), "L_itin": (3, 3), "L_atom": (4, 4), "Sigma": (5, 5), "g": (6, 6), "Omega": (7, 7)}
for name, (cf, cr) in cols.items():
    err = 0.0
    for row in r:
        sel = f[(f[:, 0] == row[0]) & (f[:, 1] == row[1])][0]
        err = max(err, abs(sel[cf] - row[cr]))
    check(f"response {name} vs reference", err, 1e-6)
txt = open("berry.out").read()
ch = float(re.search(r"grid\):\s+(\S+)", txt).group(1))
hk = [float(x) for x in re.search(r"near K\s+(\S+), near -K\s+(\S+)", txt).groups()]
rc = np.loadtxt(ref + "chern_soc.ref")
check("Chern number and valley integrals vs reference", max(abs(ch - rc[0]), abs(hk[0] - rc[1]), abs(hk[1] - rc[2])), 1e-4)
devs = [float(x) for x in re.findall(r"max deviation: L\s+(\S+), Omega\s+(\S+)", open("stern.out").read())[0]] + \
       [float(x) for x in re.findall(r"max deviation: L\s+(\S+), Omega\s+(\S+)", open("stern.out").read())[1]]
check("Sternheimer (window + complement) vs full sum", max(devs), 1e-6)
for kind in ("plain", "spin_soc"):
    e = float(re.search(r"finite difference\| =\s+(\S+)", open(f"fc_{kind}.out").read()).group(1))
    check(f"SCC-DFTB analytic forces vs finite differences ({kind})", e, 1e-6)
for kind in ("plain", "spin_soc"):
    e = float(re.search(r"finite difference\| =\s+(\S+)", open(f"pfc_{kind}.out").read()).group(1))
    check(f"periodic SCC-DFTB forces (Ewald, k-points) vs finite differences ({kind})", e, 1e-6)
e1, e2 = [float(re.search(r"Mermin free energy\s+(\S+)", open(f).read()).group(1)) for f in ("pscc1.out", "pscc2.out")]
check("periodic SCC energy: serial vs launcher (MPI over k)", abs(e1 - e2), 1e-9)
d1, d2 = np.loadtxt("nve0.4_md.dat"), np.loadtxt("nve0.2_md.dat")
e1, e2 = np.abs(d1[:, 5] - d1[0, 5]).max(), np.abs(d2[:, 5] - d2[0, 5]).max()
check("MD (NVE) energy error scales as dt^2: |log2(err(dt)/err(dt/2)) - 2|", abs(np.log2(e1 / e2) - 2), 0.3)
check("MD (NVE) energy conservation, dt = 0.2 fs (Ha)", e2, 2e-5)
n1, n2 = np.loadtxt("nhc1_md.dat"), np.loadtxt("nhc2_md.dat")
check("MD (Nose-Hoover chain, periodic + SOC) conserved quantity (Ha)", np.abs(n1[:, 5] - n1[0, 5]).max(), 2e-5)
check("MD trajectory: serial vs launcher (MPI over k)", np.abs(n1[:, 2] - n2[:, 2]).max(), 1e-8)
txt = open("opt.out").read()
fm = float(re.findall(r"max \|force component\|\s+(\S+)", txt)[-1])
check("geometry optimisation reaches max |F| < 1e-5 Ha/bohr", fm if "geometry converged" in txt else 1.0, 1e-5)
print("\nALL PASSED" if ok else "\nSOME TESTS FAILED")
sys.exit(0 if ok else 1)
PY
