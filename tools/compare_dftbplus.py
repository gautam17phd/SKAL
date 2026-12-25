"""Compare SKAL SCC-DFTB (molecules and periodic cells) with DFTB+ (same SK files, same geometry in bohr).

    SKAL=/path/to/skal DFTBPLUS=/path/to/dftb+ SKSETS=/path/to/dftbparams python tools/compare_dftbplus.py

SKSETS is a folder with the mio, pbc and matsci sets from github.com/dftbparams (git clone each).
Geometries for DFTB+ are scaled by its Bohr radius (0.529177249 vs CODATA 0.529177210903 in SKAL)."""
import os, re, subprocess, sys, numpy as np

WORK = os.environ.get("WORK", os.path.abspath("dftbplus_compare"))
SKAL = os.environ.get("SKAL", "skal")
DFTB = os.environ.get("DFTBPLUS", "dftb+")
SCALE = 0.529177249 / 0.529177210903


def write_gen(fn, syms, xyz, scale=1.0, lat=None):
    sp = []
    for s in syms:
        if s not in sp:
            sp.append(s)
    with open(fn, "w") as f:
        f.write(f"{len(syms)} {'C' if lat is None else 'S'}\n{' '.join(sp)}\n")
        for i, (s, r) in enumerate(zip(syms, xyz), 1):
            f.write(f"{i} {sp.index(s) + 1} {r[0] * scale:.12f} {r[1] * scale:.12f} {r[2] * scale:.12f}\n")
        if lat is not None:
            f.write("0 0 0\n")
            for v in lat:
                f.write(f"{v[0] * scale:.12f} {v[1] * scale:.12f} {v[2] * scale:.12f}\n")


def run(name, syms, xyz, prefix, lmax, charge=0.0, T=0.0, spin=None, init=None, soc=None, shellres=False, scc=True, lat=None, kgrid=(1, 1, 1), kshift=(0, 0, 0)):
    d = f"{WORK}/{name}"
    os.makedirs(d, exist_ok=True)
    xyz = np.array(xyz, float)
    write_gen(f"{d}/skal.gen", syms, xyz, lat=lat)
    write_gen(f"{d}/dftb.gen", syms, xyz, SCALE, lat=lat)
    species = list(dict.fromkeys(syms))
    # ---------------- SKAL
    L = ["&skal_input", "  task = 'scc'", "  geometry = 'skal.gen'", f"  skf_prefix = '{prefix}'",
         "  species = " + ", ".join(f"'{s}'" for s in species), "  lmax = " + ", ".join(f"'{lmax[s]}'" for s in species),
         f"  charge = {charge}", f"  temperature = {T}", "  scc_tol = 1e-11", f"  scc = {'.true.' if scc else '.false.'}",
         f"  shell_resolved = {'.true.' if shellres else '.false.'}", "  max_scc = 2000",
         "  kgrid = " + ", ".join(str(k) for k in kgrid), "  kshift = " + ", ".join(str(k) for k in kshift)]
    if spin:
        L.append("  spin_pol = .true.")
        for i, s in enumerate(species, 1):
            W = np.array(spin[s], float)
            for a in range(W.shape[0]):
                for b in range(W.shape[1]):
                    L.append(f"  spin_w({a},{b},{i}) = {W[a, b]}")
        for at, v in (init or {}).items():
            L.append(f"  init_spin(:,{at}) = {v[0]}, {v[1]}, {v[2]}")
    if soc:
        L.append("  soc = .true.")
        for i, s in enumerate(species, 1):
            xi = soc.get(s, [0, 0, 0, 0])
            L.append(f"  soc_xi(:,{i}) = " + ", ".join(str(x) for x in (list(xi) + [0, 0, 0, 0])[:4]))
    L.append("/")
    open(f"{d}/skal.in", "w").write("\n".join(L) + "\n")
    out = subprocess.run([SKAL, "skal.in"], cwd=d, capture_output=True, text=True).stdout
    open(f"{d}/skal.out", "w").write(out)
    S = {}
    S["E"] = float(re.search(r"Mermin free energy\s+(\S+)", out).group(1)) if T > 0 else float(re.search(r"total energy\s+(\S+)", out).group(1))
    dat = np.loadtxt(f"{d}/skal_scc.dat", usecols=range(2, 13)) if False else None
    rows = [l.split() for l in open(f"{d}/skal_scc.dat") if not l.startswith("#")]
    S["q"] = np.array([float(r[3]) for r in rows])
    S["m"] = np.array([[float(x) for x in r[4:7]] for r in rows])
    S["F"] = np.array([[float(x) for x in r[7:10]] for r in rows])
    # ---------------- DFTB+
    H = ["Geometry = GenFormat {", '  <<< "dftb.gen"', "}", "Hamiltonian = DFTB {", f"  SCC = {'Yes' if scc else 'No'}",
         "  SCCTolerance = 1e-11", "  MaxSCCIterations = 2000", f"  Charge = {charge}",
         f"  ShellResolvedSCC = {'Yes' if shellres else 'No'}", "  MaxAngularMomentum {"]
    H += [f'    {s} = "{lmax[s]}"' for s in species]
    H += ["  }", "  SlaterKosterFiles = Type2FileNames {", f'    Prefix = "{prefix}"', '    Separator = "-"',
          '    Suffix = ".skf"', "  }"]
    if lat is not None:
        H += ["  KPointsAndWeights = SupercellFolding {", f"    {kgrid[0]} 0 0", f"    0 {kgrid[1]} 0", f"    0 0 {kgrid[2]}",
              "    " + " ".join(str(k) for k in kshift), "  }"]
    H += ["  Filling = Fermi {", f"    Temperature [K] = {T}", "  }"]
    if spin:
        H += ["  SpinPolarisation = NonColinear {"]
        if init:
            H += ["    InitialSpins {"]
            for at, v in init.items():
                H += ["      AtomSpin {", f"        Atoms = {at}", f"        SpinPerAtom = {v[0]} {v[1]} {v[2]}", "      }"]
            H += ["    }"]
        H += ["  }", "  SpinConstants {", "    ShellResolvedSpin = Yes"]
        for s in species:
            W = np.array(spin[s], float)
            H += [f"    {s} = {{"] + ["      " + " ".join(str(x) for x in row) for row in W] + ["    }"]
        H += ["  }"]
    if soc:
        H += ["  SpinOrbit {", "    Dual = No"]
        for s in species:
            lm = "spdf".index(lmax[s])
            xi = (list(soc.get(s, [])) + [0, 0, 0, 0])[:lm + 1]
            H += [f"    {s} [Hartree] = {{", "      " + " ".join(str(x) for x in xi), "    }"]
        H += ["  }"]
    H += ["}", "Analysis {", "  PrintForces = Yes", "}", "Options {", "  WriteDetailedOut = Yes", "}"]
    open(f"{d}/dftb_in.hsd", "w").write("\n".join(H) + "\n")
    p = subprocess.run([DFTB], cwd=d, capture_output=True, text=True)
    open(f"{d}/dftb.log", "w").write(p.stdout + p.stderr)
    det = open(f"{d}/detailed.out").read()
    D = {}
    D["E"] = float(re.search(r"Total Mermin free energy:\s+(\S+)", det).group(1))
    blk = det.split("Total Forces")[1].strip().splitlines()[:len(syms)]
    D["F"] = np.array([[float(x) for x in l.split()[1:4]] for l in blk])
    blk = det.split("Atomic gross charges (e)")[1].strip().splitlines()[1:1 + len(syms)]
    D["q"] = np.array([float(l.split()[1]) for l in blk])
    res = dict(dE=abs(S["E"] - D["E"]), dF=np.abs(S["F"] - D["F"]).max(), dq=np.abs(S["q"] - D["q"]).max(), E=S["E"])
    if spin:
        m = re.findall(r"Atom\s+Population\s+\n((?:.*\n)+?)\n", det)
        res["mS"] = S["m"].sum(0)
    return res


if __name__ == "__main__":
    os.makedirs(WORK, exist_ok=True)
    SK = os.environ.get("SKSETS", ".")   # folder containing mio/, pbc/, matsci/ (github.com/dftbparams)
    MIO = SK + "/mio/skfiles/"; PBC = SK + "/pbc/skfiles/"; TIO = SK + "/matsci/skfiles/"
    W = {"H": [[-0.0717]], "O": [[-0.0352, -0.0296], [-0.0296, -0.0278]], "C": [[-0.0306, -0.0251], [-0.0251, -0.0227]],
         "Fe": [[-0.0160, -0.0124, -0.0035], [-0.0124, -0.0280, -0.0010], [-0.0035, -0.0010, -0.0155]]}
    h2o = (["O", "H", "H"], [[0, 0.02, 0], [0.77, 0.59, 0.01], [-0.74, 0.6, -0.03]])
    cases = []
    cases.append(("H2O neutral, SCC", dict(name="h2o", prefix=MIO, lmax={"O": "p", "H": "s"})))
    cases.append(("H2O shell-resolved U", dict(name="h2o_sr", prefix=MIO, lmax={"O": "p", "H": "s"}, shellres=True)))
    cases.append(("OH- anion, T = 1000 K", dict(name="oh", prefix=MIO, lmax={"O": "p", "H": "s"}, charge=-1, T=1000,
                  geo=(["O", "H"], [[0, 0, 0], [0.99, 0.05, 0]]))))
    cases.append(("H2O+ cation, spin polarised (doublet)", dict(name="h2op", prefix=MIO, lmax={"O": "p", "H": "s"}, charge=1,
                  spin=W, init={1: (0, 0, 1)})))
    fe = (["Fe", "Fe", "Fe"], [[0, 0, 0], [2.1, 0.05, 0.1], [0.95, 1.9, -0.2]])
    cases.append(("Fe3 cluster, spin, T = 300 K", dict(name="fe3", prefix=PBC, lmax={"Fe": "d"},
                  T=300, spin=W, init={1: (0, 0, 3), 2: (0, 0, 3), 3: (0, 0, 3)}, geo=fe)))
    cases.append(("Fe3, spin + SOC (non-collinear), T = 1000 K", dict(name="fe3_soc", prefix=PBC,
                  lmax={"Fe": "d"}, T=1000, spin=W, init={1: (0.5, 0, 3), 2: (0, 0.5, 3), 3: (0, 0, 3)}, geo=fe,
                  soc={"Fe": [0, 0.001, 0.0025]})))
    cases.append(("Fe3, SOC only (two-component, no spin), T = 1000 K", dict(name="fe3_soc0", prefix=PBC,
                  lmax={"Fe": "d"}, T=1000, geo=fe, soc={"Fe": [0, 0.001, 0.0025]})))
    tio = (["Ti", "O", "O"], [[0, 0, 0], [1.66, 0.0, 0.1], [-0.6, 1.55, 0.0]])
    cases.append(("TiO2 (d metal), SCC", dict(name="tio2", prefix=TIO, lmax={"Ti": "d", "O": "p"}, geo=tio)))
    # ---- periodic cells (distorted so that forces are non-zero)
    a = 2.504
    hbn = dict(syms=["B", "N"], xyz=[[0, 0, 0.05], [0, a / np.sqrt(3) + 0.04, -0.03]], prefix=TIO, lmax={"B": "p", "N": "p"},
               lat=[[a, 0, 0], [-a / 2, a * np.sqrt(3) / 2, 0], [0, 0, 20.0]], kgrid=(6, 6, 1))
    cases.append(("h-BN monolayer 6x6x1", dict(name="hbn", **hbn)))
    cases.append(("h-BN, charge +0.2, T = 500 K", dict(name="hbnq", charge=0.2, T=500, **hbn)))
    a = 5.43
    cases.append(("Si diamond 4x4x4 shifted", dict(name="si", syms=["Si", "Si"], prefix=PBC, lmax={"Si": "p"},
                  xyz=[[0, 0, 0], [a / 4 + 0.05, a / 4 - 0.03, a / 4 + 0.02]],
                  lat=[[0, a / 2, a / 2], [a / 2, 0, a / 2], [a / 2, a / 2, 0]], kgrid=(4, 4, 4), kshift=(0.5, 0.5, 0.5))))
    a = 2.46
    cases.append(("graphene 9x9x1, T = 1000 K", dict(name="gr", syms=["C", "C"], prefix=MIO, lmax={"C": "p"},
                  xyz=[[0, 0, 0], [0.02, a / np.sqrt(3), 0.03]], lat=[[a, 0, 0], [-a / 2, a * np.sqrt(3) / 2, 0], [0, 0, 15.0]],
                  kgrid=(9, 9, 1), T=1000)))
    a, c, u = 4.594, 2.959, 0.305
    lat = [[a, 0, 0], [0, a, 0], [0, 0, c]]
    fr = [[0, 0, 0], [.5, .5, .5], [u, u, 0], [-u, -u, 0], [.5 + u, .5 - u, .5], [.5 - u, .5 + u, .5]]
    xyz = (np.array(fr) @ np.array(lat)) + np.array([[0, 0, 0], [0.03, 0, 0], [0, 0.02, 0.01], [0, 0, 0], [0, 0, -0.02], [0.01, 0, 0]])
    cases.append(("rutile TiO2 3x3x4, shell-resolved", dict(name="rutile", syms=["Ti", "Ti", "O", "O", "O", "O"], xyz=xyz,
                  prefix=TIO, lmax={"Ti": "d", "O": "p"}, lat=lat, kgrid=(3, 3, 4), shellres=True)))
    a = 2.87
    fe2 = dict(syms=["Fe", "Fe"], xyz=[[0, 0, 0], [a / 2 + 0.04, a / 2 - 0.02, a / 2]], prefix=PBC, lmax={"Fe": "d"},
               lat=[[a, 0, 0], [0, a, 0], [0, 0, a]], T=1000)
    cases.append(("bcc Fe spin, 4x4x4, T = 1000 K", dict(name="febcc", kgrid=(4, 4, 4), spin=W,
                  init={1: (0, 0, 2.0), 2: (0, 0, 2.0)}, **fe2)))
    cases.append(("bcc Fe SOC only, 3x3x3, T = 1000 K", dict(name="fesoc", kgrid=(3, 3, 3), soc={"Fe": [0, 0.002, 0.003]}, **fe2)))
    for title, kw in [c for c in cases if c[1]['name'] != 'fe3_soc']:
        if "syms" in kw:
            r = run(**kw)
        else:
            geo = kw.pop("geo", h2o)
            r = run(syms=geo[0], xyz=geo[1], **kw)
        print(f"{title:50s} |dE| {r['dE']:.1e} Ha  |dF| {r['dF']:.1e} Ha/bohr  |dq| {r['dq']:.1e}   E = {r['E']:.8f}"
              + (f"  moment {np.round(r['mS'], 4)}" if 'mS' in r else ""))
