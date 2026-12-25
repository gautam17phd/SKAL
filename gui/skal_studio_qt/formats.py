"""File formats used by SKAL Studio: DFTB+ gen geometries, the &skal_input namelist, and SKAL outputs."""
import re
import numpy as np

HARTREE_EV = 27.211386245988
LSYM = "spdf"


# ------------------------------------------------------------------ geometry
class Structure:
    """Atoms in angstrom; lattice rows are lattice vectors (None for a cluster)."""

    def __init__(self, symbols, xyz, lattice=None):
        self.symbols = list(symbols)
        self.xyz = np.asarray(xyz, float).reshape(-1, 3)
        self.lattice = None if lattice is None else np.asarray(lattice, float).reshape(3, 3)

    @property
    def natoms(self):
        return len(self.symbols)

    def species(self):
        out = []
        for s in self.symbols:
            if s not in out:
                out.append(s)
        return out

    def layers(self, gap=2.5):
        """Layer index (0 = lowest) of every atom from gaps > gap (angstrom) in z."""
        order = np.argsort(self.xyz[:, 2])
        lay = np.zeros(self.natoms, int)
        cur = 0
        for a, b in zip(order[:-1], order[1:]):
            lay[a] = cur
            if self.xyz[b, 2] - self.xyz[a, 2] > gap:
                cur += 1
            lay[b] = cur
        return lay


def read_gen(path):
    lines = []
    for raw in open(path):
        line = raw.split("#")[0].strip()
        if line:
            lines.append(line)
    nat, typ = lines[0].split()[:2]
    nat, typ = int(nat), typ.upper()
    species = lines[1].split()
    syms, xyz = [], []
    for line in lines[2:2 + nat]:
        t = line.split()
        syms.append(species[int(t[1]) - 1])
        xyz.append([float(v) for v in t[2:5]])
    xyz = np.array(xyz)
    if typ == "C":
        return Structure(syms, xyz)
    lat = np.array([[float(v) for v in lines[2 + nat + k].split()[:3]] for k in (1, 2, 3)])
    if typ == "F":
        xyz = xyz @ lat
    return Structure(syms, xyz, lat)


def write_gen(path, st):
    species = st.species()
    with open(path, "w") as f:
        f.write(f"{st.natoms} {'S' if st.lattice is not None else 'C'}\n{' '.join(species)}\n")
        for i, (s, r) in enumerate(zip(st.symbols, st.xyz), 1):
            f.write(f"{i} {species.index(s) + 1} {r[0]:.10f} {r[1]:.10f} {r[2]:.10f}\n")
        if st.lattice is not None:
            f.write("0.0 0.0 0.0\n")
            for v in st.lattice:
                f.write(f"{v[0]:.10f} {v[1]:.10f} {v[2]:.10f}\n")


def write_xyz(path, st, comment=""):
    with open(path, "w") as f:
        f.write(f"{st.natoms}\n")
        if st.lattice is not None:
            L = " ".join(f"{x:.8f}" for x in st.lattice.reshape(-1))
            f.write(f'Lattice="{L}" Properties=species:S:1:pos:R:3 pbc="T T T" {comment}\n')
        else:
            f.write(comment + "\n")
        for s, r in zip(st.symbols, st.xyz):
            f.write(f"{s:3s} {r[0]:14.8f} {r[1]:14.8f} {r[2]:14.8f}\n")


def read_xyz_frames(path_or_text, text=False):
    """All frames of an (extended) xyz file: list of dict(symbols, xyz, lattice, info, vel). info holds the
    key=value pairs of the comment line (floats where possible), e.g. time_fs, energy_Ha, T_K from SKAL MD,
    or E(Ha) and max|F| from SKAL optimisations."""
    s = path_or_text if text else open(path_or_text).read()
    lines = s.splitlines(); frames = []; i = 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1; continue
        try:
            n = int(lines[i].split()[0])
        except ValueError:
            break
        com = lines[i + 1] if i + 1 < len(lines) else ""
        info = {}
        for k, v in re.findall(r'([A-Za-z_][\w()|/]*)\s*=\s*("[^"]*"|\S+)', com):
            v = v.strip('"')
            try:
                info[k] = float(v)
            except ValueError:
                info[k] = v
        lat = None
        if isinstance(info.get("Lattice"), str):
            try:
                lat = np.array([float(x) for x in info["Lattice"].split()]).reshape(3, 3)
            except ValueError:
                lat = None
        syms, xyz, vel = [], [], []
        for l in lines[i + 2:i + 2 + n]:
            w = l.split()
            syms.append(w[0]); xyz.append([float(x) for x in w[1:4]])
            if len(w) >= 7:
                try:
                    vel.append([float(x) for x in w[4:7]])
                except ValueError:
                    pass
        frames.append(dict(symbols=syms, xyz=np.array(xyz), lattice=lat, info=info,
                           vel=np.array(vel) if len(vel) == n else None))
        i += 2 + n
    return frames


def read_structure(path):
    """.gen, or the last frame of an .xyz"""
    if path.lower().endswith(".xyz"):
        fr = read_xyz_frames(path)[-1]
        return Structure(fr["symbols"], fr["xyz"], fr["lattice"])
    return read_gen(path)


# ------------------------------------------------------------------ species defaults
def skf_lmax(prefix, el, sep="-", suf=".skf"):
    """Highest occupied shell in the homonuclear SK file (as one usually sets MaxAngularMomentum), or None."""
    import os
    fn = f"{prefix}{el}{sep}{el}{suf}"
    if not os.path.isfile(fn):
        return None
    try:
        lines = [l for l in open(fn) if l.strip()][:4]
        ext = lines[0].strip().startswith("@")
        if ext:
            lines = lines[1:]
        vals = []
        for tok in lines[1].replace(",", " ").split():
            if "*" in tok:
                n, v = tok.split("*"); vals += [float(v)] * int(n)
            else:
                try:
                    vals.append(float(tok))
                except ValueError:
                    break
        occ = vals[9:13][::-1] if ext else vals[7:10][::-1] + [0.0]     # s p d f
        top = max([l for l in range(4) if occ[l] > 1e-8], default=0)
        return LSYM[top]
    except Exception:
        return None


def guess_lmax(el):
    """Fallback without SK files: f for lanthanides/actinides, d for transition metals, s for H/He, else p."""
    f_el = {"La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu",
            "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf"}
    d_el = {"Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd",
            "Ag", "Cd", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg"}
    return "f" if el in f_el else "d" if el in d_el else "s" if el in ("H", "He") else "p"


# ------------------------------------------------------------------ namelist
def write_namelist(p):
    """p: dict with keys task, geometry, skf_prefix, skf_separator, skf_suffix, species [(el, lmax, [xi s p d f] in Ha)],
    soc, potential_file, out_prefix, verbose and the task options. Returns the &skal_input text."""
    q = lambda s: "'" + str(s).replace("'", "") + "'"
    fmt = lambda v: "0" if v == 0 else repr(float(f"{v:.8g}"))
    L = ["&skal_input", f"  task = {q(p['task'])}", f"  geometry = {q(p['geometry'])}",
         f"  skf_prefix = {q(p['skf_prefix'])}"]
    if p.get("skf_separator", "-") != "-":
        L.append(f"  skf_separator = {q(p['skf_separator'])}")
    if p.get("skf_suffix", ".skf") != ".skf":
        L.append(f"  skf_suffix = {q(p['skf_suffix'])}")
    sp = p["species"]
    L.append("  species = " + ", ".join(q(s[0]) for s in sp))
    L.append("  lmax = " + ", ".join(q(s[1]) for s in sp))
    L.append(f"  soc = {'.true.' if p.get('soc') else '.false.'}")
    if p.get("soc"):
        for i, (el, lm, xi) in enumerate(sp, 1):
            lmi = LSYM.index(lm)
            vals = [fmt(xi[l]) if l <= lmi else "0" for l in range(4)]
            L.append(f"  soc_xi(:,{i}) = {', '.join(vals)}    ! {el}: s p d f (Ha)")
    if p.get("potential_file"):
        L.append(f"  potential_file = {q(p['potential_file'])}")
    t = p["task"]
    if t == "bands":
        path = p["kpath"]                             # [(label, k1, k2, k3)]
        L.append(f"  npath = {len(path)}")
        L.append("  kpath = " + ",  ".join(f"{k[1]},{k[2]},{k[3]}" for k in path))
        L.append("  labels = " + ", ".join(q(k[0]) for k in path))
        L.append(f"  npts = {int(p.get('npts', 60))}")
        L.append("  grid = " + ", ".join(str(int(g)) for g in p.get("grid", (12, 12, 1))))
    elif t in ("response", "stern_check"):
        ks = p["klist"]
        L.append(f"  nk = {len(ks)}")
        L.append("  klist = " + ",  ".join(f"{k[0]},{k[1]},{k[2]}" for k in ks))
        if t == "response":
            L.append(f"  nshow = {int(p.get('nshow', 4))}")
            L.append(f"  layer_gap = {float(p.get('layer_gap', 2.5))}")
        else:
            L.append(f"  nwin = {int(p.get('nwin', 16))}")
    elif t == "berrymap":
        L.append("  kvalley = " + ", ".join(repr(float(v)) for v in p.get("kvalley", (1 / 3, -1 / 3, 0))))
        L.append(f"  map_n = {int(p.get('map_n', 81))}")
        L.append(f"  chern_n = {int(p.get('chern_n', 48))}")
    if t in ("scc", "opt", "force_check", "md") or p.get("scc_first"):
        if p.get("scc_first"):
            L.append("  scc_first = .true.")
        L.append(f"  scc = {'.true.' if p.get('scc', True) else '.false.'}")
        if p.get("charge", 0):
            L.append(f"  charge = {float(p['charge'])}")
        if p.get("temperature", 0):
            L.append(f"  temperature = {float(p['temperature'])}")
        if p.get("shell_resolved"):
            L.append("  shell_resolved = .true.")
        kg = tuple(p.get("kgrid", (1, 1, 1)) or (1, 1, 1))
        if len(kg) == 3 and kg != (1, 1, 1):
            L.append("  kgrid = " + ", ".join(str(int(x)) for x in kg))
        ks = tuple(p.get("kshift", (0, 0, 0)) or (0, 0, 0))
        if len(ks) == 3 and any(float(x) != 0 for x in ks):
            L.append("  kshift = " + ", ".join(repr(float(x)) for x in ks))
        if p.get("spin_pol") and not p.get("scc_first"):
            L.append("  spin_pol = .true.")
            for i, el in enumerate([s_[0] for s_ in p["species"]], 1):       # W(l, l') per species
                for (l1, l2), w in sorted(p.get("spin_w", {}).get(el, {}).items()):
                    L.append(f"  spin_w({l1},{l2},{i}) = {float(w)}")
            for at, v in sorted(p.get("init_spin", {}).items()):
                L.append(f"  init_spin(:,{int(at)}) = {v[0]}, {v[1]}, {v[2]}")
        if t == "md":
            L.append(f"  md_thermostat = {q(p.get('md_thermostat', 'none'))}")
            L.append(f"  md_temp = {float(p.get('md_temp', 300))}")
            L.append(f"  md_dt = {float(p.get('md_dt', 0.5))}")
            L.append(f"  md_steps = {int(p.get('md_steps', 1000))}")
            if p.get("md_thermostat", "none") != "none":
                L.append(f"  md_tau = {float(p.get('md_tau', 100))}")
            L.append(f"  md_print = {int(p.get('md_print', 10))}")
            if int(p.get("md_seed", 0)):
                L.append(f"  md_seed = {int(p['md_seed'])}")
        if t == "opt":
            L.append(f"  opt_method = {q(p.get('opt_method', 'bfgs'))}")
            L.append(f"  opt_fmax = {float(p.get('opt_fmax', 1e-4))}")
            L.append(f"  opt_steps = {int(p.get('opt_steps', 200))}")
            L.append(f"  opt_maxstep = {float(p.get('opt_maxstep', 0.2))}")
    L.append(f"  out_prefix = {q(p.get('out_prefix', 'skal'))}")
    if int(p.get("verbose", 0)):
        L.append(f"  verbose = {int(p['verbose'])}")
    for extra in p.get("extra", "").splitlines():                         # free namelist lines
        if extra.strip():
            L.append("  " + extra.strip())
    L.append("/")
    return "\n".join(L) + "\n"


def read_namelist_prefix(text):
    """out_prefix and task from an existing skal.in (enough to find its outputs)."""
    pre = re.search(r"out_prefix\s*=\s*'([^']*)'", text)
    task = re.search(r"task\s*=\s*'([^']*)'", text)
    return (pre.group(1) if pre else "skal"), (task.group(1) if task else "bands")


# ------------------------------------------------------------------ SKAL outputs
def kind_of(text):
    if "# SKAL bands" in text:
        return "bands"
    if "# SKAL response" in text:
        return "response"
    if re.search(r"#\s*k\s+v\s+c", text):
        return "optical"
    if "# SKAL Berry" in text:
        return "berry"
    if "# SKAL MD" in text:
        return "md"
    if "# SKAL SCC-DFTB" in text:
        return "scc"
    if re.match(r"\s*\d+\s*\n\s*E\(Ha\)=", text):
        return "traj"
    return None


def parse_scc(text):
    """SKAL <prefix>_scc.dat: header energies (Ha) and per-atom rows (charge, net charge, moment, force)."""
    head = {}
    for l in text.splitlines():
        m = re.match(r"#\s*(\w+)\(Ha\)\s*=\s*(\S+)", l)
        if m:
            head[m.group(1)] = float(m.group(2))
    conv = re.search(r"scc_converged\s*=\s*([TF])", text)
    rows = []
    for l in text.splitlines():
        if l.strip() and not l.startswith("#"):
            w = l.split()
            rows.append(dict(atom=int(w[0]), sym=w[1], q=float(w[2]), net=float(w[3]),
                             m=[float(x) for x in w[4:7]], f=[float(x) for x in w[7:10]]))
    return dict(energies=head, atoms=rows, converged=(conv is None or conv.group(1) == "T"))


def parse_md(text):
    """SKAL <prefix>_md.dat: step, time (fs), E_pot, E_kin (Ha), T (K), E_conserved (Ha), drift, SCC iterations."""
    th = re.search(r"thermostat\s+(\S+)", text)
    T0 = re.search(r"T0\(K\)\s*=\s*(\S+)", text)
    rows = [l.split() for l in text.splitlines() if l.strip() and not l.startswith("#")]
    a = np.array([[float(x) for x in r[:8]] for r in rows]) if rows else np.zeros((0, 8))
    econs = a[:, 5]
    na = re.search(r"#\s*atoms\s*=\s*(\d+)", text)
    nat = int(na.group(1)) if na else 1
    return dict(step=a[:, 0], t=a[:, 1], epot=a[:, 2], ekin=a[:, 3], T=a[:, 4], econs=econs, iters=a[:, 7],
                nat=nat, thermostat=th.group(1) if th else "", T0=float(T0.group(1)) if T0 else None)


def parse_traj(text):
    """Optimisation trajectory (xyz, angstrom): list of frames dict(E, fmax, symbols, xyz)."""
    lines = text.splitlines(); frames = []; i = 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1; continue
        n = int(lines[i]); m = re.search(r"E\(Ha\)=\s*(\S+)\s+max\|F\|\(Ha/bohr\)=\s*(\S+)", lines[i + 1])
        syms, xyz = [], []
        for l in lines[i + 2:i + 2 + n]:
            w = l.split(); syms.append(w[0]); xyz.append([float(x) for x in w[1:4]])
        frames.append(dict(E=float(m.group(1)), fmax=float(m.group(2)), symbols=syms, xyz=np.array(xyz)))
        i += 2 + n
    return frames


def parse_bands(text):
    head = "\n".join(l for l in text.splitlines() if l.startswith("#"))
    ef = float(re.search(r"E_F\(eV\)\s*=\s*(\S+)", head).group(1))
    ns = int(re.search(r"nstates\s*=\s*(\d+)", head).group(1))
    soc = re.search(r"soc\s*=\s*T", head) is not None
    ticks = []
    for l in head.splitlines():
        if l.startswith("# ticks:"):
            for t in l.split(":", 1)[1].split():
                lab, x = t.split("=")
                ticks.append((lab, float(x)))
    rows = [list(map(float, l.split())) for l in text.splitlines() if l.strip() and not l.startswith("#")]
    d = np.array(rows)
    x = d[:, 0]
    E = d[:, 1:1 + ns]
    S = d[:, 1 + ns:1 + 2 * ns] if soc else None
    ticks = [(lab, min(max(t, x[0]), x[-1])) for lab, t in ticks]
    return dict(ef=ef, nstates=ns, soc=soc, ticks=ticks, x=x, E=E, S=S)


def parse_table(text):
    rows = [list(map(float, l.split())) for l in text.splitlines() if l.strip() and not l.startswith("#")]
    return np.array(rows) if rows else np.zeros((0, 0))


def parse_berry(text):
    d = parse_table(text)
    m = re.search(r"K =\s*(\S+)\s+(\S+)\s+(\S+)", text)
    K = tuple(map(float, m.groups())) if m else None
    kx = np.unique(d[:, 0]); ky = np.unique(d[:, 1])
    grids = {}
    for col, name in ((2, "occ"), (3, "v"), (4, "c"), (5, "spin")):
        Z = np.full((len(ky), len(kx)), np.nan)
        ix = np.searchsorted(kx, d[:, 0]); iy = np.searchsorted(ky, d[:, 1])
        Z[iy, ix] = d[:, col]
        grids[name] = Z
    return dict(kx=kx, ky=ky, grids=grids, K=K)


def exciton_g(v, c):
    """v, c: response rows [k, n, E, L_itin, L_atom, Sigma, g, Omega, ...] -> dict of g_X parts."""
    return dict(total=2 * (c[6] - v[6]), itinerant=2 * (c[3] - v[3]), atomic=2 * (c[4] - v[4]),
                spin=2 * (c[5] - v[5]), bright=bool(np.sign(c[5]) == np.sign(v[5])), same_k=bool(c[0] == v[0]))


# ------------------------------------------------------------------ progress lines
PROGRESS = re.compile(r"\[rank (\d+)\]\s+(.+?)\s+(\d+)\s*/\s*(\d+)\s+([\d.]+) s")
