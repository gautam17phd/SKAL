"""Gaussian basis sets -> atomic electron densities -> Gaussian splats (viewing only).

For the initial geometry, this shows how the choice of Gaussian basis changes the picture of the electrons:
every atom's occupied (valence or all) orbitals are built from the chosen basis, the spherical free-atom
density rho(r) = sum_nl occ_nl |R_nl(r)|^2 / 4 pi is formed, and rho is refitted onto a fixed set of
positive, unit-integral 3D Gaussians (non-negative least squares). Those Gaussians are the splats: the
superposition over atoms is the promolecule density, exactly the starting density of a DFTB/SCC run.

Bases:
  * built-in STO-1G ... STO-6G: Slater orbitals r^(n-1) e^(-zeta r) fitted by n Gaussians (table in
    sto_ng.json, zeta = 1, exponents scale with zeta^2), zeta from Slater's rules; works offline, any element.
  * any basis from the Basis Set Exchange in its JSON format (a file, or downloaded and cached in
    ~/.skal/basis). For a general contraction (ANO-RCC, cc-pVXZ, ...) the contraction that best matches each
    occupied shell is used as that orbital (these are real atomic orbitals); otherwise the Slater orbital
    is projected onto the span of the basis functions of that l, so a small basis shows its limits.

Only numpy. Units: bohr inside, angstrom for the splats.
"""
import json
import math
import os
import urllib.request

import numpy as np

BOHR = 0.529177210903
HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(os.path.expanduser("~"), ".skal", "basis")
BSE_URL = "https://www.basissetexchange.org/api/basis/{name}/format/json/?elements={elements}"

SYMBOLS = ("X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr "
           "Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb "
           "Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr").split()
Z_OF = {s: z for z, s in enumerate(SYMBOLS)}
LETTER = "spdf"
AUFBAU = [(1, 0), (2, 0), (2, 1), (3, 0), (3, 1), (4, 0), (3, 2), (4, 1), (5, 0), (4, 2), (5, 1), (6, 0), (4, 3),
          (5, 2), (6, 1), (7, 0), (5, 3), (6, 2), (7, 1)]
NOBLE = [0, 2, 10, 18, 36, 54, 86]
# ground-state exceptions to aufbau: the occupations that differ (shell -> electrons)
EXCEPT = {"Cr": {(4, 0): 1, (3, 2): 5}, "Cu": {(4, 0): 1, (3, 2): 10}, "Nb": {(5, 0): 1, (4, 2): 4},
          "Mo": {(5, 0): 1, (4, 2): 5}, "Ru": {(5, 0): 1, (4, 2): 7}, "Rh": {(5, 0): 1, (4, 2): 8},
          "Pd": {(5, 0): 0, (4, 2): 10}, "Ag": {(5, 0): 1, (4, 2): 10}, "Pt": {(6, 0): 1, (5, 2): 9},
          "Au": {(6, 0): 1, (5, 2): 10}, "La": {(4, 3): 0, (5, 2): 1}, "Ce": {(4, 3): 1, (5, 2): 1},
          "Gd": {(4, 3): 7, (5, 2): 1}, "Ac": {(5, 3): 0, (6, 2): 1}, "Th": {(5, 3): 0, (6, 2): 2},
          "Pa": {(5, 3): 2, (6, 2): 1}, "U": {(5, 3): 3, (6, 2): 1}, "Np": {(5, 3): 4, (6, 2): 1},
          "Cm": {(5, 3): 7, (6, 2): 1}}
NSTAR = {1: 1.0, 2: 2.0, 3: 3.0, 4: 3.7, 5: 4.0, 6: 4.2, 7: 4.3}

_STO = None


def sto_table():
    global _STO
    if _STO is None:
        with open(os.path.join(HERE, "sto_ng.json")) as f:
            _STO = json.load(f)
    return _STO


# ===================================================================== atoms
def configuration(sym):
    """Ground-state occupations {(n, l): electrons}."""
    Z = Z_OF[sym]
    occ, left = {}, Z
    for n, l in AUFBAU:
        if left <= 0:
            break
        k = min(left, 2 * (2 * l + 1))
        occ[(n, l)] = k
        left -= k
    for sh, k in EXCEPT.get(sym, {}).items():
        occ[sh] = k
    tot = sum(occ.values())                            # exceptions move electrons between shells
    if tot != Z:
        last = max((s for s in occ if s[1] == 0), key=lambda s: s[0])
        occ[last] += Z - tot
    return {s: k for s, k in occ.items() if k > 0}


def valence(sym, occ=None):
    """Shells outside the preceding noble-gas core, without filled d10 / f14 sub-shells below the valence
    s,p shell (e.g. Ga: 4s2 4p1; Mo: 4d5 5s1; U: 5f3 6d1 7s2)."""
    occ = occ or configuration(sym)
    Z = Z_OF[sym]
    core = max(z for z in NOBLE if z < Z) if Z > 2 else 0
    shells = sorted(occ, key=AUFBAU.index)
    n_core, out = 0, {}
    for s in shells:
        if n_core < core:
            n_core += occ[s]
            continue
        out[s] = occ[s]
    nmax = max(n for n, l in out)
    has_p = (nmax, 1) in out
    for (n, l) in list(out):
        full = out[(n, l)] == 2 * (2 * l + 1)
        if l == 2 and full and has_p:
            del out[(n, l)]
        if l == 3 and full and n < nmax - 1:
            del out[(n, l)]
    return out


def slater_zeta(sym, shell, occ=None):
    """Slater's-rules exponent zeta = (Z - s) / n* for one shell. For n >= 4 the orbital keeps the integer
    power r^(n-1) (what STO-nG fits), so zeta is scaled by (n - 1) / (n* - 1) to keep the radial maximum of
    r^(n*-1) e^(-zeta r) where Slater put it."""
    occ = occ or configuration(sym)
    Z = Z_OF[sym]
    n, l = shell

    def grp(s):
        return (s[0], 0 if s[1] < 2 else s[1] - 1)
    g = grp(shell)
    s_ = 0.0
    for t, k in occ.items():
        gt = grp(t)
        if gt == g:
            s_ += (k - (1 if t == shell else 0)) * (0.30 if g == (1, 0) else 0.35)
        elif gt < g:
            if l >= 2:
                s_ += k
            elif gt[0] == n - 1:
                s_ += 0.85 * k
            elif gt[0] < n - 1:
                s_ += k
            else:                                       # (n-1)d / (n-2)f of the same n group: 1.0 below sp
                s_ += k if gt[0] < n else 0.85 * k
    z = max(Z - s_, 0.5) / NSTAR[n]
    return z * (n - 1) / (NSTAR[n] - 1) if n >= 4 else z


# ===================================================================== radial functions
R_GRID = np.exp(np.linspace(np.log(1e-4), np.log(40.0), 900))     # bohr
_DX = np.log(R_GRID[1] / R_GRID[0])
W_GRID = R_GRID ** 3 * _DX                                          # r^2 dr on the log grid


def _norm(R):
    return R / math.sqrt(max(np.sum(R * R * W_GRID), 1e-300))


def slater_radial(n, zeta):
    return _norm(R_GRID ** (n - 1) * np.exp(-zeta * R_GRID))


def gto_radial(l, exps, coefs, primitive_norm=True):
    """Contracted Gaussian r^l sum c_i N_i exp(-a_i r^2) (normalised primitives, as in basis files;
    primitive_norm=False: plain c_i), normalised."""
    a = np.asarray(exps, float); c = np.asarray(coefs, float)
    N = np.sqrt(2 * (2 * a) ** (l + 1.5) / math.gamma(l + 1.5)) if primitive_norm else np.ones_like(a)
    E = np.exp(-np.minimum(np.outer(R_GRID ** 2, a), 700))
    return _norm(R_GRID ** l * (E @ (c * N)))


class Basis:
    """name, and orbital(sym, (n, l)) -> (radial function on R_GRID, primitive exponents, how)."""
    name = "?"

    def orbital(self, sym, shell, occ):
        raise NotImplementedError

    def primitives(self, sym):
        """{l: [exponents]} actually present for the element (for the 'primitives' view)."""
        return {}


class STOnG(Basis):
    def __init__(self, ng):
        self.ng, self.name = ng, f"STO-{ng}G"

    def orbital(self, sym, shell, occ):
        n, l = shell
        z = slater_zeta(sym, shell, occ)
        t = sto_table()[f"{n}{l}{self.ng}"]
        a = np.asarray(t["a"]) * z * z
        return gto_radial(l, a, t["c"], primitive_norm=False), a, "fit"

    def primitives(self, sym):
        occ = configuration(sym)
        out = {}
        for (n, l) in occ:
            z = slater_zeta(sym, (n, l), occ)
            out.setdefault(l, []).extend((np.asarray(sto_table()[f"{n}{l}{self.ng}"]["a"]) * z * z).tolist())
        return out


class BSEBasis(Basis):
    """A basis in the Basis Set Exchange JSON format."""

    def __init__(self, data, name=None):
        self.data = data
        self.name = name or data.get("name", "basis")
        if builtin(self.name) is not None:                 # keep apart from the built-in STO-nG
            self.name += " (BSE)"
        self.elements = {SYMBOLS[int(z)]: v for z, v in data.get("elements", {}).items()}
        self._cache = {}

    @classmethod
    def load(cls, path):
        with open(path) as f:
            d = json.load(f)
        return cls(d, d.get("name") or os.path.splitext(os.path.basename(path))[0])

    def has(self, sym):
        return sym in self.elements and "electron_shells" in self.elements[sym]

    def ecp_electrons(self, sym):
        return int(self.elements.get(sym, {}).get("ecp_electrons", 0) or 0)

    def contractions(self, sym):
        """{l: [(radial, exponents, nprim_used), ...]} in the order of the file."""
        if sym in self._cache:
            return self._cache[sym]
        out = {}
        for sh in self.elements[sym]["electron_shells"]:
            if sh.get("function_type", "gto").startswith("gto") is False:
                continue
            ams = sh["angular_momentum"]
            a = np.array([float(x) for x in sh["exponents"]])
            coefs = sh["coefficients"]
            for k, c in enumerate(coefs):
                l = ams[k] if len(ams) == len(coefs) else ams[0]
                c = np.array([float(x) for x in c])
                used = np.abs(c) > 0
                out.setdefault(l, []).append((gto_radial(l, a[used], c[used]), a[used], int(used.sum())))
        self._cache[sym] = out
        return out

    def primitives(self, sym):
        if not self.has(sym):
            return {}
        out = {}
        for sh in self.elements[sym]["electron_shells"]:
            for l in sh["angular_momentum"]:
                out.setdefault(l, []).extend(float(x) for x in sh["exponents"])
        return {l: sorted(set(v), reverse=True) for l, v in out.items()}

    def orbital(self, sym, shell, occ):
        n, l = shell
        ref = slater_radial(n, slater_zeta(sym, shell, occ))
        cons = self.contractions(sym).get(l, [])
        if not cons:
            return None, np.array([]), "missing"
        # a general contraction that already is this orbital (ANO, cc-pVXZ): best overlap with the
        # Slater reference among contracted (>= 3 primitive) functions
        best, ov = None, 0.0
        for R, a, m in cons:
            if m >= 3:
                o = abs(np.sum(R * ref * W_GRID))
                if o > ov:
                    best, ov = (R, a), o
        if best is not None and ov > 0.93:
            R = best[0]
            return (R if np.sum(R * ref * W_GRID) > 0 else -R), best[1], "contraction"
        # otherwise: least-squares projection of the Slater orbital onto the span of the basis
        B = np.stack([R for R, a, m in cons], 1)
        sw = np.sqrt(W_GRID)[:, None]
        c, *_ = np.linalg.lstsq(B * sw, ref * sw[:, 0], rcond=1e-10)
        R = B @ c
        return _norm(R) if np.any(R) else R, np.concatenate([a for _, a, _ in cons]), "projection"


def builtin(name):
    name = name.strip().upper()
    if name.startswith("STO-") and name.endswith("G") and name[4:-1].isdigit():
        return STOnG(max(1, min(6, int(name[4:-1]))))
    return None


def fetch_bse(name, elements, cache=CACHE):
    """Download a basis from the Basis Set Exchange (JSON) for the given element symbols; cached."""
    key = name.replace("*", "s").replace("/", "_").replace("+", "p")
    els = sorted(set(elements), key=lambda s: Z_OF[s])
    os.makedirs(cache, exist_ok=True)
    path = os.path.join(cache, f"{key}__{'-'.join(els)}.json")
    if not os.path.exists(path):
        url = BSE_URL.format(name=urllib.request.quote(name.lower()), elements=",".join(str(Z_OF[s]) for s in els))
        req = urllib.request.Request(url, headers={"User-Agent": "SKAL-Studio"})
        with urllib.request.urlopen(req, timeout=30) as r:
            data = r.read()
        json.loads(data)                                # raises if not JSON
        with open(path, "wb") as f:
            f.write(data)
    with open(path) as f:
        return BSEBasis(json.load(f), name)


# ===================================================================== density
def radial_density(sym, basis, which="valence"):
    """rho(r) on R_GRID (electrons / bohr^3, spherical average), and a note per shell."""
    occ = configuration(sym)
    shells = valence(sym, occ) if which == "valence" else dict(occ)
    if isinstance(basis, BSEBasis):
        if not basis.has(sym):
            raise KeyError(f"{basis.name} has no {sym}")
        if which != "valence" and basis.ecp_electrons(sym):
            # an ECP basis has no core functions: show what it describes
            core = basis.ecp_electrons(sym)
            for s in sorted(occ, key=AUFBAU.index):
                if core <= 0:
                    break
                take = min(core, shells.get(s, 0)); core -= take
                shells[s] -= take
            shells = {s: k for s, k in shells.items() if k > 0}
    rho = np.zeros_like(R_GRID)
    notes = []
    for sh, k in sorted(shells.items(), key=lambda t: AUFBAU.index(t[0])):
        R, a, how = basis.orbital(sym, sh, occ)
        label = f"{sh[0]}{LETTER[sh[1]]}{k:g}"
        if R is None:
            notes.append(label + " (no functions)")
            continue
        rho += k * R * R / (4 * math.pi)
        notes.append(label)
    return rho, notes


def nnls(A, b, iters=500):
    """Lawson-Hanson non-negative least squares (min |Ax - b|, x >= 0)."""
    m, n = A.shape
    x = np.zeros(n); P = np.zeros(n, bool)
    w = A.T @ (b - A @ x)
    for _ in range(iters):
        if P.all() or w[~P].max(initial=-np.inf) <= 1e-12 * max(np.abs(w).max(), 1e-300):
            break
        j = np.argmax(np.where(P, -np.inf, w)); P[j] = True
        while True:
            z = np.zeros(n)
            z[P] = np.linalg.lstsq(A[:, P], b, rcond=None)[0]
            if (z[P] > 0).all():
                x = z; break
            Q = P & (z <= 0)
            alpha = np.min(x[Q] / (x[Q] - z[Q] + 1e-300))
            x = x + alpha * (z - x)
            P &= x > 1e-14
            x[~P] = 0.0
        w = A.T @ (b - A @ x)
    return x


def fit_density(rho, alphas):
    """Weights (electrons) of unit-integral Gaussians (alpha/pi)^1.5 exp(-alpha r^2) fitting rho(r)."""
    G = (alphas / math.pi) ** 1.5 * np.exp(-np.minimum(np.outer(R_GRID ** 2, alphas), 700))
    wt = np.sqrt(W_GRID * R_GRID)                       # emphasise where the electrons are (r^3 dr)
    return nnls(G * wt[:, None], rho * wt)


def alpha_grid(which):
    return np.geomspace(0.025, 40.0, 16) if which == "valence" else np.geomspace(0.025, 5.0e4, 26)


_DENS = {}


def atom_splats(sym, basis, which="valence"):
    """[(weight electrons, alpha bohr^-2)] and notes for one element; cached per basis."""
    key = (sym, basis.name, which)
    if key not in _DENS:
        rho, notes = radial_density(sym, basis, which)
        al = alpha_grid(which)
        w = fit_density(rho, al)
        keep = w > 1e-4 * max(w.sum(), 1e-12)
        nel = float(np.sum(rho * 4 * math.pi * W_GRID))
        w = w * (nel / max(w[keep].sum(), 1e-12))      # positive Gaussians cannot make a hollow shell: keep the count
        _DENS[key] = (list(zip(w[keep], al[keep])), notes)
    return _DENS[key]


def radial_profile(sym, basis, which="valence"):
    """r (angstrom), 4 pi r^2 rho (electrons / bohr): for a plot comparing bases."""
    rho, _ = radial_density(sym, basis, which)
    return R_GRID * BOHR, 4 * math.pi * R_GRID ** 2 * rho


# ===================================================================== splats and isosurfaces
HEAT = np.array([[0.10, 0.10, 0.35], [0.25, 0.30, 0.85], [0.20, 0.75, 0.90], [0.95, 0.85, 0.30],
                 [1.00, 0.45, 0.10], [1.00, 0.95, 0.85]])


def heat(t):
    t = np.clip(t, 0, 1) * (len(HEAT) - 1)
    i = np.minimum(t.astype(int), len(HEAT) - 2); f = (t - i)[:, None]
    return HEAT[i] * (1 - f) + HEAT[i + 1] * f


def density_scene(st, basis, which="valence", kappa=1.0, colour="element", repeat=(1, 1), resolve=None):
    """splat.Scene of the promolecule density: one isotropic splat per fitted Gaussian.
    Emission-absorption: a splat's opacity through its centre is 1 - exp(-kappa * column^0.6), column = the
    projected density w alpha / pi (electrons / bohr^2); the 0.6 power is a tone curve that keeps the dense
    cores from saturating. resolve(sym) -> basis may substitute a basis for elements the chosen one lacks.
    Returns (scene, notes {sym: text})."""
    from . import splat
    sym, xyz = list(st.symbols), st.xyz
    shifts = [np.zeros(3)]
    if st.lattice is not None and tuple(repeat) != (1, 1):
        shifts = [i * st.lattice[0] + j * st.lattice[1] for i in range(repeat[0]) for j in range(repeat[1])]
    per, notes = {}, {}
    for s_ in set(sym):
        b = basis if (not isinstance(basis, BSEBasis) or basis.has(s_)) else (resolve(s_) if resolve else None)
        if b is None:
            raise KeyError(f"{basis.name} has no {s_}")
        g, nt = atom_splats(s_, b, which)
        per[s_] = g
        notes[s_] = (b.name + ": " if b is not basis else "") + " ".join(nt)
    cent, sig2, rgb, op, idx = [], [], [], [], []
    for sh in shifts:
        for i, (s_, x) in enumerate(zip(sym, xyz)):
            base = splat.hex_rgb(splat.RGB.get(s_, "#909090"))
            for w, a in sorted(per[s_], key=lambda t: t[1]):       # diffuse first: drawn under the core
                col = w * a / math.pi
                cent.append(x + sh); sig2.append(BOHR ** 2 / (2 * a)); idx.append(i)
                op.append(min(1 - math.exp(-kappa * col ** 0.6), 0.97))
                rgb.append(0.35 + 0.65 * base if colour == "element" else None)
                if colour != "element":
                    rgb[-1] = float(np.log10(w * (a / math.pi) ** 1.5 + 1e-6))
    n = len(cent)
    if colour != "element":
        v = np.array(rgb, float)
        RGBA = heat((v + 3.0) / 4.0)                    # 1e-3 .. 10 e/bohr^3 peak density
    else:
        RGBA = np.array(rgb, float)
    X = np.array(cent)
    S = sym * len(shifts)
    sc = splat.Scene(X, np.array(sig2)[:, None, None] * np.eye(3), RGBA, np.array(op), np.full(n, 0.15),
                     np.array(idx), np.concatenate([xyz + s for s in shifts]), S)
    return sc, notes


def isosurface_image(st, basis, cam, W, H, which="valence", levels=((0.004, 0.33), (0.06, 1.0)),
                     bg=(0.1, 0.1, 0.12), resolve=None, light=None, half=None):
    """Orthographic ray cast of the exact promolecule density rho = sum_atoms rho_A(|r - R_A|) (the basis
    radial density, not the splat fit) through the current camera view: an outer translucent and an inner
    opaque isosurface (levels in electrons / bohr^3), coloured by the atom that dominates there."""
    from . import splat
    light = splat.LIGHT if light is None else light
    half = splat.HALF if half is None else half
    r, u, f = cam.basis(); R = np.stack([r, -u, f])
    P = (st.xyz - cam.target) @ R.T / BOHR
    s = 2 * cam.dist * math.tan(math.radians(cam.fov / 2)) / BOHR / H          # bohr per pixel
    dz = max(s * 2.0, 0.08)
    z0 = P[:, 2].min() - 7.0
    nz = int((np.ptp(P[:, 2]) + 14.0) / dz) + 2
    xs = (np.arange(W) - W / 2 + 0.5) * s; ys = (np.arange(H) - H / 2 + 0.5) * s
    zs = z0 + np.arange(nz) * dz
    rho = np.zeros((nz, H, W), np.float32)
    best = np.zeros((nz, H, W), np.float32); owner = np.full((nz, H, W), -1, np.int32)
    tab = {}
    for s_ in set(st.symbols):
        b = basis if (not isinstance(basis, BSEBasis) or basis.has(s_)) else resolve(s_)
        tab[s_] = np.log(np.maximum(radial_density(s_, b, which)[0], 1e-30))
    lr = np.log(R_GRID)
    cut = 8.0                                                                  # bohr
    for i, (s_, p) in enumerate(zip(st.symbols, P)):
        i0, i1 = np.searchsorted(xs, p[0] - cut), np.searchsorted(xs, p[0] + cut)
        j0, j1 = np.searchsorted(ys, p[1] - cut), np.searchsorted(ys, p[1] + cut)
        k0, k1 = np.searchsorted(zs, p[2] - cut), np.searchsorted(zs, p[2] + cut)
        if i0 >= i1 or j0 >= j1 or k0 >= k1:
            continue
        d2 = ((zs[k0:k1, None, None] - p[2]) ** 2 + (ys[None, j0:j1, None] - p[1]) ** 2
              + (xs[None, None, i0:i1] - p[0]) ** 2)
        d = np.exp(np.interp(0.5 * np.log(np.maximum(d2, 1e-8)), lr, tab[s_])).astype(np.float32)
        rho[k0:k1, j0:j1, i0:i1] += d
        b_ = best[k0:k1, j0:j1, i0:i1]; o_ = owner[k0:k1, j0:j1, i0:i1]
        m = d > b_; b_[m] = d[m]; o_[m] = i
    del best
    img = np.empty((H, W, 3)); img[:] = bg

    def grad(kk, jj, ii):
        k1, k0 = np.minimum(kk + 1, nz - 1), np.maximum(kk - 1, 0)
        j1, j0 = np.minimum(jj + 1, H - 1), np.maximum(jj - 1, 0)
        i1, i0 = np.minimum(ii + 1, W - 1), np.maximum(ii - 1, 0)
        return ((rho[kk, jj, i1] - rho[kk, jj, i0]) / ((i1 - i0) * s + 1e-9),
                (rho[kk, j1, ii] - rho[kk, j0, ii]) / ((j1 - j0) * s + 1e-9),
                (rho[k1, jj, ii] - rho[k0, jj, ii]) / ((k1 - k0) * dz + 1e-9))
    layers = []
    for lev, alpha in levels:
        above = rho >= lev
        hit = above.any(0)
        k = np.argmax(above, 0)
        jj, ii = np.nonzero(hit); kk = k[jj, ii]
        gx, gy, gz = grad(kk, jj, ii)
        n = -np.stack([gx, gy, -gz], 1)                 # outward normal; z towards the viewer
        n /= np.linalg.norm(n, axis=1)[:, None] + 1e-12
        lam = np.clip(n @ light, 0, 1); spec = np.clip(n @ half, 0, 1) ** 36
        own = owner[kk, jj, ii]
        pal = {s_: 0.25 + 0.75 * splat.hex_rgb(splat.RGB.get(s_, "#909090")) for s_ in set(st.symbols)}
        base = np.array([pal[st.symbols[o]] if o >= 0 else (0.7, 0.7, 0.7) for o in own]).reshape(-1, 3)
        col = np.clip(base * (0.28 + 0.8 * lam)[:, None] + 0.45 * spec[:, None], 0, 1)
        rim = np.clip(1 - np.abs(n[:, 2]), 0, 1) ** 2
        layers.append((jj, ii, col, alpha, rim))
    for jj, ii, col, alpha, rim in reversed(layers):
        a = np.clip(alpha + 0.45 * rim * (alpha < 1), 0, 1)[:, None]
        img[jj, ii] = img[jj, ii] * (1 - a) + col * a
    return (np.clip(img, 0, 1) * 255 + 0.5).astype(np.uint8)
