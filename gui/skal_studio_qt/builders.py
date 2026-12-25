"""Structure builders: TMD monolayers and commensurate (twisted) heterobilayers, 60-degree hexagonal cells
(same conventions as mos2.gen: metal on site A = (0,0), chalcogens on B = (1/3,1/3))."""
import numpy as np
from .formats import Structure

A1, A2 = np.array([1.0, 0.0]), np.array([0.5, np.sqrt(3) / 2])
SITE_B = np.array([1 / 3, 1 / 3])
TMD = {  # metal, chalcogen: lattice constant (A), X-X height (A)
    ("Mo", "S"): (3.16, 3.13), ("Mo", "Se"): (3.29, 3.34), ("W", "S"): (3.153, 3.14), ("W", "Se"): (3.28, 3.34),
    ("Mo", "Te"): (3.52, 3.60), ("W", "Te"): (3.55, 3.60),
}


def monolayer(metal, chalc, a=None, h=None, vacuum=20.0):
    a0, h0 = TMD.get((metal, chalc), (3.2, 3.2))
    a = a or a0; h = h or h0
    lat = np.array([[a, 0, 0], [a / 2, a * np.sqrt(3) / 2, 0], [0, 0, vacuum]])
    s = (lat[0] + lat[1]) / 3
    xyz = [[0, 0, 0], [s[0], s[1], h / 2], [s[0], s[1], -h / 2]]
    return Structure([metal, chalc, chalc], xyz, lat)


def _vec(i, j, a):
    return a * (i * A1 + j * A2)


def _rot(t):
    return np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])


def wrap_twist(th):
    """A TMD layer is 3-fold symmetric: the twist is defined mod 120 deg; returned in (-60, 60]."""
    t = (th + 60) % 120 - 60
    return 60.0 if abs(t + 60) < 1e-9 else t


def kind(th):
    return f"R{th:+.2f}" if abs(th) <= 30 else f"H{th - np.sign(th) * 60:+.2f}"


def search(ab, at, max_atoms=600, max_strain=0.5):
    """Coincidence cells: list of dicts (atoms, twist, type, partner, strain %, ij, kl)."""
    out, seen = [], set()
    nmax = int(np.sqrt(max_atoms / 3)) + 2
    cands = []
    for i in range(nmax):
        for j in range(nmax):
            if (i, j) == (0, 0):
                continue
            Nb = i * i + i * j + j * j
            Va = _vec(i, j, ab)
            for k in range(nmax):
                for l in range(nmax):
                    if (k, l) == (0, 0):
                        continue
                    Nt = k * k + k * l + l * l
                    n = 3 * (Nb + Nt)
                    if n > max_atoms:
                        continue
                    Vb = _vec(k, l, at)
                    strain = np.linalg.norm(Va) / np.linalg.norm(Vb) - 1
                    if abs(strain) * 100 > max_strain:
                        continue
                    th = wrap_twist(np.degrees(np.arctan2(Va[1], Va[0]) - np.arctan2(Vb[1], Vb[0])))
                    cands.append((n, abs(strain), th, 100 * strain, (i, j), (k, l)))
    for n, _, th, st, ij, kl in sorted(cands):
        tp = wrap_twist(th + 60)
        key = (n, tuple(sorted((round(abs(th), 2), round(abs(tp), 2)))))
        if key in seen:
            continue
        seen.add(key)
        out.append(dict(atoms=n, twist=th, type=kind(th), partner=kind(tp), strain=st, ij=ij, kl=kl))
    return out


def _fill(V1, V2, prim, n_expect):
    M = np.array([V1, V2]); Minv = np.linalg.inv(M)
    R = int(np.ceil((np.linalg.norm(V1) + np.linalg.norm(V2)) / np.min(np.linalg.norm(prim, axis=1)))) + 2
    pts = []
    for m in range(-R, R + 1):
        for n in range(-R, R + 1):
            p = m * prim[0] + n * prim[1]
            f = p @ Minv
            if np.all(f > -1e-9) and np.all(f < 1 - 1e-9):
                pts.append(p)
    pts = np.array(pts)
    if len(pts) != n_expect:
        raise RuntimeError(f"cell filling found {len(pts)} points, expected {n_expect}")
    return pts


def twisted(bottom, top, ab, at, ij, kl, h60=False, hb=3.13, ht=3.34, gap=3.2, vacuum=20.0):
    """Commensurate bilayer from bottom vector (i,j) and top vector (k,l); h60 adds 60 deg (H-type partner).
    Returns (Structure, twist in deg, strain %, {'bottom': (frac k, label), 'top': ...})."""
    (i, j), (k, l) = ij, kl
    V1 = _vec(i, j, ab); V2 = _rot(np.pi / 3) @ V1
    Vb = _vec(k, l, at)
    th = np.arctan2(V1[1], V1[0]) - np.arctan2(Vb[1], Vb[0]) + (np.pi / 3 if h60 else 0.0)
    s = np.linalg.norm(V1) / np.linalg.norm(Vb)
    Rt = _rot(th) * s
    primb = ab * np.array([A1, A2]); primt = (at * np.array([A1, A2])) @ Rt.T
    Nb, Nt = i * i + i * j + j * j, k * k + k * l + l * l
    pb, pt = _fill(V1, V2, primb, Nb), _fill(V1, V2, primt, Nt)
    xb, xt = SITE_B @ primb, SITE_B @ primt
    zt = hb / 2 + gap + ht / 2
    Minv = np.linalg.inv(np.array([V1, V2]))
    wrap = lambda p: (p @ Minv % 1.0) @ np.array([V1, V2])
    syms, xyz = [], []
    for p in pb:
        syms.append(bottom[0]); xyz.append([*wrap(p), 0.0])
        q = wrap(p + xb)
        syms += [bottom[1], bottom[1]]; xyz += [[*q, hb / 2], [*q, -hb / 2]]
    for p in pt:
        syms.append(top[0]); xyz.append([*wrap(p), zt])
        q = wrap(p + xt)
        syms += [top[1], top[1]]; xyz += [[*q, zt + ht / 2], [*q, zt - ht / 2]]
    lat = np.array([[*V1, 0], [*V2, 0], [0, 0, zt + ht / 2 + hb / 2 + vacuum]])

    def fold(prim):
        rec = 2 * np.pi * np.linalg.inv(prim).T
        Kc = np.array([1 / 3, -1 / 3]) @ rec
        f = (np.array([V1, V2]) @ Kc) / (2 * np.pi) % 1.0
        f[np.abs(f - 1) < 1e-6] = 0.0
        f[np.abs(f) < 1e-9] = 0.0
        for lab, ref in (("Gamma_s", (0, 0)), ("K_s", (1 / 3, 2 / 3)), ("K'_s", (2 / 3, 1 / 3))):
            if np.allclose(f, ref, atol=1e-6):
                return f, lab
        return f, "general point"
    return (Structure(syms, xyz, lat), wrap_twist(np.degrees(th)), 100 * (s - 1),
            {"bottom": fold(primb), "top": fold(primt)})
