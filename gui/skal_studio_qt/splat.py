"""Gaussian-splatting renderer for atomic structures.

Every atom is a 3D Gaussian (isotropic, width from its radius); every bond is a short chain of elongated
(anisotropic) Gaussians. Rendering follows 3D Gaussian splatting (Kerbl et al. 2023): each Gaussian is
projected to a 2D Gaussian with the EWA Jacobian, Sigma2 = J W Sigma W^T J^T, the splats are sorted by depth
and alpha-composited back to front, alpha = opacity * exp(-1/2 d^T Sigma2^-1 d).

Two styles: "soft" draws the Gaussians themselves (fuzzy, translucent, sorted and blended); "solid"
(default) draws each atom Gaussian as its opaque, lit 2-sigma ellipsoid and each bond as two capsules,
with a depth buffer, so atoms and bonds intersect correctly (ball and stick).

The projection and sorting run in numpy (shared by both back ends); the per-pixel work runs either
on the GPU (OpenGL 3.3/4.1 core, GLSplatRenderer, needs PyOpenGL) or on the CPU (cpu_render).
"""
import numpy as np

# radii (angstrom) used for bonding (tuned so TMD metal-metal and chalcogen-chalcogen pairs are not bonded)
BOND_R = {"H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Si": 1.11, "P": 1.07, "S": 1.05,
          "Cl": 1.02, "Se": 1.20, "Br": 1.20, "Te": 1.38, "I": 1.39, "Mo": 1.30, "W": 1.30, "Cr": 1.25,
          "Nb": 1.35, "Ta": 1.35, "Ti": 1.25, "V": 1.25, "Hf": 1.40, "Zr": 1.40, "Re": 1.30, "Pt": 1.30,
          "Pd": 1.30, "Ga": 1.22, "In": 1.42, "Sn": 1.39, "Bi": 1.48, "U": 1.50, "Th": 1.55}
SIZE_R = {"H": 0.55, "C": 0.85, "N": 0.82, "O": 0.80, "S": 1.05, "Se": 1.18, "Te": 1.35, "Mo": 1.40,
          "W": 1.42, "Cr": 1.30, "Nb": 1.42, "Ta": 1.42, "U": 1.55}
RGB = {"H": "#e8e8e8", "B": "#f0a0a0", "C": "#505050", "N": "#3b62d6", "O": "#e0413a", "F": "#8fe07a",
       "Si": "#d8be8a", "P": "#ff8a2a", "S": "#f2c53d", "Cl": "#3fd04a", "Se": "#e8862c", "Br": "#a5292a",
       "Te": "#b07a4c", "I": "#8a2c9c", "Mo": "#8f6cc4", "W": "#4f86b8", "Cr": "#8a99c7", "Nb": "#73c2c9",
       "Ta": "#4da6ff", "Ti": "#bfc2c7", "V": "#a6a6ab", "U": "#2a8ff0", "Th": "#00baff"}
LAYER_RGB = ["#3b7dd8", "#e0663a", "#36a26b", "#b04fc4", "#c9a227", "#555555"]


def hex_rgb(h):
    h = h.lstrip("#")
    return np.array([int(h[i:i + 2], 16) / 255 for i in (0, 2, 4)])


# ===================================================================== scene
class Scene:
    """Gaussians: centres (N,3), covariances (N,3,3), colours (N,3), opacity (N,), shading strength (N,),
    atom index (N,) (-1 for bond pieces), and the atoms they came from."""

    def __init__(self, centres, cov, rgb, opacity, shade, atom, atom_xyz, atom_sym, cyl=None):
        self.centres, self.cov, self.rgb, self.opacity, self.shade, self.atom = centres, cov, rgb, opacity, shade, atom
        self.atom_xyz, self.atom_sym = atom_xyz, atom_sym
        # solid style: bonds as capsules (half-bonds), dict(a=(M,3), b=(M,3), r=(M,), rgb=(M,3))
        self.cyl = cyl

    @property
    def n(self):
        return len(self.centres)

    def bounds(self):
        lo, hi = self.atom_xyz.min(0), self.atom_xyz.max(0)
        return 0.5 * (lo + hi), max(np.linalg.norm(hi - lo) / 2, 2.0)


def bonds(xyz, sym, factor=1.15):
    """Pairs (i<j) with |ri - rj| < factor (R_i + R_j). Cell-list search, no periodic images."""
    r = np.array([BOND_R.get(s, 1.2) for s in sym])
    cut = factor * 2 * r.max()
    try:
        from scipy.spatial import cKDTree
        pairs = cKDTree(xyz).query_pairs(cut, output_type="ndarray")
    except ImportError:
        cell = np.floor((xyz - xyz.min(0)) / cut).astype(int)
        buckets = {}
        for i, c in enumerate(map(tuple, cell)):
            buckets.setdefault(c, []).append(i)
        out = []
        offs = [(a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)]
        for c, idx in buckets.items():
            idx = np.array(idx)
            nb = np.concatenate([buckets.get((c[0] + a, c[1] + b, c[2] + d), []) for a, b, d in offs]).astype(int)
            I, J = np.meshgrid(idx, nb, indexing="ij")
            m = I < J
            out.append(np.stack([I[m], J[m]], 1))
        pairs = np.concatenate(out) if out else np.zeros((0, 2), int)
    if len(pairs) == 0:
        return np.zeros((0, 2), int)
    d = np.linalg.norm(xyz[pairs[:, 0]] - xyz[pairs[:, 1]], axis=1)
    ok = d < factor * (r[pairs[:, 0]] + r[pairs[:, 1]])
    return pairs[ok]


def build_scene(st, atom_scale=1.0, show_bonds=True, repeat=(1, 1), colour_by="element", values=None,
                opacity=1.0, bond_radius=0.11, layer_gap=2.5, solid=False):
    """Gaussians for a formats.Structure. colour_by: 'element', 'layer' or 'value' (values: one per atom,
    shown with a diverging map, e.g. the weight of a band-edge state on each atom)."""
    xyz, sym = st.xyz, list(st.symbols)
    nat = len(sym)
    if colour_by == "layer":
        lay = st.layers(layer_gap)
        base = np.array([hex_rgb(LAYER_RGB[l % len(LAYER_RGB)]) for l in lay])
        light = {s: 0.0 for s in sym}
        # chalcogens lighter than metals within a layer
        size = np.array([SIZE_R.get(s, 1.0) for s in sym])
        base = np.where((size < size.max() - 0.1)[:, None], 0.55 * base + 0.45, base)
    elif colour_by == "value" and values is not None:
        v = np.asarray(values, float)
        vmax = np.abs(v).max() or 1.0
        t = np.clip(v / vmax, -1, 1)[:, None]
        red, blue, grey = hex_rgb("#c0392b"), hex_rgb("#2a64a8"), np.array([0.85, 0.85, 0.85])
        base = np.where(t >= 0, grey + t * (red - grey), grey - t * (blue - grey))
    else:
        base = np.array([hex_rgb(RGB.get(s, "#909090")) for s in sym])
    # periodic repetition in the plane
    shifts = [np.zeros(3)]
    if st.lattice is not None and tuple(repeat) != (1, 1):
        shifts = [i * st.lattice[0] + j * st.lattice[1] for i in range(repeat[0]) for j in range(repeat[1])]
    X = np.concatenate([xyz + s for s in shifts])
    S = sym * len(shifts)
    C = np.tile(base, (len(shifts), 1))
    A = np.tile(np.arange(nat), len(shifts))
    # soft: Gaussian width; solid: the 2-sigma surface becomes a ball of 0.44 x the size radius (ball and stick)
    sig = atom_scale * (0.22 if solid else 0.36) * np.array([SIZE_R.get(s, 1.0) for s in S])
    cent, cov, rgb, op, sh, idx = [X], [sig[:, None, None] ** 2 * np.eye(3)], [C], [np.full(len(X), opacity)], \
        [np.ones(len(X))], [A]
    cyl = None
    if show_bonds and solid:                           # solid: two capsules per bond, one per atom colour
        P = bonds(X, S)
        if len(P):
            a, b = X[P[:, 0]], X[P[:, 1]]
            m = 0.5 * (a + b)
            cyl = dict(a=np.concatenate([a, m]), b=np.concatenate([m, b]),
                       r=np.full(2 * len(P), 1.45 * bond_radius),
                       rgb=0.9 * np.concatenate([C[P[:, 0]], C[P[:, 1]]]))
    elif show_bonds:
        P = bonds(X, S)
        if len(P):
            a, b = X[P[:, 0]], X[P[:, 1]]
            L = np.linalg.norm(b - a, axis=1)
            nseg = 4
            u = (b - a) / L[:, None]
            sl = (L / nseg) * 0.62                         # overlapping pieces give a smooth stick
            uu = u[:, :, None] * u[:, None, :]
            cv = sl[:, None, None] ** 2 * uu + bond_radius ** 2 * (np.eye(3) - uu)
            for k in range(nseg):
                t = (k + 0.5) / nseg
                cent.append(a + t * (b - a))
                cov.append(cv)
                rgb.append(0.85 * (C[P[:, 0]] if t < 0.5 else C[P[:, 1]]))
                op.append(np.full(len(P), 0.95 * opacity))
                sh.append(np.full(len(P), 0.6))
                idx.append(np.full(len(P), -1))
    return Scene(np.concatenate(cent), np.concatenate(cov), np.concatenate(rgb), np.concatenate(op),
                 np.concatenate(sh), np.concatenate(idx), X, S, cyl)


# ===================================================================== camera
class Camera:
    """Orbit camera around a target. yaw/pitch in degrees; z of the structure is 'up' at pitch 0."""

    def __init__(self):
        self.target = np.zeros(3)
        self.dist = 20.0
        self.yaw, self.pitch = -20.0, 50.0
        self.fov = 30.0
        self.ortho = False

    def fit(self, centre, radius):
        self.target = np.array(centre, float)
        self.dist = 0.95 * radius / np.tan(np.radians(self.fov / 2))

    def basis(self):
        y, p = np.radians(self.yaw), np.radians(self.pitch)
        f = -np.array([np.cos(p) * np.sin(y), -np.cos(p) * np.cos(y), np.sin(p)])   # from eye to target
        r = np.cross(f, [0.0, 0.0, 1.0]); r /= np.linalg.norm(r)       # pitch is kept inside +-89.9 deg
        u = np.cross(r, f)
        return r, u, f

    def eye(self):
        return self.target - self.basis()[2] * self.dist

    def orbit(self, dx, dy):
        self.yaw -= 0.4 * dx
        self.pitch = float(np.clip(self.pitch + 0.4 * dy, -89.9, 89.9))

    def pan(self, dx, dy, h):
        r, u, _ = self.basis()
        s = 2 * self.dist * np.tan(np.radians(self.fov / 2)) / max(h, 1)
        self.target = self.target - s * dx * r + s * dy * u

    def zoom(self, steps):
        self.dist *= 0.88 ** steps

    def preset(self, name):
        self.yaw, self.pitch = {"top": (0.0, 89.9), "side_a": (0.0, 0.0), "side_b": (90.0, 0.0),
                                "persp": (-20.0, 50.0)}[name]


# ===================================================================== projection
def project(scene, cam, w, h, lowpass=0.3):
    """2D splats, sorted far -> near. Returns dict of arrays (centre px, conic, radius px, colour, alpha, shade,
    sigma_e px, atom index, depth) for the visible splats."""
    r, u, f = cam.basis()
    W = np.stack([r, -u, f])                               # camera axes: x right, y down (screen), z forward
    p = (scene.centres - cam.eye()) @ W.T
    x, y, z = p[:, 0], p[:, 1], p[:, 2]
    fpx = 0.5 * h / np.tan(np.radians(cam.fov / 2))
    keep = z > 0.05 * cam.dist
    N = len(z)
    J = np.zeros((N, 2, 3))
    if cam.ortho:
        s = fpx / cam.dist
        cx, cy = w / 2 + s * x, h / 2 + s * y
        J[:, 0, 0] = s; J[:, 1, 1] = s
        keep = np.ones(N, bool)
    else:
        zz = np.where(keep, z, 1.0)
        cx, cy = w / 2 + fpx * x / zz, h / 2 + fpx * y / zz
        J[:, 0, 0] = fpx / zz; J[:, 0, 2] = -fpx * x / zz ** 2
        J[:, 1, 1] = fpx / zz; J[:, 1, 2] = -fpx * y / zz ** 2
    T = J @ W
    S2 = T @ scene.cov @ T.transpose(0, 2, 1)
    sz = np.sqrt(np.maximum(np.einsum("j,njk,k->n", W[2], scene.cov, W[2]), 1e-12))   # extent along the view
    a, b, c = S2[:, 0, 0] + lowpass, S2[:, 0, 1], S2[:, 1, 1] + lowpass
    det = a * c - b * b
    conic = np.stack([c / det, -b / det, a / det], 1)
    mid = 0.5 * (a + c)
    lmax = mid + np.sqrt(np.maximum(mid * mid - det, 0))
    rad = np.ceil(3 * np.sqrt(lmax))
    vis = keep & (cx + rad > 0) & (cx - rad < w) & (cy + rad > 0) & (cy - rad < h) & (det > 0)
    idx = np.nonzero(vis)[0]
    idx = idx[np.argsort(-z[idx], kind="stable")]           # far first
    out = dict(cx=cx[idx], cy=cy[idx], conic=conic[idx], rad=rad[idx], rgb=scene.rgb[idx],
               alpha=scene.opacity[idx], shade=scene.shade[idx], sige=det[idx] ** 0.25,
               atom=scene.atom[idx], depth=z[idx], sz=sz[idx])
    if scene.cyl is not None and len(scene.cyl["r"]):
        out = _append_capsules(out, scene.cyl, cam, W, w, h, fpx)
    return out


def _append_capsules(out, cyl, cam, W, w, h, fpx):
    """Capsules (solid bonds) as extra splats, flagged by shade = -1. Slots: conic = (ux, uy, half length px),
    sige = radius px, alpha = radius (Å, for the depth), depth/sz = depth at the middle / half depth change."""
    pa, pb = (cyl["a"] - cam.eye()) @ W.T, (cyl["b"] - cam.eye()) @ W.T
    def scr(p):
        if cam.ortho:
            s = fpx / cam.dist
            return w / 2 + s * p[:, 0], h / 2 + s * p[:, 1], np.full(len(p), s)
        zz = np.maximum(p[:, 2], 1e-3)
        return w / 2 + fpx * p[:, 0] / zz, h / 2 + fpx * p[:, 1] / zz, fpx / zz
    ax, ay, sa = scr(pa); bx, by, sb = scr(pb)
    keep = (pa[:, 2] > 0.05 * cam.dist) & (pb[:, 2] > 0.05 * cam.dist) if not cam.ortho else np.ones(len(ax), bool)
    mx, my = 0.5 * (ax + bx), 0.5 * (ay + by)
    vx, vy = bx - ax, by - ay
    L = np.hypot(vx, vy); ok = L > 1e-6
    ux = np.where(ok, vx / np.where(ok, L, 1), 1.0); uy = np.where(ok, vy / np.where(ok, L, 1), 0.0)
    rp = cyl["r"] * 0.5 * (sa + sb)
    rad = 0.5 * L + rp + 1
    vis = keep & (mx + rad > 0) & (mx - rad < w) & (my + rad > 0) & (my - rad < h)
    k = np.nonzero(vis)[0]
    zm = 0.5 * (pa[:, 2] + pb[:, 2]); dz = 0.5 * (pb[:, 2] - pa[:, 2])
    add = dict(cx=mx[k], cy=my[k], conic=np.stack([ux[k], uy[k], 0.5 * L[k]], 1), rad=rad[k], rgb=cyl["rgb"][k],
               alpha=cyl["r"][k], shade=np.full(len(k), -1.0), sige=rp[k], atom=np.full(len(k), -1),
               depth=zm[k], sz=dz[k])
    return {key: np.concatenate([out[key], add[key]]) for key in out}


def capsule_surface(dx, dy, ux, uy, half, rp, zm, dz, R):
    """inside mask, normal and depth of a capsule (segment of half length `half` px along (ux, uy), radius rp px)
    at screen offsets (dx, dy) from its middle"""
    t = dx * ux + dy * uy
    tc = np.clip(t, -half, half)
    ex, ey = dx - ux * tc, dy - uy * tc
    e = np.hypot(ex, ey)
    r = e / max(rp, 1e-6)
    inside = r < 1.0
    nz = np.sqrt(np.clip(1 - r * r, 0, 1))
    k = r / np.maximum(e, 1e-9)
    zaxis = zm + dz * (tc / max(half, 1e-6))
    return inside, ex * k, ey * k, nz, zaxis - R * nz


LIGHT = np.array([-0.45, -0.55, 0.70]); LIGHT = LIGHT / np.linalg.norm(LIGHT)   # screen space, y down, z to viewer
HALF = LIGHT + np.array([0, 0, 1.0]); HALF = HALF / np.linalg.norm(HALF)


def shade_rgb(rgb, dx, dy, sige, strength):
    """Pseudo-sphere lighting of a splat; dx, dy pixel offsets (arrays), returns shaded colour."""
    nx, ny = dx / (1.25 * sige), dy / (1.25 * sige)
    rr = nx * nx + ny * ny
    nz = np.sqrt(np.maximum(1.0 - rr, 0.0))
    inv = np.where(rr > 1.0, 1.0 / np.sqrt(np.maximum(rr, 1e-12)), 1.0)
    nx, ny = nx * inv, ny * inv
    lam = np.maximum(nx * LIGHT[0] + ny * LIGHT[1] + nz * LIGHT[2], 0.0)
    spec = np.maximum(nx * HALF[0] + ny * HALF[1] + nz * HALF[2], 0.0) ** 28
    k = 1.0 - strength + strength * (0.42 + 0.68 * lam)
    return np.clip(rgb * k[..., None] + (0.35 * strength * spec)[..., None], 0, 1)


# ===================================================================== CPU back end
SOLID_C = 2.0          # solid style: the surface is the 2-sigma ellipsoid of each Gaussian


def solid_shade(rgb, nx, ny, nz):
    """Lambert + Blinn-Phong on a real surface normal, with a slight darkening at the rim"""
    lam = np.maximum(nx * LIGHT[0] + ny * LIGHT[1] + nz * LIGHT[2], 0.0)
    spec = np.maximum(nx * HALF[0] + ny * HALF[1] + nz * HALF[2], 0.0) ** 40
    rim = 0.82 + 0.18 * np.minimum(nz * 2.5, 1.0)
    return np.clip(rgb * ((0.30 + 0.75 * lam) * rim)[..., None] + (0.45 * spec)[..., None], 0, 1)


def solid_normal(dx, dy, conic, q):
    """normal of the projected ellipsoid at screen offset (dx, dy) (orthographic approximation, exact for
    spheres): lateral part along the gradient of q, length sqrt(q)/c; z = sqrt(1 - q/c^2) towards the viewer"""
    A, B, C = conic
    gx, gy = A * dx + B * dy, B * dx + C * dy
    gn = np.sqrt(gx * gx + gy * gy) + 1e-12
    r = np.sqrt(np.clip(q, 0, None)) / SOLID_C
    nz = np.sqrt(np.clip(1.0 - r * r, 0, 1))
    return gx / gn * r, gy / gn * r, nz


def cpu_render(scene, cam, w, h, background=(1.0, 1.0, 1.0), proj=None, hardness=2.0, solid=False):
    """RGB uint8 image (h, w, 3). Soft style: alpha = o exp(-q^k / 2), k = hardness (1: plain Gaussian).
    Solid style: opaque, lit ellipsoids (2 sigma) with a depth buffer, so that atoms and bonds intersect
    correctly."""
    P = proj or project(scene, cam, w, h)
    img = np.empty((h, w, 3)); img[:] = background
    if solid:
        zb = np.full((h, w), np.inf)
        c2 = SOLID_C ** 2
        for i in range(len(P["cx"])):
            cx, cy, R = P["cx"][i], P["cy"][i], P["rad"][i]
            x0, x1 = int(max(cx - R, 0)), int(min(cx + R + 1, w))
            y0, y1 = int(max(cy - R, 0)), int(min(cy + R + 1, h))
            if x0 >= x1 or y0 >= y1:
                continue
            dx = np.broadcast_to(np.arange(x0, x1) + 0.5 - cx, (y1 - y0, x1 - x0))
            dy = np.broadcast_to((np.arange(y0, y1) + 0.5 - cy)[:, None], dx.shape)
            if P["shade"][i] < 0:                       # capsule (bond)
                ux, uy, half = P["conic"][i]
                inside, nx, ny, nz, zf = capsule_surface(dx, dy, ux, uy, half, P["sige"][i], P["depth"][i],
                                                         P["sz"][i], P["alpha"][i])
                m = inside & (zf < zb[y0:y1, x0:x1])
            else:
                A, B, C = P["conic"][i]
                q = A * dx * dx + 2 * B * dx * dy + C * dy * dy
                nx, ny, nz = solid_normal(dx, dy, P["conic"][i], q)
                zf = P["depth"][i] - SOLID_C * P["sz"][i] * nz
                m = (q < c2) & (zf < zb[y0:y1, x0:x1])
            if not m.any():
                continue
            col = solid_shade(P["rgb"][i], nx, ny, nz)
            img[y0:y1, x0:x1][m] = col[m]
            zb[y0:y1, x0:x1][m] = zf[m]
        return (np.clip(img, 0, 1) * 255 + 0.5).astype(np.uint8)
    for i in range(len(P["cx"])):
        cx, cy, R = P["cx"][i], P["cy"][i], P["rad"][i]
        x0, x1 = int(max(cx - R, 0)), int(min(cx + R + 1, w))
        y0, y1 = int(max(cy - R, 0)), int(min(cy + R + 1, h))
        if x0 >= x1 or y0 >= y1:
            continue
        dx = np.arange(x0, x1) + 0.5 - cx
        dy = (np.arange(y0, y1) + 0.5 - cy)[:, None]
        A, B, C = P["conic"][i]
        q = A * dx * dx + 2 * B * dx * dy + C * dy * dy
        al = P["alpha"][i] * np.exp(-0.5 * q ** hardness)
        al[q > 9.0] = 0.0
        al = np.minimum(al, 0.99)
        col = shade_rgb(P["rgb"][i], np.broadcast_to(dx, q.shape), np.broadcast_to(dy, q.shape), P["sige"][i], P["shade"][i])
        patch = img[y0:y1, x0:x1]
        patch *= (1 - al)[..., None]
        patch += al[..., None] * col
    return (np.clip(img, 0, 1) * 255 + 0.5).astype(np.uint8)


def pick(proj, px, py, nearest=False):
    """Atom index under pixel (front-most atom splat whose 2-sigma ellipse contains it), or None.
    nearest: of the splats hit, the atom whose centre is closest on screen (density clouds overlap)."""
    m = proj["atom"] >= 0
    if not m.any():
        return None
    dx, dy = px - proj["cx"][m], py - proj["cy"][m]
    cn = proj["conic"][m]
    q = cn[:, 0] * dx * dx + 2 * cn[:, 1] * dx * dy + cn[:, 2] * dy * dy
    hit = np.nonzero(q < 4.0)[0]
    if len(hit) == 0:
        return None
    if nearest:
        return int(proj["atom"][m][hit[np.argmin(dx[hit] ** 2 + dy[hit] ** 2)]])
    return int(proj["atom"][m][hit[-1]])                    # sorted far -> near: last is front-most


# ===================================================================== GPU back end (OpenGL, PyOpenGL)
VERT = """
layout(location = 0) in vec2 corner;
layout(location = 1) in vec3 centre_rad;
layout(location = 2) in vec3 conic;
layout(location = 3) in vec4 rgba;
layout(location = 4) in vec2 shade_sig;
layout(location = 5) in vec2 depth_sz;
uniform vec2 viewport;
out vec2 d;
flat out vec3 v_conic;
flat out vec4 v_rgba;
flat out vec2 v_shade;
flat out vec2 v_depth;
void main() {
    d = corner * centre_rad.z;
    vec2 px = centre_rad.xy + d;
    gl_Position = vec4(2.0 * px.x / viewport.x - 1.0, 1.0 - 2.0 * px.y / viewport.y, 0.0, 1.0);
    v_conic = conic; v_rgba = rgba; v_shade = shade_sig; v_depth = depth_sz;
}
"""
FRAG = """
in vec2 d;
flat in vec3 v_conic;
flat in vec4 v_rgba;
flat in vec2 v_shade;
flat in vec2 v_depth;
uniform vec3 light;
uniform vec3 halfv;
uniform float hardness;
uniform int solid;
uniform vec2 zrange;
out vec4 frag;
void main() {
    float q = v_conic.x * d.x * d.x + 2.0 * v_conic.y * d.x * d.y + v_conic.z * d.y * d.y;
    if (solid == 1) {                            // opaque lit ellipsoid (2 sigma), depth-tested
        const float C = 2.0;
        vec2 n2; float nz; float zf;
        if (v_shade.x < 0.0) {                   // capsule (bond): axis along conic.xy, half length conic.z px
            vec2 u = v_conic.xy; float hl = v_conic.z; float rp = v_shade.y;
            float t = dot(d, u);
            float tc = clamp(t, -hl, hl);
            vec2 e = d - u * tc;
            float r = length(e) / max(rp, 1e-6);
            if (r >= 1.0) discard;
            nz = sqrt(max(1.0 - r * r, 0.0));
            n2 = e / max(length(e), 1e-9) * r;
            zf = v_depth.x + v_depth.y * (tc / max(hl, 1e-6)) - v_rgba.a * nz;
        } else {                                 // atom: ellipsoid (2 sigma)
            if (q > C * C) discard;
            vec2 g = vec2(v_conic.x * d.x + v_conic.y * d.y, v_conic.y * d.x + v_conic.z * d.y);
            float r = sqrt(q) / C;
            n2 = g / (length(g) + 1e-12) * r;
            nz = sqrt(max(1.0 - r * r, 0.0));
            zf = v_depth.x - C * v_depth.y * nz;
        }
        vec3 n = vec3(n2, nz);
        float lam = max(dot(n, light), 0.0);
        float spec = pow(max(dot(n, halfv), 0.0), 40.0);
        float rim = 0.82 + 0.18 * min(nz * 2.5, 1.0);
        vec3 c = clamp(v_rgba.rgb * (0.30 + 0.75 * lam) * rim + 0.45 * spec, 0.0, 1.0);
        gl_FragDepth = clamp((zf - zrange.x) / (zrange.y - zrange.x), 0.0, 1.0);
        frag = vec4(c, 1.0);
        return;
    }
    gl_FragDepth = 0.5;
    if (q > 9.0) discard;
    float a = min(v_rgba.a * exp(-0.5 * pow(q, hardness)), 0.99);
    if (a < 1.0 / 255.0) discard;
    vec2 n2 = d / (1.25 * v_shade.y);
    float rr = dot(n2, n2);
    float nz = sqrt(max(1.0 - rr, 0.0));
    if (rr > 1.0) n2 = n2 / sqrt(rr);
    vec3 n = vec3(n2, nz);
    float lam = max(dot(n, light), 0.0);
    float spec = pow(max(dot(n, halfv), 0.0), 28.0);
    float s = v_shade.x;
    vec3 c = clamp(v_rgba.rgb * (1.0 - s + s * (0.42 + 0.68 * lam)) + 0.35 * s * spec, 0.0, 1.0);
    frag = vec4(c * a, a);                       // premultiplied, blended with (ONE, ONE_MINUS_SRC_ALPHA)
}
"""
CORNERS = np.array([[-1, -1], [1, -1], [1, 1], [-1, -1], [1, 1], [-1, 1]], np.float32)


def vertex_data(P):
    """Interleaved float32 array, 6 vertices per splat, 16 floats per vertex (matches VERT)."""
    n = len(P["cx"])
    per = np.empty((n, 14), np.float32)
    per[:, 0], per[:, 1], per[:, 2] = P["cx"], P["cy"], P["rad"]
    per[:, 3:6] = P["conic"]
    per[:, 6:9] = P["rgb"]; per[:, 9] = P["alpha"]
    per[:, 10], per[:, 11] = P["shade"], P["sige"]
    per[:, 12], per[:, 13] = P["depth"], P["sz"]
    out = np.empty((n, 6, 16), np.float32)
    out[:, :, 0:2] = CORNERS[None]
    out[:, :, 2:] = per[:, None, :]
    return out.reshape(-1, 16)


class GLSplatRenderer:
    """Draws projected splats into the currently bound framebuffer. Needs a current OpenGL >= 3.3 core context."""

    def __init__(self, glsl_version="330 core"):
        self.version = glsl_version
        self.prog = None

    def init(self):
        from OpenGL import GL
        self.GL = GL
        prog = GL.glCreateProgram()
        for src, kind in ((VERT, GL.GL_VERTEX_SHADER), (FRAG, GL.GL_FRAGMENT_SHADER)):
            sh = GL.glCreateShader(kind)
            GL.glShaderSource(sh, f"#version {self.version}\n" + src)
            GL.glCompileShader(sh)
            if not GL.glGetShaderiv(sh, GL.GL_COMPILE_STATUS):
                raise RuntimeError(GL.glGetShaderInfoLog(sh).decode())
            GL.glAttachShader(prog, sh)
        GL.glLinkProgram(prog)
        if not GL.glGetProgramiv(prog, GL.GL_LINK_STATUS):
            raise RuntimeError(GL.glGetProgramInfoLog(prog).decode())
        self.prog = prog
        self.vao = GL.glGenVertexArrays(1)
        self.vbo = GL.glGenBuffers(1)
        GL.glBindVertexArray(self.vao)
        GL.glBindBuffer(GL.GL_ARRAY_BUFFER, self.vbo)
        stride = 16 * 4
        for loc, size, off in ((0, 2, 0), (1, 3, 2), (2, 3, 5), (3, 4, 8), (4, 2, 12), (5, 2, 14)):
            GL.glEnableVertexAttribArray(loc)
            GL.glVertexAttribPointer(loc, size, GL.GL_FLOAT, False, stride, GL.ctypes.c_void_p(off * 4))
        GL.glBindVertexArray(0)
        self.u_view = GL.glGetUniformLocation(prog, "viewport")
        self.u_light = GL.glGetUniformLocation(prog, "light")
        self.u_half = GL.glGetUniformLocation(prog, "halfv")
        self.u_hard = GL.glGetUniformLocation(prog, "hardness")
        self.u_solid = GL.glGetUniformLocation(prog, "solid")
        self.u_zr = GL.glGetUniformLocation(prog, "zrange")

    def draw(self, P, w, h, background=(1.0, 1.0, 1.0), hardness=2.0, solid=False):
        GL = self.GL
        GL.glViewport(0, 0, int(w), int(h))
        GL.glClearColor(*background, 1.0)
        GL.glClearDepth(1.0)
        GL.glClear(GL.GL_COLOR_BUFFER_BIT | GL.GL_DEPTH_BUFFER_BIT)
        if solid:                                  # opaque surfaces, nearest wins
            GL.glEnable(GL.GL_DEPTH_TEST); GL.glDepthFunc(GL.GL_LESS); GL.glDepthMask(GL.GL_TRUE)
            GL.glDisable(GL.GL_BLEND)
        else:                                      # sorted, alpha-blended Gaussians
            GL.glDisable(GL.GL_DEPTH_TEST)
            GL.glEnable(GL.GL_BLEND)
            GL.glBlendFunc(GL.GL_ONE, GL.GL_ONE_MINUS_SRC_ALPHA)
        data = vertex_data(P)
        if len(data) == 0:
            return
        GL.glUseProgram(self.prog)
        GL.glUniform2f(self.u_view, float(w), float(h))
        GL.glUniform3f(self.u_light, *map(float, LIGHT))
        GL.glUniform3f(self.u_half, *map(float, HALF))
        GL.glUniform1f(self.u_hard, float(hardness))
        GL.glUniform1i(self.u_solid, 1 if solid else 0)
        if len(P["depth"]):
            ext = 3 * np.abs(P["sz"]) + 1.0
            z0 = float(np.min(P["depth"] - ext)); z1 = float(np.max(P["depth"] + ext))
        else:
            z0, z1 = 0.0, 1.0
        GL.glUniform2f(self.u_zr, z0, max(z1, z0 + 1e-3))
        GL.glBindVertexArray(self.vao)
        GL.glBindBuffer(GL.GL_ARRAY_BUFFER, self.vbo)
        GL.glBufferData(GL.GL_ARRAY_BUFFER, data.nbytes, data, GL.GL_STREAM_DRAW)
        GL.glDrawArrays(GL.GL_TRIANGLES, 0, len(data))
        GL.glBindVertexArray(0)
        GL.glUseProgram(0)
