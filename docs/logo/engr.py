"""SKAL horn in copper-plate engraving style: hatching that follows the form, line width = darkness.
Transparent background. Usage: python engr.py out.svg [--ink #2a231c] [--no-title]"""
import sys
import numpy as np

args = sys.argv[1:]
OUT = args[0] if args and not args[0].startswith("--") else "skal_engraving.svg"
INK = args[args.index("--ink") + 1] if "--ink" in args else "#2a231c"
TITLE = "--no-title" not in args
W, H = 1600, 1150
rng = np.random.default_rng(11)
out = []
P = lambda pts: " ".join(f"{x:.2f},{y:.2f}" for x, y in pts)

# ------------------------------------------------------------------ geometry
B0, B1, B2, B3 = map(np.array, ([330.0, 430.0], [720.0, 690.0], [1160.0, 650.0], [1330.0, 300.0]))
def curve(s):
    s = np.asarray(s, float)[..., None]
    return (1 - s) ** 3 * B0 + 3 * (1 - s) ** 2 * s * B1 + 3 * (1 - s) * s ** 2 * B2 + s ** 3 * B3
def tangent(s):
    s = np.asarray(s, float)[..., None]
    t = 3 * (1 - s) ** 2 * (B1 - B0) + 6 * (1 - s) * s * (B2 - B1) + 3 * s ** 2 * (B3 - B2)
    return t / np.linalg.norm(t, axis=-1, keepdims=True)
def normal(s):
    t = tangent(s)
    return np.stack([-t[..., 1], t[..., 0]], -1)
def radius(s):
    s = np.asarray(s, float)
    return 122 * (1 - s) ** 1.22 + 1.5
def surf(s, th):
    s, th = np.broadcast_arrays(np.asarray(s, float), np.asarray(th, float))
    return curve(s) + (np.sin(th) * radius(s))[..., None] * normal(s)

UPSIGN = -1.0 if normal(0.3)[1] > 0 else 1.0       # theta side that faces up on screen

def light(s, th):
    nn = UPSIGN * np.sin(th); nz = np.cos(th)
    return np.clip(0.55 * nn + 0.83 * nz, 0, 1) + 0.22 * np.clip(-nn, 0, 1) ** 2   # + reflected light from below

S_MOUNT = 0.135

def line_poly(pts, wid):
    """variable-width stroke as a polygon"""
    d = np.gradient(pts, axis=0)
    d /= np.linalg.norm(d, axis=1, keepdims=True) + 1e-12
    nrm = np.stack([-d[:, 1], d[:, 0]], 1)
    a = pts + 0.5 * wid[:, None] * nrm
    b = pts - 0.5 * wid[:, None] * nrm
    return np.vstack([a, b[::-1]])

def stroke_runs(pts, wid, minw=0.18, ink=INK, op=1.0):
    """split where the width is below minw (highlights break the line), emit polygons"""
    on = wid >= minw
    i = 0
    n = len(pts)
    while i < n:
        if not on[i]:
            i += 1; continue
        j = i
        while j < n and on[j]:
            j += 1
        if j - i >= 3:
            out.append(f'<polygon points="{P(line_poly(pts[i:j], wid[i:j]))}" fill="{ink}" fill-opacity="{op}"/>')
        i = j

# ------------------------------------------------------------------ svg head
out.append(f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">')

# ------------------------------------------------------------------ cast shadow: horizontal hatching on the ground
gy0 = 738
for k in range(26):
    y = gy0 - 40 + 3.3 * k
    t = (y - gy0) / 40.0
    half = 470 * np.sqrt(max(0.0, 1 - t * t))
    if half < 10:
        continue
    xs = np.linspace(820 - half, 820 + half, 200)
    dens = np.exp(-((xs - 760) / (0.75 * half + 1)) ** 2) * (1 - abs(t)) ** 0.7
    wid = 0.25 + 2.1 * dens * (0.9 + 0.2 * rng.random(len(xs)))
    stroke_runs(np.stack([xs, np.full_like(xs, y)], 1), wid, minw=0.32)

# ------------------------------------------------------------------ horn body: hatching along the horn
NL = 120
s_line = np.linspace(S_MOUNT + 0.004, 0.997, 420)
streak = rng.normal(0, 1, NL)
th_lines = np.arcsin(np.linspace(-0.997, 0.997, NL))
for j, th in enumerate(th_lines):
    pts = surf(s_line, th)
    lam = light(s_line, th)
    dark = 1.0 - lam
    dark += 0.42 * np.clip((s_line - 0.5) / 0.45, 0, 1) ** 1.3                       # horn darkens to the tip
    dark += 0.10 * streak[j] * (0.6 + 0.4 * np.sin(9 * s_line + j))                   # growth streaks
    dark += 0.05 * np.sin(140 * s_line + 3 * j) * (s_line > 0.6)                      # fine ridges near the tip
    dark = np.clip(dark, 0, 1.25)
    spacing = 2 * radius(s_line) / NL                                                 # projected line spacing
    wid = np.minimum(0.15 + 2.3 * dark ** 1.5, np.maximum(0.78 * spacing, 0.45))
    stroke_runs(pts, wid, minw=0.32)

# cross-hatching in the shadow side: lines around the horn
for s in np.arange(S_MOUNT + 0.012, 0.98, 0.0062):
    th = np.linspace(-np.pi / 2 + 0.02, np.pi / 2 - 0.02, 160)
    lam = light(s, th)
    dark = 1 - lam + 0.42 * np.clip((s - 0.5) / 0.45, 0, 1) ** 1.3
    wid = np.clip(dark - 0.72, 0, None) * 3.0 * min(1.0, radius(s) / 30)
    stroke_runs(surf(np.full_like(th, s), th), wid, minw=0.25)

# silhouette
for sgn in (-1, 1):
    pts = surf(s_line, sgn * (np.pi / 2 - 0.004))
    stroke_runs(pts, np.full(len(pts), 1.9) * np.clip(radius(s_line) / 25, 0.5, 1))
tip = curve(1.0)
out.append(f'<circle cx="{tip[0]:.1f}" cy="{tip[1]:.1f}" r="1.6" fill="{INK}"/>')

# ------------------------------------------------------------------ engraved motifs on the horn surface
def carve(st, w=1.6, dark=None, light=None, op=0.95, **_):
    pts = surf(st[:, 0], st[:, 1])
    out.append(f'<polyline points="{P(pts)}" fill="none" stroke="{INK}" stroke-opacity="{op}" stroke-width="{w:.2f}" '
               f'stroke-linecap="round" stroke-linejoin="round"/>')
exec(open("motifs.py").read())


def leaf_frieze(s0, s1, n=9):
    """upright acanthus leaves round the mount, rising toward the rim; returns [(kind, (s,theta) pts, width)]."""
    shapes = []
    Lpx = _arclen(s0, s1); r = float(radius(0.5 * (s0 + s1)))
    for k, thk in enumerate(np.linspace(-1.32, 1.32, n)):
        big = (k % 2 == 0)
        L = (0.92 if big else 0.60) * Lpx
        outline, ctr, left, right = _leaf(np.array([0.0, 0.0]), 0.0, L, (0.21 if big else 0.15) * Lpx,
                                           curl=(0.25 if big else -0.25), lobes=4 if big else 3)
        def emit(pts, ww, kind="line"):
            pts = np.asarray(pts)
            st = np.stack([s1 - (s1 - s0) * np.clip(pts[:, 0] / Lpx, 0, 1), np.clip(thk + pts[:, 1] / r, -1.52, 1.52)], 1)
            shapes.append((kind, st, ww))
        emit(outline, 1.25, "outline"); emit(ctr[:46], 0.8)
        for jj in range(8, 54, 5):
            emit([ctr[jj], ctr[jj] + 0.75 * (left[jj] - ctr[jj])], 0.55)
            emit([ctr[jj], ctr[jj] + 0.6 * (right[jj] - ctr[jj])], 0.45)
    return shapes

def ring(s, w=1.6, op=0.95):
    th = np.linspace(-np.pi / 2 + 0.03, np.pi / 2 - 0.03, 60)
    carve(np.stack([np.full_like(th, s), th], 1), w, op=op)

def clear_band(s0, s1):
    """paper-coloured backing would hide hatching; on a transparent image we instead keep the hatching and
    just carve on top (as on a real engraved horn)."""
    pass

# --- the metal mount at the mouth: fine circumferential hatching (polished silver) + acanthus engraving
FRIEZE = leaf_frieze(0.026, S_MOUNT - 0.024)
mask = ['<defs><mask id="leafmask" maskUnits="userSpaceOnUse" x="0" y="0" width="%d" height="%d">' % (W, H),
        '<rect width="%d" height="%d" fill="white"/>' % (W, H)]
for kind, st, ww in FRIEZE:
    if kind == "outline":
        mask.append(f'<polygon points="{P(surf(st[:, 0], st[:, 1]))}" fill="black"/>')
mask.append("</mask></defs>")
out += mask
out.append('<g mask="url(#leafmask)">')
for s in np.linspace(0.006, S_MOUNT - 0.004, 44):
    th = np.linspace(-np.pi / 2 + 0.01, np.pi / 2 - 0.01, 140)
    lam = light(s, th)
    dark = 0.85 - 0.95 * lam ** 3 + 0.25 * (1 - np.cos(th))
    wid = np.clip(0.1 + 1.6 * dark, 0, 1.6)
    stroke_runs(surf(np.full_like(th, s), th), wid, minw=0.3)
out.append('</g>')
for s, w in ((0.004, 2.6), (0.018, 1.2), (S_MOUNT - 0.016, 1.2), (S_MOUNT - 0.002, 2.4)):
    ring(s, w)
# beads along the lower edge of the mount
for th in np.linspace(-1.42, 1.42, 30):
    p = surf(S_MOUNT - 0.009, th)
    r = 3.1 * np.cos(th) ** 0.6 + 0.4
    out.append(f'<circle cx="{p[0]:.1f}" cy="{p[1]:.1f}" r="{r:.1f}" fill="none" stroke="{INK}" stroke-width="1.1"/>')
for kind, st, ww in FRIEZE:
    carve(st, ww)

# --- ring of runes ᛊᚲᚨᛚ engraved into the horn below the mount, and a thin honeycomb band (the atomistic part)
RUNES = {"S": [[(0.75, 0.0), (0.25, 0.35), (0.75, 0.65), (0.25, 1.0)]],
         "K": [[(0.75, 0.15), (0.3, 0.5), (0.75, 0.85)]],
         "A": [[(0.3, 0.0), (0.3, 1.0)], [(0.3, 0.05), (0.75, 0.3)], [(0.3, 0.35), (0.75, 0.6)]],
         "L": [[(0.3, 0.0), (0.3, 1.0)], [(0.3, 0.05), (0.75, 0.35)]]}
def runes(word, s0, s1, th0, th1, w=2.2):
    span = (th1 - th0) / len(word)
    for i, ch in enumerate(word):
        for stroke in RUNES[ch]:
            carve(np.array([(s1 - (s1 - s0) * y, th0 + span * (i + 0.2 + 0.6 * x)) for x, y in stroke]), w)
ring(0.158, 1.3); ring(0.196, 1.3)
runes("SKAL", 0.162, 0.192, -0.95, 0.95, w=2.3)
for th in (-0.95 + 0.475 * k for k in range(5)):
    p = surf(0.177, th)
    out.append(f'<circle cx="{p[0]:.1f}" cy="{p[1]:.1f}" r="1.6" fill="{INK}"/>')

ring(0.505, 1.2); ring(0.545, 1.2)
a_s, a_t = 0.0068, 0.13
for i in range(0, 5):
    for jj in range(-8, 9):
        cs = 0.509 + 0.0034 + i * 1.5 * a_s
        ct = jj * np.sqrt(3) * a_t + (i % 2) * np.sqrt(3) / 2 * a_t
        hx = np.array([(cs + a_s * np.cos(np.pi / 3 * k), ct + a_t * np.sin(np.pi / 3 * k)) for k in range(7)])
        if hx[:, 0].min() < 0.507 or hx[:, 0].max() > 0.543 or np.abs(hx[:, 1]).max() > 1.38:
            continue
        carve(hx, 1.0, op=0.9)

# ------------------------------------------------------------------ the mouth
c0, n0, t0 = curve(0.0), normal(0.0), tangent(0.0)
R0 = float(radius(0.0)); ang = np.degrees(np.arctan2(n0[1], n0[0]))
ry = 0.34 * R0
out.append(f'<defs><clipPath id="mouthclip"><ellipse cx="{c0[0]:.1f}" cy="{c0[1]:.1f}" rx="{R0-7:.1f}" ry="{ry-6:.1f}" '
           f'transform="rotate({ang:.1f} {c0[0]:.1f} {c0[1]:.1f})"/></clipPath></defs>')
out.append(f'<ellipse cx="{c0[0]:.1f}" cy="{c0[1]:.1f}" rx="{R0:.1f}" ry="{ry:.1f}" transform="rotate({ang:.1f} {c0[0]:.1f} {c0[1]:.1f})" '
           f'fill="none" stroke="{INK}" stroke-width="2.4"/>')
out.append(f'<ellipse cx="{c0[0]:.1f}" cy="{c0[1]:.1f}" rx="{R0-7:.1f}" ry="{ry-6:.1f}" transform="rotate({ang:.1f} {c0[0]:.1f} {c0[1]:.1f})" '
           f'fill="none" stroke="{INK}" stroke-width="1.4"/>')
# interior: dense hatching, darker toward the far wall
g = ['<g clip-path="url(#mouthclip)">']
u_dir = n0; v_dir = t0
for k in range(-60, 61):
    off = k * 2.0
    base = c0 + v_dir * off * 0.34
    xs = np.linspace(-R0, R0, 120)
    pts = base[None, :] + xs[:, None] * u_dir[None, :]
    depth = 0.55 + 0.45 * (k / 60.0)                                              # far side darker
    wid = np.clip(0.4 + 1.5 * depth * (1 - 0.35 * (xs / R0) ** 2), 0, 1.9)
    poly = line_poly(pts, wid)
    g.append(f'<polygon points="{P(poly)}" fill="{INK}"/>')
g.append('</g>')
out += g
# rim thickness: a few short strokes on the lip
for th in np.linspace(-1.4, 1.4, 34):
    a = surf(0.0, th); b = surf(0.004, th)
    out.append(f'<line x1="{a[0]:.1f}" y1="{a[1]:.1f}" x2="{b[0]:.1f}" y2="{b[1]:.1f}" stroke="{INK}" stroke-width="0.8"/>')

# ------------------------------------------------------------------ title
if TITLE:
    font = "GFS Baskerville, Cormorant Garamond, Garamond, Georgia, serif"
    out.append(f'<text x="800" y="1032" text-anchor="middle" font-family="{font}" font-size="54" letter-spacing="22" fill="{INK}">SKAL</text>')
    out.append(f'<text x="800" y="1080" text-anchor="middle" font-family="{font}" font-size="21" letter-spacing="6.5" fill="{INK}">SLATER–KOSTER ATOMISTIC LIBRARY</text>')
out.append("</svg>")
open(OUT, "w").write("\n".join(out))
print(OUT, sum(map(len, out)) // 1024, "kB")
