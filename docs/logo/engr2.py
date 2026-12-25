"""SKAL horn, natural version: a raw drinking horn in engraving style (hatching that follows the form) over a
soft natural horn tone. Transparent background.
Usage: python engr2.py out.svg [--text #2a231c] [--no-title] [--no-tone]"""
import sys
import numpy as np

args = sys.argv[1:]
OUT = args[0] if args and not args[0].startswith("--") else "skal_horn_natural.svg"
INK = "#2b231c"
TEXT = args[args.index("--text") + 1] if "--text" in args else INK
TITLE = "--no-title" not in args
TONE = "--no-tone" not in args
BLACKTIP = "--black-tip" in args
def tipdark(s):
    """extra darkness toward the tip: gradual (natural) or a sharp black tip on a white horn"""
    if BLACKTIP:
        t = np.clip((np.asarray(s, float) - 0.66) / 0.18, 0, 1)
        return 0.95 * t * t * (3 - 2 * t)
    return 0.45 * np.clip((np.asarray(s, float) - 0.55) / 0.42, 0, 1) ** 1.2
W, H = 1600, 960
rng = np.random.default_rng(5)
out = []
P = lambda pts: " ".join(f"{x:.2f},{y:.2f}" for x, y in pts)


def smooth_noise(n_terms=6, scale=1.0, seed=0):
    r = np.random.default_rng(seed)
    f = r.uniform(0.5, 3.0, n_terms) * scale; ph = r.uniform(0, 2 * np.pi, n_terms); a = r.normal(0, 1, n_terms) / np.sqrt(n_terms)
    return lambda x: sum(ai * np.sin(fi * x + pi) for ai, fi, pi in zip(a, f, ph))


# ------------------------------------------------------------------ geometry: a natural, slightly irregular horn
B0, B1, B2, B3 = map(np.array, ([330.0, 470.0], [720.0, 700.0], [1150.0, 690.0], [1330.0, 500.0]))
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
_rw = smooth_noise(5, 9.0, 1)
def radius(s):
    s = np.asarray(s, float)
    base = (106 * (1 - s) ** 0.95 + 13) * np.sqrt(np.clip((1 - s) / 0.045, 0, 1))   # real horns end blunt and rounded
    return base * (1 + 0.025 * _rw(s) * (1 - s))                 # slightly uneven thickness
def surf(s, th):
    s, th = np.broadcast_arrays(np.asarray(s, float), np.asarray(th, float))
    return curve(s) + (np.sin(th) * radius(s))[..., None] * normal(s)

UPSIGN = -1.0 if normal(0.3)[1] > 0 else 1.0
def light(s, th):
    nn = UPSIGN * np.sin(th); nz = np.cos(th)
    return np.clip(0.58 * nn + 0.81 * nz, 0, 1) + 0.20 * np.clip(-nn, 0, 1) ** 2

# uneven, worn rim: the cut edge position (in s) depends on theta
_edge = smooth_noise(7, 2.2, 3)
def s_edge(th):
    return 0.010 + 0.007 * _edge(th) + 0.004 * np.sin(11 * th + 1.3) ** 2

def line_poly(pts, wid):
    d = np.gradient(pts, axis=0); d /= np.linalg.norm(d, axis=1, keepdims=True) + 1e-12
    nrm = np.stack([-d[:, 1], d[:, 0]], 1)
    return np.vstack([pts + 0.5 * wid[:, None] * nrm, (pts - 0.5 * wid[:, None] * nrm)[::-1]])

def stroke_runs(pts, wid, minw=0.3, ink=INK, op=1.0):
    on = wid >= minw; i = 0; n = len(pts)
    while i < n:
        if not on[i]:
            i += 1; continue
        j = i
        while j < n and on[j]:
            j += 1
        if j - i >= 3:
            out.append(f'<polygon points="{P(line_poly(pts[i:j], wid[i:j]))}" fill="{ink}" fill-opacity="{op}"/>')
        i = j

# growth rings: irregular spacing, strongest near the base
rings = []
s = 0.035
while s < 0.62:
    rings.append(s)
    s += rng.uniform(0.012, 0.03) * (1 + 1.5 * s)
rings = np.array(rings)
def ring_dark(s):
    """extra darkness in the shallow grooves between growth rings"""
    d = np.zeros_like(np.asarray(s, float))
    for k, r0 in enumerate(rings):
        d += (0.16 - 0.18 * r0) * np.exp(-((s - r0) / 0.0045) ** 2)
    return d

out.append(f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">')

# ------------------------------------------------------------------ ground shadow (horizontal hatching), touching the horn
low = surf(np.linspace(0, 1, 400), UPSIGN * -np.pi / 2 * 0.999)
iy = np.argmax(low[:, 1]); contact = low[iy]
gy = contact[1] + 6
xc = 0.5 * (contact[0] + curve(0.25)[0])
for k in range(20):
    y = gy - 10 + 2.8 * k
    xs = np.linspace(80, 1520, 700)
    dy = (y - gy) / 16.0
    soft = np.exp(-((xs - xc) / 360) ** 2 - dy ** 2)
    core = np.exp(-((xs - contact[0]) / 180) ** 2 - (dy / 0.5) ** 2)
    dens = np.clip(0.75 * soft + 0.6 * core, 0, 1)
    wid = 0.15 + 2.0 * dens ** 1.3 * (0.85 + 0.3 * rng.random(len(xs)))
    stroke_runs(np.stack([xs, np.full_like(xs, y)], 1), wid, minw=0.32)

# ------------------------------------------------------------------ tone underlayer: natural horn colour
sil_s = np.linspace(0, 1, 300)
upper = surf(sil_s, np.pi / 2 * 0.999); lower = surf(sil_s, -np.pi / 2 * 0.999)
sil = np.vstack([upper, lower[::-1]])
if TONE:
    a, b = curve(0.0), curve(1.0)
    STOPS = ('<stop offset="0" stop-color="#f6f2ea"/><stop offset="0.5" stop-color="#efe7d8"/>'
             '<stop offset="0.66" stop-color="#d9ccb4"/><stop offset="0.76" stop-color="#6e5f50"/>'
             '<stop offset="0.86" stop-color="#231c17"/><stop offset="1" stop-color="#0e0b09"/>') if BLACKTIP else (
            '<stop offset="0" stop-color="#e9dfcc"/><stop offset="0.35" stop-color="#d9c7a6"/><stop offset="0.62" stop-color="#a98a63"/><stop offset="0.82" stop-color="#5b4632"/><stop offset="1" stop-color="#231b15"/>')
    out.append(f'''<defs>
<linearGradient id="horntone" gradientUnits="userSpaceOnUse" x1="{a[0]:.0f}" y1="{a[1]:.0f}" x2="{b[0]:.0f}" y2="{b[1]:.0f}">
{STOPS}</linearGradient>
<linearGradient id="hornshade" gradientUnits="userSpaceOnUse" x1="0" y1="430" x2="0" y2="720">
<stop offset="0" stop-color="#fff8ea" stop-opacity="0.35"/><stop offset="0.45" stop-color="#000" stop-opacity="0"/>
<stop offset="1" stop-color="#1a120c" stop-opacity="0.35"/></linearGradient></defs>''')
    out.append(f'<polygon points="{P(sil)}" fill="url(#horntone)" fill-opacity="0.85"/>')
    out.append(f'<polygon points="{P(sil)}" fill="url(#hornshade)"/>')

# natural colour streaks running along the horn
if TONE:
    for k in range(16):
        th0 = np.arcsin(rng.uniform(-0.95, 0.95))
        s_l = np.linspace(rng.uniform(0.02, 0.3), rng.uniform(0.7, 0.99), 200)
        pts = surf(s_l, th0)
        wid = radius(s_l) * np.cos(th0) * rng.uniform(0.05, 0.16) * (0.6 + 0.4 * np.sin(np.linspace(0, np.pi, 200)))
        col = rng.choice(["#8a7a68", "#b8a88f", "#5e5045", "#ffffff"] if BLACKTIP else ["#4a3524", "#7a5a3a", "#2e2219", "#f4ead6"])
        out.append(f'<polygon points="{P(line_poly(pts, wid))}" fill="{col}" fill-opacity="{rng.uniform(0.06, 0.16):.2f}"/>')

# ------------------------------------------------------------------ hatching along the horn, slightly wavy like horn grain
NL = 125
u = np.linspace(-0.997, 0.997, NL)
grain = [smooth_noise(4, 14.0, 100 + j) for j in range(NL)]
streak = rng.normal(0, 1, NL)
for j in range(NL):
    th0 = np.arcsin(u[j])
    s_line = np.linspace(s_edge(th0) + 0.002, 0.997, 460)
    th = th0 + 0.018 * grain[j](s_line) * np.cos(th0)
    pts = surf(s_line, th)
    dark = 1.0 - light(s_line, th)
    dark += tipdark(s_line)                  # darker toward the tip
    dark += 0.09 * streak[j] * (0.5 + 0.5 * np.sin(6 * s_line + j))              # grain streaks
    dark += ring_dark(s_line) * (0.4 + 0.6 * np.cos(th0))
    dark -= 0.25 * np.exp(-((s_line - 0.9) / 0.05) ** 2) * np.clip(light(s_line, th) - 0.6, 0, 1) * 3   # polished tip glint
    dark = np.clip(dark, 0, 1.3)
    spacing = 2 * radius(s_line) / NL
    wid = np.minimum(0.16 + 2.1 * dark ** 1.6, np.maximum(0.8 * spacing, 0.42))
    stroke_runs(pts, wid, minw=0.24)

# cross-hatching in the deepest shade
for s in np.arange(0.03, 0.985, 0.0058):
    th = np.linspace(-np.pi / 2 + 0.02, np.pi / 2 - 0.02, 160)
    dark = 1 - light(s, th) + tipdark(s)
    wid = np.clip(dark - 0.74, 0, None) * 2.6 * min(1.0, radius(s) / 30)
    stroke_runs(surf(np.full_like(th, s), th), wid, minw=0.25)

# growth-ring ridges: thin, broken, wavy lines around the horn
for k, r0 in enumerate(rings):
    th = np.linspace(-np.pi / 2 + 0.03, np.pi / 2 - 0.03, 120)
    wob = smooth_noise(4, 3.0, 500 + k)
    sr = r0 + 0.0022 * wob(th)
    lam = light(sr, th)
    wid = (0.15 + 0.9 * (1 - lam)) * (0.8 - 0.9 * r0) * (0.6 + 0.4 * np.abs(np.sin(2 * th + k)))
    stroke_runs(surf(sr, th), wid, minw=0.3)

# silhouette, varying weight (heavier on the shadow side)
for sg in (-1, 1):
    s_l = np.linspace(s_edge(sg * np.pi / 2), 0.999, 400)
    pts = surf(s_l, sg * (np.pi / 2 - 0.004))
    shadow_side = (sg * UPSIGN) < 0
    wid = (2.4 if shadow_side else 1.3) * np.clip(radius(s_l) / 30, 0.45, 1.0)
    stroke_runs(pts, wid)

# ------------------------------------------------------------------ worn, uneven mouth
c0, n0, t0 = curve(0.0), normal(0.0), tangent(0.0)
R0 = float(radius(0.0))
ph = np.linspace(0, 2 * np.pi, 240)
rim_noise = smooth_noise(6, 2.0, 9)
def rim_point(phi, inset=0.0):
    phi = np.asarray(phi, float)
    # ellipse of the opening; the front half (sin phi > 0) sits on the cut edge s_edge
    rr = (R0 * (1 + 0.012 * rim_noise(phi)) - inset)[..., None]
    p = c0 + n0 * rr * np.cos(phi)[..., None] + t0 * (0.30 * rr) * np.sin(phi)[..., None]
    return p
outer = rim_point(ph)
inner = rim_point(ph, inset=8.5 + 2.5 * np.sin(3 * ph) ** 2)
out.append(f'<defs><clipPath id="inside"><polygon points="{P(inner)}"/></clipPath></defs>')
# inside of the horn: dark, hatched, a little light on the near lip
g = ['<g clip-path="url(#inside)">']
if TONE:
    g.append(f'<polygon points="{P(inner)}" fill="#6a5442" fill-opacity="0.9"/>')
for k in range(-70, 71):
    base = c0 + t0 * k * 0.55
    xs = np.linspace(-R0, R0, 120)
    pts = base[None, :] + xs[:, None] * n0[None, :]
    depth = 0.55 + 0.45 * np.tanh(k / 35)
    wid = np.clip(0.2 + 1.25 * depth * (1 - 0.3 * (xs / R0) ** 2), 0, 1.6)
    g.append(f'<polygon points="{P(line_poly(pts, wid))}" fill="{INK}"/>')
g.append("</g>")
out += g
# the rim's cut face: pale, with short tool marks and chips
if TONE:
    ring_poly = np.vstack([outer, inner[::-1]])
    out.append(f'<polygon points="{P(ring_poly)}" fill="#efe6d4" fill-rule="evenodd"/>')
for k in range(0, len(ph), 3):
    a_, b_ = outer[k], inner[k]
    if rng.random() < 0.7:
        m = a_ + (b_ - a_) * rng.uniform(0.2, 0.9)
        out.append(f'<line x1="{a_[0]:.1f}" y1="{a_[1]:.1f}" x2="{m[0]:.1f}" y2="{m[1]:.1f}" stroke="{INK}" stroke-width="0.7" stroke-opacity="0.8"/>')
out.append(f'<polygon points="{P(outer)}" fill="none" stroke="{INK}" stroke-width="2.0"/>')
out.append(f'<polygon points="{P(inner)}" fill="none" stroke="{INK}" stroke-width="1.3"/>')
for k in range(10):                                    # small chips in the edge
    phi = rng.uniform(0.15, np.pi - 0.15)
    p = rim_point(np.array([phi]))[0]
    d1 = t0 * rng.uniform(3, 7); d2 = n0 * rng.uniform(4, 9) * rng.choice([-1, 1])
    out.append(f'<polyline points="{P([p, p + d1 + 0.5 * d2, p + d2])}" fill="none" stroke="{INK}" stroke-width="0.9"/>')

# ------------------------------------------------------------------ a small rune mark scratched into the horn (ᛊᚲᚨᛚ)
RUNES = {"S": [[(0.75, 0.0), (0.25, 0.35), (0.75, 0.65), (0.25, 1.0)]],
         "K": [[(0.75, 0.15), (0.3, 0.5), (0.75, 0.85)]],
         "A": [[(0.3, 0.0), (0.3, 1.0)], [(0.3, 0.05), (0.75, 0.3)], [(0.3, 0.35), (0.75, 0.6)]],
         "L": [[(0.3, 0.0), (0.3, 1.0)], [(0.3, 0.05), (0.75, 0.35)]]}
s_r, th_r = 0.60, 0.15                                # glyphs stand across the horn, read along it
for i, ch in enumerate("SKAL"):
    for stroke in RUNES[ch]:
        st = np.array([(s_r + 0.016 * i + 0.012 * x, th_r + 0.32 * (0.5 - y)) for x, y in stroke])
        pts = surf(st[:, 0], st[:, 1])
        out.append(f'<polyline points="{P(pts)}" fill="none" stroke="{INK}" stroke-width="1.6" stroke-linecap="round"/>')
        out.append(f'<polyline points="{P(pts + 0.9)}" fill="none" stroke="#f3ead8" stroke-opacity="0.5" stroke-width="0.7"/>')

# on dark backgrounds: a faint light rim so the dark tip stays visible
if TEXT != INK:
    tip_s = np.linspace(0.55, 1, 200)
    for sg in (-1, 1):
        pts = surf(tip_s, sg * np.pi / 2 * 0.999)
        out.append(f'<polyline points="{P(pts)}" fill="none" stroke="{TEXT}" stroke-opacity="0.55" stroke-width="1.3"/>')

# ------------------------------------------------------------------ title
if TITLE:
    font = "GFS Baskerville, Cormorant Garamond, Garamond, Georgia, serif"
    out.append(f'<text x="811" y="842" text-anchor="middle" font-family="{font}" font-size="54" letter-spacing="22" fill="{TEXT}">SKÅL</text>')
    out.append(f'<text x="803" y="890" text-anchor="middle" font-family="{font}" font-size="21" letter-spacing="6.5" fill="{TEXT}">SLATER–KOSTER ATOMISTIC LIBRARY</text>')
out.append("</svg>")
open(OUT, "w").write("\n".join(out))
print(OUT, sum(map(len, out)) // 1024, "kB")
