"""SKAL horn, polished drinking-horn version: dark horn with milky marbling, engraved brass rim, brass tip
with a finial. Shaded patches on a 3D tube; transparent background.
Usage: python polished.py out.svg [--text #2a231c] [--no-title]"""
import sys
import numpy as np

args = sys.argv[1:]
OUT = args[0] if args and not args[0].startswith("--") else "skal_horn_polished.svg"
TEXT = args[args.index("--text") + 1] if "--text" in args else "#2b231c"
TITLE = "--no-title" not in args
HORIZ = '--vertical' not in args
W, H = (1600, 960) if HORIZ else (1100, 1300)
TILT = 0.0 if HORIZ else 0.30
MOUTH_TILT = 0.30
out = []
P = lambda pts: " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
hexc = lambda c: "#%02x%02x%02x" % tuple(int(255 * v + 0.5) for v in np.clip(c, 0, 1))

# ------------------------------------------------------------------ geometry: mouth up, tip down to the right
B0, B1, B2, B3 = map(np.array, ([330.0, 430.0], [720.0, 680.0], [1150.0, 670.0], [1330.0, 470.0]) if HORIZ else
                     ([430.0, 175.0], [400.0, 560.0], [520.0, 860.0], [770.0, 985.0]))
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
    return 100 * (1 - s) ** 0.9 + 16
def surf(s, th):
    s, th = np.broadcast_arrays(np.asarray(s, float), np.asarray(th, float))
    r = radius(s)
    return curve(s) + (np.sin(th) * r)[..., None] * normal(s) + (np.cos(th) * r * TILT)[..., None] * np.array([0.0, 1.0])

LXY, LZ = np.array([-0.55, -0.35]), 0.76          # key light from the upper left
def shading(s, th):
    nxy = np.sin(th) * (normal(s) @ LXY)
    lam = np.clip(nxy + LZ * np.cos(th), 0, 1)
    # reflection direction toward the viewer (Blinn): half vector between light and view (0,0,1)
    hv = np.array([LXY[0], LXY[1], LZ + 1.0]); hv /= np.linalg.norm(hv)
    nh = np.clip(np.sin(th) * (normal(s) @ hv[:2]) + np.cos(th) * hv[2], 0, 1)
    return lam, nh

# ------------------------------------------------------------------ marbling of the horn
rng = np.random.default_rng(4)
GRID = rng.random((256, 64))
def vnoise(u, v):
    """smooth value noise (smoothstep-interpolated random grid)"""
    u = np.asarray(u, float) + 64.0; v = np.asarray(v, float) + 32.0
    i, j = np.floor(u).astype(int), np.floor(v).astype(int)
    fu, fv = u - i, v - j
    fu, fv = fu * fu * (3 - 2 * fu), fv * fv * (3 - 2 * fv)
    g = lambda a, b: GRID[a % 256, b % 64]
    return ((g(i, j) * (1 - fu) + g(i + 1, j) * fu) * (1 - fv) + (g(i, j + 1) * (1 - fu) + g(i + 1, j + 1) * fu) * fv)
def fbm(u, v, octaves=5):
    tot, a, f, norm = 0.0, 1.0, 1.0, 0.0
    for _ in range(octaves):
        tot = tot + a * vnoise(u * f, v * f); norm += a; a *= 0.5; f *= 2.03
    return tot / norm
def marble(s, th):
    u, v = s * 30.0, th * 0.9                                 # smoky bands running across the horn
    w = fbm(u * 0.5 + 3.1, v * 0.5 + 1.7, 3)
    n = fbm(u + 1.6 * w, v + 1.0 * w, 3)
    m = np.clip((n - 0.44) / 0.30, 0, 1) ** 1.6               # soft, translucent milky clouds
    fib = 0.85 + 0.15 * fbm(s * 3.0, th * 9.0 + 2.0, 2)       # fibres along the horn
    m = 0.9 * m * fib
    m *= np.clip(1 - (s - 0.45) / 0.35, 0, 1) ** 1.3              # the lower horn turns solid black
    m *= 0.65 + 0.35 * np.cos(th)
    return m
DARK = np.array([0.075, 0.07, 0.08]); MILK = np.array([0.80, 0.78, 0.74]); AMBERISH = np.array([0.30, 0.24, 0.18])
BRASS = np.array([0.80, 0.60, 0.27])

S_RIM, S_TIP = 0.075, 0.935
out.append(f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">')
out.append('''<defs><radialGradient id="inner" cx="60%" cy="55%" r="60%"><stop offset="0" stop-color="#050506"/>
<stop offset="0.8" stop-color="#1c1a1c"/><stop offset="1" stop-color="#3a3532"/></radialGradient>
<linearGradient id="brassgrad" x1="0" y1="0" x2="1" y2="0"><stop offset="0" stop-color="#6b4a17"/><stop offset="0.3" stop-color="#f3d58b"/>
<stop offset="0.55" stop-color="#c79a45"/><stop offset="1" stop-color="#5a3c12"/></linearGradient></defs>''')

# ------------------------------------------------------------------ body: rasterised at 2x by dense forward sampling
import base64, io
from PIL import Image, ImageFilter
SC = 2
NSs, NTs = 5200, 900
S_, T_ = np.meshgrid(np.linspace(0, 1, NSs), np.linspace(-np.pi / 2, np.pi / 2, NTs), indexing="ij")
S_ = S_.ravel(); T_ = T_.ravel()
lam, nh = shading(S_, T_)
brass = (S_ < S_RIM) | (S_ > S_TIP)
m = marble(S_, T_)
base = DARK[None] * (1 - m)[:, None] + MILK[None] * m[:, None] + (AMBERISH * 0.35)[None] * (m * (1 - m))[:, None]
col = base * (0.35 + 0.85 * lam)[:, None] + (0.85 * nh ** 60 + 0.22 * nh ** 10 * (1 - 0.5 * m))[:, None]
col += 0.06 * np.clip(1 - np.cos(T_) * 1.6, 0, 1)[:, None]
bcol = BRASS[None] * (0.25 + 0.95 * lam)[:, None] + (0.75 * nh ** 22)[:, None] * np.array([1, 0.95, 0.8])[None]
bcol *= (0.92 + 0.08 * np.sin(260 * S_))[:, None]
col = np.where(brass[:, None], bcol, col)
xy = surf(S_, T_) * SC
ix = np.clip(np.round(xy[:, 0]).astype(int), 0, W * SC - 1); iy = np.clip(np.round(xy[:, 1]).astype(int), 0, H * SC - 1)
acc = np.zeros((H * SC, W * SC, 3)); cnt = np.zeros((H * SC, W * SC))
np.add.at(acc, (iy, ix), np.clip(col, 0, 1)); np.add.at(cnt, (iy, ix), 1)
img = np.zeros((H * SC, W * SC, 4), np.uint8)
ok = cnt > 0
img[ok, :3] = (acc[ok] / cnt[ok, None] * 255).astype(np.uint8); img[ok, 3] = 255
pil = Image.fromarray(img, "RGBA")
# fill pin-holes and soften the edge a touch
rgb = pil.filter(ImageFilter.MaxFilter(3)) if False else pil
alpha = Image.fromarray((ok * 255).astype(np.uint8)).filter(ImageFilter.MaxFilter(3)).filter(ImageFilter.MinFilter(3)).filter(ImageFilter.GaussianBlur(0.6))
filled = Image.fromarray(img, "RGBA").filter(ImageFilter.MaxFilter(3))
comp = Image.composite(Image.fromarray(img, "RGBA"), filled, Image.fromarray((ok * 255).astype(np.uint8)))
comp.putalpha(alpha)
buf = io.BytesIO(); comp.save(buf, "PNG", optimize=True)
out.append(f'<image x="0" y="0" width="{W}" height="{H}" href="data:image/png;base64,{base64.b64encode(buf.getvalue()).decode()}"/>')

# ------------------------------------------------------------------ engraving on the brass rim: interlaced diamonds and beads
def carve(st, w=1.4, col="#4a3108", op=0.9):
    pts = surf(st[:, 0], st[:, 1])
    out.append(f'<polyline points="{P(pts + 0.8)}" fill="none" stroke="#fff1c4" stroke-opacity="{0.45*op:.2f}" stroke-width="{w*0.7:.2f}"/>')
    out.append(f'<polyline points="{P(pts)}" fill="none" stroke="{col}" stroke-opacity="{op}" stroke-width="{w:.2f}" stroke-linejoin="round"/>')
TH = 1.45
for s_ in (0.006, 0.016, S_RIM - 0.014, S_RIM - 0.003):
    th = np.linspace(-TH, TH, 80); carve(np.stack([np.full_like(th, s_), th], 1), 1.3)
n = 16
th = np.linspace(-TH, TH, 2 * n + 1)
a_, b_ = 0.021, S_RIM - 0.019
zig1 = np.stack([np.where(np.arange(2 * n + 1) % 2 == 0, a_, b_), th], 1)
zig2 = np.stack([np.where(np.arange(2 * n + 1) % 2 == 0, b_, a_), th], 1)
carve(zig1, 1.5); carve(zig2, 1.5)
for k in range(2 * n):                                   # dots in the diamonds
    tc = 0.5 * (th[k] + th[k + 1]); p = surf(0.5 * (a_ + b_), tc)
    out.append(f'<circle cx="{p[0]:.1f}" cy="{p[1]:.1f}" r="{2.2*np.cos(tc)**0.5+0.3:.1f}" fill="#4a3108" fill-opacity="0.85"/>')

# ------------------------------------------------------------------ mouth: brass lip and the dark inside
c0, n0, t0 = curve(0.0), normal(0.0), tangent(0.0)
MD = t0 if HORIZ else np.array([0, 1.0])     # direction the opening's ellipse is squashed in
R0 = float(radius(0.0))
phi = np.linspace(0, 2 * np.pi, 160)
ell = lambda r: c0 + n0 * (r * np.cos(phi))[:, None] + MD * (MOUTH_TILT * r * np.sin(phi))[:, None]
out.append(f'<polygon points="{P(ell(R0))}" fill="url(#brassgrad)" stroke="#5a3c12" stroke-width="1.5"/>')
out.append(f'<polygon points="{P(ell(R0 - 7))}" fill="url(#inner)" stroke="#3a2a10" stroke-width="1.2"/>')
hl = ell(R0 - 3)[95:140]
out.append(f'<polyline points="{P(hl)}" fill="none" stroke="#fff4cf" stroke-opacity="0.8" stroke-width="1.6"/>')

# ------------------------------------------------------------------ tip: brass ferrule ridges and an acorn finial
for s_ in np.linspace(S_TIP + 0.006, 0.995, 5):
    th = np.linspace(-TH, TH, 50); carve(np.stack([np.full_like(th, s_), th], 1), 1.1)
e, tdir = curve(1.0), tangent(1.0); nd = np.array([-tdir[1], tdir[0]])
def blob(cen, rx, ry, fill, stroke="#4a3108"):
    a = np.degrees(np.arctan2(tdir[1], tdir[0]))
    out.append(f'<ellipse cx="{cen[0]:.1f}" cy="{cen[1]:.1f}" rx="{rx:.1f}" ry="{ry:.1f}" transform="rotate({a:.1f} {cen[0]:.1f} {cen[1]:.1f})" '
               f'fill="{fill}" stroke="{stroke}" stroke-width="1.2"/>')
blob(e + tdir * 6, 7, 15, "url(#brassgrad)")                 # collar
blob(e + tdir * 22, 15, 12, "url(#brassgrad)")               # acorn body
for k in range(3):                                          # cup scales
    blob(e + tdir * (14 + 5 * k), 3, 12 - 2 * k, "none")
blob(e + tdir * 37, 4, 3.5, "url(#brassgrad)")              # knob
hl = e + tdir * 18 - nd * 6
out.append(f'<circle cx="{hl[0]:.1f}" cy="{hl[1]:.1f}" r="3" fill="#fff6d8" fill-opacity="0.85"/>')

if TITLE:
    font = "GFS Baskerville, Cormorant Garamond, Garamond, Georgia, serif"
    out.append(f'<text x="{(811 if HORIZ else 561)}" y="{(842 if HORIZ else 1170)}" text-anchor="middle" font-family="{font}" font-size="58" letter-spacing="22" fill="{TEXT}">SKÅL</text>')
    out.append(f'<text x="{(803 if HORIZ else 553)}" y="{(890 if HORIZ else 1220)}" text-anchor="middle" font-family="{font}" font-size="21" letter-spacing="6.5" fill="{TEXT}">SLATER–KOSTER ATOMISTIC LIBRARY</text>')
out.append("</svg>")
open(OUT, "w").write("\n".join(out))
print(OUT, sum(map(len, out)) // 1024, "kB")
