"""SKAL drinking horn: an engraved horn drawn on a 3D tapered tube, patterns wrapped onto its surface."""
import numpy as np

W, H = 1600, 1000
out = []
P = lambda pts: " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)

# ------------------------------------------------------------------ geometry: centre line, radius, frame
B0, B1, B2, B3 = map(np.array, ([300.0, 470.0], [700.0, 700.0], [1150.0, 640.0], [1330.0, 250.0]))
def curve(s):
    s = np.asarray(s, float)[..., None]
    return (1 - s) ** 3 * B0 + 3 * (1 - s) ** 2 * s * B1 + 3 * (1 - s) * s ** 2 * B2 + s ** 3 * B3
def tangent(s):
    s = np.asarray(s, float)[..., None]
    t = 3 * (1 - s) ** 2 * (B1 - B0) + 6 * (1 - s) * s * (B2 - B1) + 3 * s ** 2 * (B3 - B2)
    return t / np.linalg.norm(t, axis=-1, keepdims=True)
def normal(s):
    t = tangent(s)
    return np.stack([-t[..., 1], t[..., 0]], -1)          # points "up-left" of the curve
def radius(s):
    s = np.asarray(s, float)
    return 118 * (1 - s) ** 1.35 + 9
def surf(s, th):
    """point on the visible half of the tube: th in [-pi/2, pi/2], 0 = facing the viewer."""
    s, th = np.broadcast_arrays(np.asarray(s, float), np.asarray(th, float))
    return curve(s) + (np.sin(th) * radius(s))[..., None] * normal(s)

LIGHT = np.array([-0.35, 0.75, 0.56]); LIGHT /= np.linalg.norm(LIGHT)   # (along n, toward viewer...) simple
def shade(th, s, base, spec=0.25, specpow=30):
    # surface normal in the (n, view) plane: (sin th, cos th); light comes from upper-left (+n) and front
    nn, nz = np.sin(th), np.cos(th)
    lam = max(0.0, 0.62 * nn + 0.78 * nz)
    h = np.array([0.35, 0.94]); h /= np.linalg.norm(h)
    sp = max(0.0, h[0] * nn + h[1] * nz) ** specpow
    c = np.array(base) * (0.30 + 0.80 * lam) + spec * sp
    return np.clip(c, 0, 1)

def hexc(c):
    return "#%02x%02x%02x" % tuple(int(255 * v + 0.5) for v in np.clip(c, 0, 1))

# ------------------------------------------------------------------ materials along the horn
S_RIM = (0.0, 0.085)        # gold rim at the mouth
S_TIP = (0.885, 1.0)        # gold tip ferrule
BANDS = [(0.30, 0.335), (0.62, 0.65)]   # thin gold rings on the ivory
def material(s):
    if S_RIM[0] <= s <= S_RIM[1] or s >= S_TIP[0] or any(a <= s <= b for a, b in BANDS):
        return "gold"
    return "horn"
def horn_colour(s):
    ivory = np.array([0.93, 0.86, 0.71]); amber = np.array([0.62, 0.40, 0.20]); dark = np.array([0.30, 0.17, 0.09])
    if s < 0.55:
        return ivory
    t = (s - 0.55) / 0.33
    return (1 - t) * ivory + t * amber if t < 0.7 else amber * (1 - (t - 0.7) / 0.6) + dark * ((t - 0.7) / 0.6)
GOLD = np.array([0.86, 0.64, 0.25])

# ------------------------------------------------------------------ background
out.append(f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">')
out.append('''<defs>
<radialGradient id="bg" cx="50%" cy="42%" r="75%"><stop offset="0" stop-color="#1f2a3d"/><stop offset="0.6" stop-color="#111827"/><stop offset="1" stop-color="#07090f"/></radialGradient>
<radialGradient id="glow" cx="50%" cy="50%" r="50%"><stop offset="0" stop-color="#f3c776" stop-opacity="0.22"/><stop offset="1" stop-color="#f3c776" stop-opacity="0"/></radialGradient>
<linearGradient id="goldtxt" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="#fff1c1"/><stop offset="0.45" stop-color="#e2b04f"/><stop offset="0.55" stop-color="#b9822c"/><stop offset="1" stop-color="#f0cd7a"/></linearGradient>
<radialGradient id="mouth" cx="50%" cy="50%" r="50%"><stop offset="0" stop-color="#1a0d06"/><stop offset="0.75" stop-color="#2e170b"/><stop offset="1" stop-color="#4a2a14"/></radialGradient>
<radialGradient id="mead" cx="45%" cy="40%" r="60%"><stop offset="0" stop-color="#f6c45a"/><stop offset="0.7" stop-color="#c47a1c"/><stop offset="1" stop-color="#7a4510"/></radialGradient>
</defs>''')
out.append(f'<rect width="{W}" height="{H}" fill="url(#bg)"/>')
out.append('<ellipse cx="820" cy="470" rx="640" ry="360" fill="url(#glow)"/>')
# faint honeycomb lattice in the background (the "atomistic" part)
a = 46.0
for i in range(-2, 40):
    for j in range(-2, 26):
        x = i * a * 1.5; y = j * a * np.sqrt(3) + (i % 2) * a * np.sqrt(3) / 2
        d = np.hypot((x - 800) / 900, (y - 470) / 600)
        op = 0.10 * max(0, 1 - d)
        if op < 0.01:
            continue
        pts = [(x + a * np.cos(np.pi / 3 * k), y + a * np.sin(np.pi / 3 * k)) for k in range(7)]
        out.append(f'<polyline points="{P(pts)}" fill="none" stroke="#9fb7d9" stroke-opacity="{op:.3f}" stroke-width="1.2"/>')
        for k in (0, 2, 4):
            out.append(f'<circle cx="{pts[k][0]:.1f}" cy="{pts[k][1]:.1f}" r="3.2" fill="#c9a2ff" fill-opacity="{1.6*op:.3f}"/>')

# ------------------------------------------------------------------ shadow
sh = curve(np.linspace(0, 1, 60)) + np.array([30, 165])
out.append(f'<polyline points="{P(sh)}" fill="none" stroke="#000" stroke-opacity="0.35" stroke-width="70" stroke-linecap="round" style="filter:blur(18px)"/>')

# ------------------------------------------------------------------ horn body as shaded quads (back to front not needed: single visible sheet)
NS, NT = 170, 60
ss = np.linspace(0.0, 1.0, NS + 1)
ts = np.linspace(-np.pi / 2, np.pi / 2, NT + 1)
for i in range(NS):
    s0, s1 = ss[i], ss[i + 1]; sm = 0.5 * (s0 + s1)
    mat = material(sm)
    base = GOLD if mat == "gold" else horn_colour(sm)
    for j in range(NT):
        t0, t1 = ts[j], ts[j + 1]; tm = 0.5 * (t0 + t1)
        if mat == "gold":
            c = shade(tm, sm, base, spec=0.55, specpow=18)
        else:
            c = shade(tm, sm, base, spec=0.18, specpow=40)
            # growth streaks of real horn
        q = [surf(s0, t0), surf(s1, t0), surf(s1, t1), surf(s0, t1)]
        col = hexc(c)
        out.append(f'<polygon points="{P(q)}" fill="{col}" stroke="{col}" stroke-width="0.8"/>')

# ------------------------------------------------------------------ engraving helpers (pattern in (s, theta))
def carve(pts_st, w=2.2, dark="#3a2212", light="#fff5dc", op=0.85):
    pts = surf(pts_st[:, 0], pts_st[:, 1])
    out.append(f'<polyline points="{P(pts + np.array([0.9, 1.2]))}" fill="none" stroke="{light}" stroke-opacity="{0.45*op:.2f}" stroke-width="{w*0.8:.2f}" stroke-linecap="round" stroke-linejoin="round"/>')
    out.append(f'<polyline points="{P(pts)}" fill="none" stroke="{dark}" stroke-opacity="{op:.2f}" stroke-width="{w:.2f}" stroke-linecap="round" stroke-linejoin="round"/>')

def ring(s, w=2.0, **k):
    th = np.linspace(-np.pi / 2 + 0.02, np.pi / 2 - 0.02, 40)
    carve(np.stack([np.full_like(th, s), th], 1), w, **k)

TH = np.pi / 2 * 0.97
def band_lines(a, b, **k):
    ring(a, **k); ring(b, **k)

# --- gold rim: beaded edges and runes S K A L (Elder Futhark: sowilo, kaunan, ansuz, laguz)
RUNES = {
    "S": [[(0.75, 0.0), (0.25, 0.35), (0.75, 0.65), (0.25, 1.0)]],
    "K": [[(0.75, 0.15), (0.3, 0.5), (0.75, 0.85)]],
    "A": [[(0.3, 0.0), (0.3, 1.0)], [(0.3, 0.05), (0.75, 0.3)], [(0.3, 0.35), (0.75, 0.6)]],
    "L": [[(0.3, 0.0), (0.3, 1.0)], [(0.3, 0.05), (0.75, 0.35)]],
}
def rune_text(word, s0, s1, th0, th1, w=2.4, **k):
    """runes standing across the horn (height along theta), advancing along theta."""
    n = len(word); span = (th1 - th0) / n
    for i, ch in enumerate(word):
        for stroke in RUNES[ch]:
            pts = []
            for x, y in stroke:
                # x -> along s (glyph width), y -> along theta (glyph height)
                pts.append((s0 + (s1 - s0) * x, th0 + span * (i + 0.12 + 0.76 * y)))
            carve(np.array(pts), w, **k)

gk = dict(dark="#5a3a10", light="#fff3c4", op=0.95)
band_lines(0.012, 0.073, w=2.0, **gk)
for th in np.linspace(-1.35, 1.35, 23):          # beads on the rim lip
    p = surf(0.004, th)
    out.append(f'<circle cx="{p[0]:.1f}" cy="{p[1]:.1f}" r="{3.2*np.cos(th)**0.5+1:.1f}" fill="#ffe7a3" fill-opacity="{0.35+0.5*np.cos(th):.2f}"/>')
# runes are written along the circumference: glyph height along theta is mapped from s-width; use s for height instead
def rune_ring(word, s0, s1, th0, th1, w=2.4, **k):
    n = len(word); span = (th1 - th0) / n
    for i, ch in enumerate(word):
        for stroke in RUNES[ch]:
            pts = [(s1 - (s1 - s0) * y, th0 + span * (i + 0.2 + 0.6 * x)) for x, y in stroke]
            carve(np.array(pts), w, **k)
rune_ring("SKAL", 0.02, 0.067, -1.2, 1.2, w=4.2, dark="#4a2c06", light="#fff6d0", op=1.0)
for th in (-1.2, -0.58, 0.0, 0.58, 1.2):         # dots between runes
    pass

# --- ivory band 1 (0.10-0.29): two-strand interlace (knotwork braid)
def braid(s0, s1, nper=5):
    sm = np.linspace(s0, s1, 400)
    ph = (sm - s0) / (s1 - s0) * nper * 2 * np.pi
    A = 0.95
    strands = [np.stack([sm, A * np.sin(ph)], 1), np.stack([sm, -A * np.sin(ph)], 1)]
    # segments centred on the crossings (ph = k pi); alternate which strand passes over
    bounds = [0] + [int(np.searchsorted(ph, (k + 0.5) * np.pi)) for k in range(2 * nper)] + [399]
    segs = []
    for k in range(len(bounds) - 1):
        for sidx in (0, 1):
            top = (k + sidx) % 2
            segs.append((top, strands[sidx][max(bounds[k] - 2, 0):bounds[k + 1] + 3]))
    for top in (0, 1):
        for t, seg in segs:
            if t != top:
                continue
            pts = surf(seg[:, 0], seg[:, 1])
            out.append(f'<polyline points="{P(pts)}" fill="none" stroke="#3a2212" stroke-opacity="0.9" stroke-width="14" stroke-linecap="butt"/>')
            out.append(f'<polyline points="{P(pts)}" fill="none" stroke="#f1e2c0" stroke-opacity="0.97" stroke-width="9" stroke-linecap="butt"/>')
            out.append(f'<polyline points="{P(pts)}" fill="none" stroke="#a07a4a" stroke-opacity="0.7" stroke-width="1.4"/>')
band_lines(0.105, 0.285, w=2.0)
braid(0.115, 0.275, nper=2)
for k in range(4):                                   # studs inside the loops
    sc = 0.115 + (k + 0.5) / 4 * 0.16
    for th in (-0.0,):
        p = surf(sc, th); r = 6.5
        out.append(f'<circle cx="{p[0]:.1f}" cy="{p[1]:.1f}" r="{r}" fill="#d9a441" stroke="#5a3a10" stroke-width="1.5"/>')
        out.append(f'<circle cx="{p[0]-1.8:.1f}" cy="{p[1]-1.8:.1f}" r="2" fill="#fff3c4"/>')

# dog-tooth borders
def dogtooth(s0, s1, n=18):
    th = np.linspace(-TH, TH, 2 * n + 1)
    pts = np.stack([np.where(np.arange(2 * n + 1) % 2 == 0, s0, s1), th], 1)
    carve(pts, 1.6)
dogtooth(0.093, 0.103)
dogtooth(0.287, 0.297)

# --- ivory band 2 (0.35-0.61): honeycomb lattice with two atom kinds (a TMD layer seen from above)
band_lines(0.348, 0.605, w=2.0)
a_s, a_t = 0.0245, 0.215
def lattice(s0, s1):
    # hexagons in (s, theta) space
    for i in range(-1, 16):
        for j in range(-12, 13):
            cs = s0 + i * 1.5 * a_s; ct = j * np.sqrt(3) * a_t + (i % 2) * np.sqrt(3) / 2 * a_t
            hexs = np.array([(cs + a_s * np.cos(np.pi / 3 * k), ct + a_t * np.sin(np.pi / 3 * k)) for k in range(7)])
            if hexs[:, 0].min() < s0 or hexs[:, 0].max() > s1 or np.abs(hexs[:, 1]).max() > TH:
                continue
            carve(hexs, 1.5)
            for k, (col, r) in enumerate((("#6b3fa0", 4.6), ("#d4a017", 3.4))):
                for kk in ((0, 2, 4), (1, 3, 5))[k]:
                    p = surf(hexs[kk, 0], hexs[kk, 1]); rr = r * (radius(hexs[kk, 0]) / 90) ** 0.6 * np.cos(hexs[kk, 1]) ** 0.5
                    out.append(f'<circle cx="{p[0]:.1f}" cy="{p[1]:.1f}" r="{rr:.1f}" fill="{col}" fill-opacity="0.85" stroke="#2a160a" stroke-opacity="0.6" stroke-width="0.8"/>')
lattice(0.358, 0.597)

# --- band 3 (0.66-0.88): spiral vine / scroll (Urnes-style tendrils)
band_lines(0.66, 0.875, w=1.8, dark="#f2cf7c", light="#2a1408", op=0.9)
sm = np.linspace(0.67, 0.865, 500)
ph = (sm - 0.67) / 0.195 * 3 * 2 * np.pi
inlay = dict(dark="#f2cf7c", light="#2a1408", op=0.95)
carve(np.stack([sm, 0.75 * np.sin(ph)], 1), 2.6, **inlay)
for k in range(6):                                   # curls off the vine
    s_c = 0.67 + (k + 0.25) / 6 * 0.195 * 1.0
    sgn = 1 if k % 2 == 0 else -1
    tt = np.linspace(0, 1.6 * np.pi, 60)
    rad_s = 0.012 * (1 - tt / (2.2 * np.pi)); rad_t = 0.32 * (1 - tt / (2.2 * np.pi))
    curl = np.stack([s_c + 0.01 + rad_s * np.cos(tt), sgn * (0.95 - 0.32) + sgn * rad_t * np.sin(tt)], 1)
    carve(curl, 2.0, **inlay)

# --- gold tip: grooves and a ball finial
for s in np.linspace(0.895, 0.985, 6):
    ring(s, w=1.6, **gk)
p_end = curve(1.0); tdir = tangent(1.0)
ball = p_end + tdir * 12
out.append(f'<circle cx="{ball[0]:.1f}" cy="{ball[1]:.1f}" r="15" fill="url(#goldtxt)" stroke="#7a5214" stroke-width="1.5"/>')
out.append(f'<circle cx="{ball[0]-5:.1f}" cy="{ball[1]-5:.1f}" r="4.5" fill="#fff6d8" fill-opacity="0.8"/>')

# ------------------------------------------------------------------ mouth: elliptical opening with mead and foam
c0, n0, t0 = curve(0.0), normal(0.0), tangent(0.0)
R0 = radius(0.0)
ang = np.degrees(np.arctan2(n0[1], n0[0]))
out.append(f'<ellipse cx="{c0[0]:.1f}" cy="{c0[1]:.1f}" rx="{R0:.1f}" ry="{0.36*R0:.1f}" transform="rotate({ang:.1f} {c0[0]:.1f} {c0[1]:.1f})" fill="#c99a3c" stroke="#7a5214" stroke-width="3"/>')
out.append(f'<ellipse cx="{c0[0]+2:.1f}" cy="{c0[1]:.1f}" rx="{R0-9:.1f}" ry="{0.36*R0-7:.1f}" transform="rotate({ang:.1f} {c0[0]:.1f} {c0[1]:.1f})" fill="url(#mead)"/>')
rng = np.random.default_rng(7)
for k in range(70):                                  # foam bubbles
    u = rng.uniform(-1, 1); v = rng.uniform(-1, 1) * np.sqrt(max(0, 1 - u * u))
    p = c0 + n0 * u * (R0 - 16) + t0 * v * (0.36 * R0 - 12)
    out.append(f'<circle cx="{p[0]:.1f}" cy="{p[1]:.1f}" r="{rng.uniform(2.5, 7):.1f}" fill="#fff8e6" fill-opacity="{rng.uniform(0.55, 0.95):.2f}"/>')
for k in range(9):                                   # a few drops spilling over the rim
    pass

# ------------------------------------------------------------------ sparkles on gold
for (s, th, r) in ((0.03, 0.45, 13), (0.94, 0.5, 9), (0.315, 0.55, 8)):
    p = surf(s, th)
    out.append(f'<path d="M{p[0]-r},{p[1]} L{p[0]},{p[1]-r*0.18} L{p[0]+r},{p[1]} L{p[0]},{p[1]+r*0.18} Z M{p[0]},{p[1]-r} L{p[0]+r*0.18},{p[1]} L{p[0]},{p[1]+r} L{p[0]-r*0.18},{p[1]} Z" fill="#fffbe8" fill-opacity="0.9"/>')

# ------------------------------------------------------------------ title
out.append('<text x="800" y="868" text-anchor="middle" font-family="GFS Baskerville, Cinzel, Trajan Pro, Georgia, serif" font-size="128" font-weight="bold" letter-spacing="34" fill="url(#goldtxt)" stroke="#6b4512" stroke-width="1.2">SKAL</text>')
out.append('<text x="800" y="926" text-anchor="middle" font-family="GFS Baskerville, Georgia, serif" font-size="30" letter-spacing="9" fill="#d9c49a">SLATER–KOSTER ATOMISTIC LIBRARY</text>')
out.append('<line x1="430" y1="890" x2="1170" y2="890" stroke="#b9822c" stroke-opacity="0.6" stroke-width="1.5"/>')
out.append('</svg>')
open("skal_horn.svg", "w").write("\n".join(out))
print("written", sum(len(x) for x in out) // 1024, "kB")
