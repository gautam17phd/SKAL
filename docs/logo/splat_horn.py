"""SKÅL drinking horn as a true 3D Gaussian-splat model, rendered with SKAL Studio's splat renderer (EWA projection,
depth-sorted alpha blending on the GPU). Every surface element of the horn is a flat anisotropic 3D Gaussian.

    python splat_horn.py            -> skal_horn_splat.png (+ _darkbg) and skal_horn_splat_orbit.gif
"""
import os, sys, ctypes
os.environ.setdefault("PYOPENGL_PLATFORM", "egl"); os.environ.setdefault("EGL_PLATFORM", "surfaceless")
sys.path.insert(0, "/tmp/pyogl"); sys.path.insert(0, "/home/claude/skal/gui")
import numpy as np
from PIL import Image, ImageDraw, ImageFont
from OpenGL import EGL, GL
from skal_studio_qt import splat

# ------------------------------------------------------------------ offscreen OpenGL context
d = EGL.eglGetDisplay(EGL.EGL_DEFAULT_DISPLAY); EGL.eglInitialize(d, None, None)
attrs = (EGL.EGLint * 5)(EGL.EGL_SURFACE_TYPE, EGL.EGL_PBUFFER_BIT, EGL.EGL_RENDERABLE_TYPE, EGL.EGL_OPENGL_BIT, EGL.EGL_NONE)
cfg = EGL.EGLConfig(); n = EGL.EGLint(); EGL.eglChooseConfig(d, attrs, ctypes.pointer(cfg), 1, ctypes.pointer(n))
EGL.eglBindAPI(EGL.EGL_OPENGL_API)
ca = (EGL.EGLint * 7)(EGL.EGL_CONTEXT_MAJOR_VERSION, 4, EGL.EGL_CONTEXT_MINOR_VERSION, 1,
                      EGL.EGL_CONTEXT_OPENGL_PROFILE_MASK, EGL.EGL_CONTEXT_OPENGL_CORE_PROFILE_BIT, EGL.EGL_NONE)
ctx = EGL.eglCreateContext(d, cfg, EGL.EGL_NO_CONTEXT, ca)
EGL.eglMakeCurrent(d, EGL.EGL_NO_SURFACE, EGL.EGL_NO_SURFACE, ctx)
REN = splat.GLSplatRenderer(); REN.init()
_fbos = {}
def target(w, h):
    if (w, h) not in _fbos:
        fbo = GL.glGenFramebuffers(1); GL.glBindFramebuffer(GL.GL_FRAMEBUFFER, fbo)
        rb = GL.glGenRenderbuffers(1); GL.glBindRenderbuffer(GL.GL_RENDERBUFFER, rb)
        GL.glRenderbufferStorage(GL.GL_RENDERBUFFER, GL.GL_RGBA8, w, h)
        GL.glFramebufferRenderbuffer(GL.GL_FRAMEBUFFER, GL.GL_COLOR_ATTACHMENT0, GL.GL_RENDERBUFFER, rb)
        _fbos[(w, h)] = fbo
    GL.glBindFramebuffer(GL.GL_FRAMEBUFFER, _fbos[(w, h)])

def render(scene, cam, w, h):
    """RGBA uint8 with a transparent background (premultiplied blending, then un-premultiplied)."""
    target(w, h)
    P = splat.project(scene, cam, w, h)
    REN.draw(P, w, h, background=(0.0, 0.0, 0.0), hardness=1.0)
    GL.glClearColor(0, 0, 0, 0)                      # draw() cleared opaque; redo with alpha 0 and draw again
    GL.glClear(GL.GL_COLOR_BUFFER_BIT)
    data = splat.vertex_data(P)
    GL.glUseProgram(REN.prog)
    GL.glUniform2f(REN.u_view, float(w), float(h))
    GL.glUniform3f(REN.u_light, *map(float, splat.LIGHT)); GL.glUniform3f(REN.u_half, *map(float, splat.HALF))
    GL.glUniform1f(REN.u_hard, 1.0)
    GL.glBindVertexArray(REN.vao); GL.glBindBuffer(GL.GL_ARRAY_BUFFER, REN.vbo)
    GL.glBufferData(GL.GL_ARRAY_BUFFER, data.nbytes, data, GL.GL_STREAM_DRAW)
    GL.glDrawArrays(GL.GL_TRIANGLES, 0, len(data))
    GL.glFinish()
    px = np.frombuffer(GL.glReadPixels(0, 0, w, h, GL.GL_RGBA, GL.GL_UNSIGNED_BYTE), np.uint8).reshape(h, w, 4)[::-1].astype(float)
    a = px[..., 3:4] / 255.0
    rgb = np.where(a > 0, px[..., :3] / np.maximum(a, 1e-6), 0)
    return np.dstack([np.clip(rgb, 0, 255), px[..., 3:4]]).astype(np.uint8)

# ------------------------------------------------------------------ the horn in 3D (z up, lying on the ground z = 0)
def radius(s):
    return (0.118 * np.clip(1 - s, 0, None) ** 0.9 + 0.019)

def centre(s):
    s = np.asarray(s, float)
    x = 1.05 * s
    y = -0.16 * s ** 2                                          # curls away a little: a real 3D curve
    z = radius(s) + 0.85 * (s - 0.33) ** 2                       # rests on its belly; mouth and tip lifted
    return np.stack([x, y, z], -1)

def frame(s, ds=1e-4):
    T = centre(s + ds) - centre(s - ds); T /= np.linalg.norm(T, axis=-1, keepdims=True)
    B = np.cross(T, [0, 0, 1.0]); B /= np.linalg.norm(B, axis=-1, keepdims=True)
    N = np.cross(B, T)
    return T, N, B

S_RIM, S_TIP = 0.075, 0.94
rng = np.random.default_rng(4)
GRID = rng.random((256, 64))
def vnoise(u, v):
    u = np.asarray(u, float) + 64.0; v = np.asarray(v, float) + 32.0
    i, j = np.floor(u).astype(int), np.floor(v).astype(int)
    fu, fv = u - i, v - j; fu, fv = fu * fu * (3 - 2 * fu), fv * fv * (3 - 2 * fv)
    g = lambda a, b: GRID[a % 256, b % 64]
    return (g(i, j) * (1 - fu) + g(i + 1, j) * fu) * (1 - fv) + (g(i, j + 1) * (1 - fu) + g(i + 1, j + 1) * fu) * fv
def fbm(u, v, octaves=4):
    tot, a, f, nrm = 0.0, 1.0, 1.0, 0.0
    for _ in range(octaves):
        tot = tot + a * vnoise(u * f, v * f); nrm += a; a *= 0.5; f *= 2.03
    return tot / nrm
def marble(s, phi):
    u, v = s * 30.0, np.sin(phi) * 2.0 + np.cos(phi) * 1.3     # seamless around the horn
    w = fbm(u * 0.5 + 3.1, v * 0.5 + 1.7, 3)
    nn = fbm(u + 1.6 * w, v + 1.0 * w, 4)
    m = np.clip((nn - 0.42) / 0.26, 0, 1) ** 1.3
    m *= 0.85 + 0.15 * fbm(s * 3.0, v * 6.0 + 2.0, 2)
    m *= np.clip(1 - (s - 0.45) / 0.35, 0, 1) ** 1.3
    return 0.9 * m

DARK = np.array([0.07, 0.065, 0.075]); MILK = np.array([0.82, 0.80, 0.76]); BRASS = np.array([0.82, 0.62, 0.28])

def build(h=0.0042):
    C, COV, MAT, NRM, COL = [], [], [], [], []
    # outer surface: arc-length sampling along the horn, uniform around it
    sgrid = np.linspace(0, 1, 4000); cc = centre(sgrid)
    arc = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(cc, axis=0), axis=1))])
    s_samp = np.interp(np.arange(0, arc[-1], h), arc, sgrid)
    for s in s_samp:
        r = radius(s); T, N, B = frame(s)
        nphi = max(8, int(2 * np.pi * r / h))
        phi = (np.arange(nphi) + 0.5 * (len(C) % 2)) * 2 * np.pi / nphi
        nrm = np.cos(phi)[:, None] * N + np.sin(phi)[:, None] * B
        C.append(centre(s) + r * nrm); NRM.append(nrm)
        tang = -np.sin(phi)[:, None] * N + np.cos(phi)[:, None] * B
        sa, sb, sn = 0.75 * h, 0.75 * (2 * np.pi * r / nphi), 0.12 * h
        cov = (sa ** 2) * T[None, :, None] * T[None, None, :] + (sb ** 2) * tang[:, :, None] * tang[:, None, :] \
              + (sn ** 2) * nrm[:, :, None] * nrm[:, None, :]
        COV.append(cov)
        if s < S_RIM or s > S_TIP:
            mat = np.full(nphi, 1); col = np.tile(BRASS, (nphi, 1))
            # engraved diamonds on the rim band: darker lines
            if 0.018 < s < S_RIM - 0.014:
                zz = (s - 0.018) / (S_RIM - 0.032)
                k = 18
                saw = np.abs(((phi * k / (2 * np.pi)) % 1.0) * 2 - 1)        # triangle wave around the band
                line = (np.abs(saw - zz) < 0.07) | (np.abs(1 - saw - zz) < 0.07)
                col[line] *= 0.35
            if abs(s - 0.012) < 0.003 or abs(s - (S_RIM - 0.006)) < 0.003 or (s > S_TIP and int(s * 900) % 6 == 0):
                col *= 0.45                                                 # grooves
        else:
            m = marble(np.full(nphi, s), phi)
            mat = np.zeros(nphi, int); col = DARK * (1 - m)[:, None] + MILK * m[:, None]
        MAT.append(mat); COL.append(col)
    # inner wall near the mouth (seen through the opening) and the rim face
    for s in np.arange(0.0, 0.30, h):
        r = radius(s) - 0.008; T, N, B = frame(s)
        nphi = max(8, int(2 * np.pi * r / h)); phi = np.arange(nphi) * 2 * np.pi / nphi
        nrm = np.cos(phi)[:, None] * N + np.sin(phi)[:, None] * B
        C.append(centre(s) + r * nrm); NRM.append(-nrm)
        tang = -np.sin(phi)[:, None] * N + np.cos(phi)[:, None] * B
        sa, sb, sn = 0.75 * h, 0.75 * (2 * np.pi * r / nphi), 0.12 * h
        COV.append((sa ** 2) * T[None, :, None] * T[None, None, :] + (sb ** 2) * tang[:, :, None] * tang[:, None, :]
                   + (sn ** 2) * nrm[:, :, None] * nrm[:, None, :])
        depth = s / 0.30
        MAT.append(np.full(nphi, 2)); COL.append(np.tile(np.array([0.11, 0.09, 0.08]) * (1 - 0.8 * depth), (nphi, 1)))
    T, N, B = frame(0.0)
    for rr in np.arange(radius(0.0) - 0.008, radius(0.0) + 1e-9, h * 0.6):    # rim face (annulus)
        nphi = int(2 * np.pi * rr / h); phi = np.arange(nphi) * 2 * np.pi / nphi
        rad = np.cos(phi)[:, None] * N + np.sin(phi)[:, None] * B
        C.append(centre(0.0) + rr * rad); NRM.append(np.tile(-T, (nphi, 1)))
        tang = -np.sin(phi)[:, None] * N + np.cos(phi)[:, None] * B
        COV.append((0.7 * h) ** 2 * (rad[:, :, None] * rad[:, None, :] + tang[:, :, None] * tang[:, None, :]) + (0.1 * h) ** 2 * T[None, :, None] * T[None, None, :])
        MAT.append(np.full(nphi, 1)); COL.append(np.tile(BRASS * 1.05, (nphi, 1)))
    # acorn finial at the tip: small brass spheres along the axis
    T1, _, _ = frame(0.999); e = centre(1.0)
    for off, rr in ((0.012, 0.020), (0.03, 0.024), (0.048, 0.018), (0.062, 0.009)):
        cnt = 260
        u = rng.normal(size=(cnt, 3)); u /= np.linalg.norm(u, axis=1, keepdims=True)
        C.append(e + off * T1 + rr * u); NRM.append(u)
        COV.append(np.tile(((0.6 * h) ** 2 * np.eye(3))[None], (cnt, 1, 1)) - (0.6 * h) ** 2 * 0.85 * u[:, :, None] * u[:, None, :])
        MAT.append(np.full(cnt, 1)); COL.append(np.tile(BRASS, (cnt, 1)))
    return (np.concatenate(C), np.concatenate(COV), np.concatenate(MAT), np.concatenate(NRM), np.concatenate(COL))

C, COV, MAT, NRM, COL = build()
print("horn Gaussians:", len(C))

# ------------------------------------------------------------------ soft ground shadow: big flat Gaussians on z = 0
Ls = np.array([-0.45, -0.55, 1.5]); Ls /= np.linalg.norm(Ls)                 # same key light: shadow falls back-right
ss = np.linspace(0, 1, 160)
cs = centre(ss); hgt = cs[:, 2]
foot = cs - (hgt / Ls[2])[:, None] * Ls * np.array([1, 1, 0]) - np.array([0, 0, 1]) * hgt[:, None]
foot[:, 2] = 0.0005
SC_ = np.vstack([foot + np.array([dx, dy, 0]) for dx, dy in rng.normal(0, 0.006, (3, 2))])
srad = np.tile(radius(ss) * 0.85 + 0.05 * hgt, 3)
SCOV = np.array([np.diag([r ** 2, r ** 2, 1e-6]) for r in srad])
SOP = np.tile(0.035 * np.exp(-hgt / 0.18), 3)

LIGHT = np.array([-0.45, -0.55, 0.70]); LIGHT /= np.linalg.norm(LIGHT)        # world-space key light
def shade(eye):
    v = eye[None] - C; v /= np.linalg.norm(v, axis=1, keepdims=True)
    nrm = NRM.copy()
    flip = (nrm * v).sum(1) < 0                                                # two-sided surfaces
    lam = np.clip((nrm * LIGHT).sum(1), 0, 1)
    hv = LIGHT[None] + v; hv /= np.linalg.norm(hv, axis=1, keepdims=True)
    nh = np.clip((nrm * hv).sum(1), 0, 1)
    rim = (1 - np.clip((nrm * v).sum(1), 0, 1)) ** 3
    out = np.empty_like(COL)
    horn, brass, inner = MAT == 0, MAT == 1, MAT == 2
    out[horn] = COL[horn] * (0.30 + 0.85 * lam[horn, None]) + (0.9 * nh[horn] ** 70 + 0.12 * nh[horn] ** 8 + 0.10 * rim[horn])[:, None]
    out[brass] = COL[brass] * (0.25 + 0.90 * lam[brass, None]) + (0.85 * nh[brass] ** 25)[:, None] * np.array([1, 0.93, 0.75])
    out[inner] = COL[inner] * (0.6 + 0.4 * lam[inner, None])
    return np.clip(out, 0, 1)

def scene_for(eye):
    rgb = shade(eye)
    cen = np.vstack([SC_, C]); cov = np.concatenate([SCOV, COV])
    col = np.vstack([np.tile([0.05, 0.04, 0.03], (len(SC_), 1)), rgb])
    op = np.concatenate([SOP, np.full(len(C), 0.97)])
    z = np.zeros(len(cen))
    return splat.Scene(cen, cov, col, op, z, -np.ones(len(cen), int), C, ["X"] * len(C))

def camera(yaw, pitch, fov=24.0):
    cam = splat.Camera(); cam.fov = fov
    cam.target = np.array([0.42, -0.04, 0.15]); cam.yaw, cam.pitch = yaw, pitch
    cam.dist = 0.50 / np.tan(np.radians(fov / 2))
    return cam

FONT = "/usr/share/fonts/truetype/liberation/LiberationSerif-Regular.ttf"
def title(img, text_col, margin=0.06):
    im = Image.fromarray(img, "RGBA")
    x0, y0, x1, y1 = im.getchannel("A").point(lambda a: 255 if a > 6 else 0).getbbox()
    W0 = im.size[0]; mh = int(margin * W0)
    im = im.crop((0, max(0, y0 - mh), W0, min(im.size[1], y1 + mh // 2)))
    w, h = im.size
    th = int(0.105 * W0)
    canvas = Image.new("RGBA", (w, h + th), (0, 0, 0, 0)); canvas.paste(im, (0, 0))
    dr = ImageDraw.Draw(canvas)
    f1 = ImageFont.truetype(FONT, int(W0 * 0.034)); f2 = ImageFont.truetype(FONT, int(W0 * 0.0132))
    def spaced(y, text, font, track):
        widths = [dr.textlength(c, font=font) for c in text]
        total = sum(widths) + track * (len(text) - 1); x = (w - total) / 2
        for c, cw in zip(text, widths):
            dr.text((x, y), c, font=font, fill=text_col); x += cw + track
    spaced(h + int(W0 * 0.012), "SKÅL", f1, W0 * 0.0137)
    spaced(h + int(W0 * 0.062), "SLATER–KOSTER ATOMISTIC LIBRARY", f2, W0 * 0.0041)
    return canvas

if __name__ == "__main__":
    W, H = 3200, 1700
    cam = camera(-38.0, 20.0)
    img = render(scene_for(cam.eye()), cam, W, H)
    Image.fromarray(img, "RGBA").crop(Image.fromarray(img, "RGBA").getchannel("A").getbbox()).save("skal_horn_splat_notitle.png")
    title(img, (43, 35, 28, 255)).save("skal_horn_splat.png")
    title(img, (239, 228, 204, 255)).save("skal_horn_splat_darkbg.png")
    # a turntable to show it is really 3D
    frames = []
    for k in range(60):
        cam = camera(-38.0 + 6 * k, 20.0 + 8 * np.sin(2 * np.pi * k / 60))
        fr = render(scene_for(cam.eye()), cam, 800, 425)
        bg = Image.new("RGBA", (800, 425), (243, 239, 231, 255)); bg.alpha_composite(Image.fromarray(fr, "RGBA"))
        frames.append(bg.convert("RGB").quantize(colors=160, method=Image.Quantize.MEDIANCUT))
    frames[0].save("skal_horn_splat_orbit.gif", save_all=True, append_images=frames[1:], duration=70, loop=0)
    print("done")
