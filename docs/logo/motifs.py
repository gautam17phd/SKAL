# Norwegian motifs for the horn: acanthus scroll carving (akantusskurd) and a dragon head (dragestil).
# Executed inside horn_no.py; uses its globals (surf, curve, tangent, normal, radius, carve, out, P).


def _arclen(s0, s1, n=200):
    c = curve(np.linspace(s0, s1, n))
    return np.linalg.norm(np.diff(c, axis=0), axis=1).sum()


def _leaf(base, ang, L, wid, curl, lobes=3):
    """lobed acanthus leaf in design coords: outline (closed) and vein."""
    u = np.linspace(0, 1, 60)
    th = ang + curl * u ** 1.6
    d = np.stack([np.cos(th), np.sin(th)], 1)
    centre = base + L * np.cumsum(np.vstack([[0, 0], d[1:] * np.diff(u)[:, None]]), axis=0)
    t = np.gradient(centre, axis=0); t /= np.linalg.norm(t, axis=1, keepdims=True) + 1e-12
    nrm = np.stack([-t[:, 1], t[:, 0]], 1)
    hw = wid * np.sin(np.pi * u) ** 0.7 * (1 - 0.55 * u)
    lob = 1 + 0.45 * np.abs(np.sin(lobes * np.pi * u)) ** 0.6
    left = centre + (hw * lob)[:, None] * nrm
    right = centre - (0.75 * hw)[:, None] * nrm
    outline = np.vstack([left, right[::-1], left[:1]])
    return outline, centre, left, right


def acanthus(s0, s1, nwave=None, thmax=1.3, w=2.0, hatch=True, **k):
    """running acanthus scroll (akantusranke): alternating volutes joined by one stem, leaves on each volute."""
    Lpx = _arclen(s0, s1)
    r = float(radius(0.5 * (s0 + s1)))
    X = Lpx / r                                      # design coords: x in [0, X], y in [-1, 1]

    def emit(pts, ww=w):
        pts = np.asarray(pts)
        st = np.stack([s0 + (s1 - s0) * np.clip(pts[:, 0] / X, 0, 1), np.clip(pts[:, 1], -0.98, 0.98) * thmax], 1)
        carve(st, ww, **k)

    R, yc = 0.68, 0.24
    nv = max(2, int(round((X - 0.3) / 0.85)))
    print('acanthus band X =', round(X, 2), 'volutes', nv)
    dx = (X - 2 * 0.25) / nv
    xs = 0.25 + dx * (np.arange(nv) + 0.5)
    # stem: through the bottom of upper volutes and the top of lower ones
    x = np.linspace(0.05, X - 0.05, 500)
    stem_y = (yc - R) * np.cos(np.pi * (x - xs[0]) / dx)          # below the upper volutes, above the lower
    emit(np.stack([x, stem_y], 1), 1.4 * w)
    for i, xc in enumerate(xs):
        up = (i % 2 == 0)
        C = np.array([xc + 0.10 * dx, yc if up else -yc])
        # the volute leaves the stem tangentially and winds inward 1.6 turns
        start = np.array([xc, stem_y[np.argmin(np.abs(x - xc))]])
        R0 = np.linalg.norm(start - C)
        ph0 = np.arctan2(start[1] - C[1], start[0] - C[0])
        sense = 1 if up else -1
        ph = ph0 + sense * np.linspace(0, 1.6 * 2 * np.pi, 220)
        rr = R0 * np.exp(-0.13 * np.abs(ph - ph0))
        sp = C + np.stack([rr * np.cos(ph), rr * np.sin(ph)], 1)
        emit(sp, 1.2 * w)
        e = sp[-1]
        t = np.linspace(0, 2 * np.pi, 24)
        emit(e + 0.06 * np.stack([np.cos(t), np.sin(t)], 1), 0.9 * w)          # berry
        # leaves: curl outward from the first turn, on the side away from the band edge
        for f, L, wd in ((0.05, 0.40, 0.15), (0.15, 0.38, 0.15), (0.25, 0.34, 0.13), (0.35, 0.28, 0.11), (0.45, 0.22, 0.09)):
            j = int(f * (len(sp) - 1))
            p = sp[j]
            out_dir = np.arctan2(p[1] - C[1], p[0] - C[0])
            ang = out_dir + np.pi - sense * 0.75          # into the volute, leaning back
            outline, ctr, left, right = _leaf(p, ang, L, wd, curl=sense * 1.0)
            emit(outline, 0.8 * w)
            emit(ctr[:44], 0.5 * w)
            if hatch:
                for jj in range(10, 50, 8):
                    emit([ctr[jj], ctr[jj] + 0.65 * (left[jj] - ctr[jj])], 0.4 * w)
        # sheath leaf where the volute branches off, pointing back along the stem toward the edge
        outline, ctr, left, right = _leaf(start, np.pi - sense * 0.9, 0.42, 0.14, curl=-sense * 1.0)
        emit(outline, 0.8 * w); emit(ctr[:44], 0.5 * w)
        if hatch:
            for jj in range(10, 50, 8):
                emit([ctr[jj], ctr[jj] + 0.65 * (left[jj] - ctr[jj])], 0.4 * w)


def _catmull(pts, closed=True):
    pts = np.asarray(pts, float)
    n = len(pts)
    d = f"M{pts[0][0]:.1f},{pts[0][1]:.1f} "
    rng_ = range(n) if closed else range(n - 1)
    for i in rng_:
        p0, p1, p2, p3 = pts[(i - 1) % n], pts[i], pts[(i + 1) % n], pts[(i + 2) % n]
        if not closed:
            p0 = pts[max(i - 1, 0)]; p3 = pts[min(i + 2, n - 1)]
        c1 = p1 + (p2 - p0) / 6; c2 = p2 - (p3 - p1) / 6
        d += f"C{c1[0]:.1f},{c1[1]:.1f} {c2[0]:.1f},{c2[1]:.1f} {p2[0]:.1f},{p2[1]:.1f} "
    return d + ("Z" if closed else "")


def dragon_head(scale=1.75):
    """stave-church style dragon head (dragestil) at the tip, in gold."""
    o = curve(1.0) - tangent(1.0) * 2
    fx = tangent(1.0)
    up = normal(1.0)                                  # crown of the head on the outer (convex) side
    up = -up if up[1] > 0 else up                     # crown faces upward on screen
    T = lambda pts: [o + scale * (x * fx + y * up) for x, y in pts]
    head = [(0, 10), (12, 13), (24, 21), (38, 22), (52, 17), (66, 15), (78, 14), (83, 9), (76, 5),
            (50, 3), (70, -2), (79, -8), (73, -13), (52, -12), (32, -15), (14, -12), (0, -10)]
    mane = [[(20, 18), (10, 28), (-2, 30), (4, 36), (14, 34), (24, 24)],
            [(30, 21), (24, 34), (12, 42), (20, 46), (30, 40), (36, 26)],
            [(40, 21), (40, 34), (34, 44), (44, 44), (48, 32), (46, 22)]]
    for m in mane:                                    # mane flames behind the head
        out.append(f'<path d="{_catmull(T(m))}" fill="url(#goldtxt)" stroke="#5a3a10" stroke-width="1.6"/>')
    out.append(f'<path d="{_catmull(T(head))}" fill="url(#goldtxt)" stroke="#5a3a10" stroke-width="2"/>')
    # mouth interior and tongue
    mouth = [(50, 3), (74, 3), (76, -3), (52, -1)]
    out.append(f'<path d="{_catmull(T(mouth))}" fill="#5a2a10" stroke="#3a1a08" stroke-width="1"/>')
    tq = np.linspace(0, 1, 30)
    tongue = [(54 + 22 * t, 0.5 - 2 * np.sin(np.pi * t) - 10 * t ** 2) for t in tq]
    tp = T(tongue)
    out.append(f'<polyline points="{P(tp)}" fill="none" stroke="#b8341d" stroke-width="{2.6*scale:.1f}" stroke-linecap="round"/>')
    # snout curl, eye, brow, jaw lines, scales on the neck
    ph = np.linspace(0, 1.7 * np.pi, 40); rr = 5.5 * np.exp(-0.25 * ph)
    curl = [(80 + rr_ * np.cos(p_ + 1.2) - 2, 15 + rr_ * np.sin(p_ + 1.2)) for rr_, p_ in zip(rr, ph)]
    out.append(f'<polyline points="{P(T(curl))}" fill="none" stroke="#5a3a10" stroke-width="1.6"/>')
    e = T([(42, 13)])[0]
    out.append(f'<circle cx="{e[0]:.1f}" cy="{e[1]:.1f}" r="{4.2*scale:.1f}" fill="#fff4cf" stroke="#5a3a10" stroke-width="1.6"/>')
    out.append(f'<circle cx="{e[0]:.1f}" cy="{e[1]:.1f}" r="{1.8*scale:.1f}" fill="#2a1408"/>')
    for line in ([(32, 17), (40, 19.5), (50, 18)], [(46, 9), (62, 8), (74, 9)], [(30, -8), (48, -8), (66, -8)],
                 [(10, 6), (14, 0), (10, -6)], [(18, 7), (22, 0), (18, -7)], [(26, 8), (30, 1), (26, -8)]):
        out.append(f'<path d="{_catmull(T(line), closed=False)}" fill="none" stroke="#5a3a10" stroke-width="1.3" stroke-opacity="0.85"/>')
