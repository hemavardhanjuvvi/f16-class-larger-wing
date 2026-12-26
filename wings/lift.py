"""Linear lifting-surface theory for flat planforms: a vortex lattice below Mach 1 and a Carlson-type grid method above it.

Both return the lift slope per radian (on the planform's reference area) and the neutral point (ft aft of the origin).
"""

import numpy as np


def subsonic(pf, mach=0.0, n=26, nc=8):
    """Vortex lattice with the Prandtl-Glauert stretch. Also returns the span efficiency of the flat-plate loading."""
    beta = np.sqrt(1 - mach**2)
    A, B, C, area_w, seg = [], [], [], [], []
    for k, (y0, y1, chords) in enumerate(pf.strips(n)):
        for l0, l1, t0, t1 in chords:
            m = max(3, int(round(nc * ((t0 + t1) - (l0 + l1)) / 2 / 12)))  # about even panel length
            f = (np.arange(m) + 0.25) / m
            g = (np.arange(m) + 0.75) / m
            ym = (y0 + y1) / 2
            lm, tm = (l0 + l1) / 2, (t0 + t1) / 2
            for i in range(m):
                A.append(((l0 + f[i] * (t0 - l0)) / beta, y0))
                B.append(((l1 + f[i] * (t1 - l1)) / beta, y1))
                C.append(((lm + g[i] * (tm - lm)) / beta, ym))
                seg.append(k)
                area_w.append(y1 - y0)
    A, B, C, dy, seg = map(np.array, (A, B, C, area_w, seg))

    def wash(A, B):
        """Downwash at the control points from unit horseshoes with bound leg A to B and legs running aft."""
        x, y = C[:, None, 0], C[:, None, 1]
        x1, y1, x2, y2 = x - A[:, 0], y - A[:, 1], x - B[:, 0], y - B[:, 1]
        r1, r2 = np.hypot(x1, y1), np.hypot(x2, y2)
        cr = x1 * y2 - x2 * y1
        r0x, r0y = (B - A).T
        d = np.where(np.abs(cr) < 1e-9, np.inf, cr)
        bound = ((r0x * x1 + r0y * y1) / r1 - (r0x * x2 + r0y * y2) / r2) / d
        return (bound - (1 + x1 / r1) / y1 + (1 + x2 / r2) / y2) / (4 * np.pi)

    flip = np.array([1, -1.0])
    K = wash(A, B) + wash(B * flip, A * flip)
    gam = np.linalg.solve(K, -np.ones(len(C)))  # unit angle of attack, unit speed
    gam *= np.sign(gam @ dy)
    lift = 2 * 2 * (gam * dy).sum() / pf.sref  # both sides; the 1/beta of Prandtl-Glauert cancels the stretched area
    xq = (A[:, 0] + B[:, 0]) / 2 * beta
    xnp = (gam * dy * xq).sum() / (gam * dy).sum()
    # span efficiency from the wake (Trefftz plane)
    e = np.array([[a, b] for a, b, _ in pf.strips(n)])
    G = np.bincount(seg, gam, len(e))
    ym = e.mean(1)
    w = np.zeros(len(e))
    for s in (1, -1):
        a, b = (e[:, 0], e[:, 1]) if s > 0 else (-e[:, 1], -e[:, 0])
        w += (G * (1 / (ym[:, None] - a) - 1 / (ym[:, None] - b))).sum(1) / (2 * np.pi)
    cl = 2 * 2 * (G * (e[:, 1] - e[:, 0])).sum() / pf.sref
    cdi = 2 * (G * w * (e[:, 1] - e[:, 0])).sum() / pf.sref
    return lift, xnp, cl**2 / (np.pi * pf.span**2 / pf.sref * abs(cdi))


def supersonic(pf, mach, n=60):
    """Middleton-Carlson numerical method (NASA TN D-2570) for a flat plate of arbitrary planform.

    The grid has square cells in (x, beta y). Pressures are averaged with the cell ahead, as that report recommends.
    """
    beta = np.sqrt(mach**2 - 1)
    h = beta * pf.span / 2 / n
    N = np.arange(-n, n + 1)  # half-cells at the tips are handled by the edge fractions
    y = np.abs(N) * h / beta
    y = np.where(np.abs(N) == n, y - 0.25 * h / beta, y)
    wide = np.where(np.abs(N) == n, 0.5, 1.0)
    st = pf.strips(200)
    seg = []
    for v in y:
        for a, b, ch in st:
            if a <= v <= b + 1e-9:
                t = (v - a) / (b - a)
                seg.append([((l0 + t * (l1 - l0)) / h, (t0 + t * (t1 - t0)) / h) for l0, l1, t0, t1 in ch])
                break
    x0 = min(s[0][0] for s in seg)
    x1 = max(c[1] for s in seg for c in s)
    L = int(np.ceil(x1 - x0)) + 1
    frac = np.zeros((L, len(N)))
    first = np.full((L, len(N)), np.nan)
    for j, s in enumerate(seg):
        for a, b in s:
            lo = np.arange(L)
            f = np.clip(np.minimum(lo + 1, b - x0) - np.maximum(lo, a - x0), 0, 1)
            frac[:, j] += f
            for i in np.nonzero(f > 0)[0]:
                first[i, j] = i + 1 - (a - x0) if i + 1 - (a - x0) > 0 else np.nan
    dl = np.arange(0, L)
    dn = np.arange(-2 * n, 2 * n + 1)
    l5 = dl[:, None] + 0.5

    def term(q):
        return np.sqrt(np.maximum(l5**2 - q**2, 0)) / (l5 * np.where(np.abs(q) < 1e-9, np.nan, q))

    R = np.nan_to_num(term(dn[None] - 0.5) - term(dn[None] + 0.5)) * (np.abs(dn)[None] <= dl[:, None])
    cp, raw = np.zeros((L, len(N))), np.zeros((L, len(N)))
    idx = N[:, None] - N[None] + 2 * n  # influence of column m on column j
    on = frac > 0
    for i in range(L):
        if not on[i].any():
            continue
        S = np.zeros(len(N))
        if i:
            S = np.einsum("lm,ljm->j", (cp * frac)[:i] * 1.0, R[i - np.arange(i)][:, idx])
        raw[i] = np.where(on[i], 4 / beta + S / np.pi, 0)
        prev = np.where(on[i - 1], raw[i - 1], np.nan) if i else np.full(len(N), np.nan)
        cp[i] = np.where(on[i], np.where(np.isnan(prev), raw[i], (raw[i] + prev) / 2), 0)
    f = cp * frac * wide
    area = h * h / beta
    xc = (np.arange(L) + 0.5 + x0) * h
    return f.sum() * area / pf.sref, (f.sum(1) * xc).sum() / f.sum()
