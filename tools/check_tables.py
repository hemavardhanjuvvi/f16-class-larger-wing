"""Check the 2-D tables in data/tp1538_aero.npz against the NASA TP-1538 page scans, digit by digit.

Run: python tools/check_tables.py [folder for a contact sheet of mismatches]     (takes several minutes)

Each printed number is cut into characters and classified against digit examples taken from pages where file and
scan agree. Row alignment is found by sliding the grid. Cells the classifier misreads (mostly scratches over the
digits) are saved to a contact sheet, to be judged by eye. Decimals and signs are compared; the digit before the
decimal point is not.
"""

import io
import sys
from pathlib import Path
import numpy as np
import pymupdf
from PIL import Image, ImageDraw
from scipy import ndimage as ndi

PITCH = 23.7  # printer character spacing at 300 dpi, measured from the scan

ROOT = Path(__file__).parents[1]
D = np.load(ROOT / "data/tp1538_aero.npz")
PAGES = {
    51: ("Cx", 0),
    52: ("Cx", 1),
    53: ("Cx", 2),
    54: ("Cx", 3),
    55: ("Cx", 4),
    56: ("Cx_lef",),
    58: ("Cz", 0),
    59: ("Cz", 1),
    60: ("Cz", 2),
    61: ("Cz", 3),
    62: ("Cz", 4),
    63: ("Cz_lef",),
    65: ("Cm", 0),
    66: ("Cm", 1),
    67: ("Cm", 2),
    68: ("Cm", 3),
    69: ("Cm", 4),
    70: ("Cm_lef",),
    74: ("Cy",),
    75: ("Cy_lef",),
    76: ("Cy_a20",),
    77: ("Cy_a20_lef",),
    78: ("Cy_r30",),
    80: ("Cn", 0),
    81: ("Cn", 1),
    82: ("Cn", 2),
    83: ("Cn_lef",),
    84: ("Cn_a20",),
    85: ("Cn_a20_lef",),
    86: ("Cn_r30",),
    89: ("Cl", 0),
    90: ("Cl", 1),
    91: ("Cl", 2),
    92: ("Cl_lef",),
    93: ("Cl_a20",),
    94: ("Cl_a20_lef",),
    95: ("Cl_r30",),
}
doc = pymupdf.open(next((ROOT / "refs/nasa").glob("TP-1538*.pdf")))


def table(key):
    x = D[key[0]]
    return x[:, :, key[1]] if len(key) > 1 else x


def load(n, flip):
    im = Image.open(
        io.BytesIO(doc[n - 1].get_pixmap(matrix=pymupdf.Matrix(300 / 72, 300 / 72)).tobytes("png"))
    ).convert("L")
    if flip:
        im = im.rotate(180)
    small = im.resize((im.width // 3, im.height // 3))

    def sharp(a):
        b = np.array(small.rotate(a, fillcolor=255))[60:-60, 60:-60] < 128
        return np.var(np.diff(b.sum(1).astype(float)))

    ang = max(np.arange(-8, 8.01, 0.25), key=sharp)
    ang = max(np.arange(ang - 0.25, ang + 0.26, 0.05), key=sharp)
    a = np.array(im.rotate(ang, fillcolor=255, resample=Image.BICUBIC)) < 140
    m = 110
    a[:m] = a[-m:] = 0
    a[:, :m] = a[:, -m:] = 0
    return a


def words(a):
    lab, n = ndi.label(ndi.binary_dilation(a, np.ones((3, 19))))
    return [(s[0].start, s[0].stop, s[1].start, s[1].stop) for s in ndi.find_objects(lab)]


def cells(a, rows):
    """Bounding box of each printed number: {(line, column): box}. Lines run 0..2*rows-1."""
    w = [b for b in words(a) if 14 < b[1] - b[0] < 60 and 85 < b[3] - b[2] < 230]
    if len(w) < 100:
        return {}
    right = np.array([b[3] for b in w])
    mid = np.array([(b[0] + b[1]) / 2 for b in w])

    def cluster(v, gap):
        o = np.argsort(v)
        g = np.split(o, np.where(np.diff(v[o]) > gap)[0] + 1)
        return g

    cols = [g for g in cluster(right, 45) if len(g) >= rows * 0.7]
    cx = [np.median(right[g]) for g in cols]
    if len(cx) < 10:
        return {}
    cx = cx[-10:]
    nlines = 2 * rows
    # anchor lines on the dense columns
    ys = np.sort(mid[np.concatenate(cols[-10:])])
    lines = [np.mean(g) for g in np.split(ys, np.where(np.diff(ys) > 12)[0] + 1) if len(g) >= 5]
    lines = lines[-nlines:]
    if len(lines) < nlines:
        return {}
    out = {}
    for b, r, y in zip(w, right, mid):
        j = int(np.argmin(np.abs(np.array(cx) - r)))
        i = int(np.argmin(np.abs(np.array(lines) - y)))
        if abs(cx[j] - r) < 45 and abs(lines[i] - y) < 14:
            out[i, j] = b
    return out


def glyphs(a, box):
    y0, y1, x0, x1 = box
    s = a[max(y0 - 2, 0) : y1 + 2, x0:x1]
    xs = np.where(s.sum(0) > 0)[0]
    if len(xs) == 0:
        return []
    r = x0 + xs[-1] + 1
    ys = np.where(a[y0:y1, r - 118 : r].sum(1) > 1)[0]
    if len(ys) == 0:
        return []
    t, b = y0 + ys[0], y0 + ys[-1] + 1
    out = []
    for k in range(5):
        e = r + 2 - int(round((4 - k) * PITCH))
        c = a[t:b, e - 21 : e + 1].astype(float)
        if c.size == 0 or c.shape[1] < 20:
            return []
        g = np.array(Image.fromarray((c * 255).astype("uint8")).resize((14, 20), Image.BILINEAR)) / 255
        out.append(ndi.gaussian_filter(g, 0.8))
    return out


def norm(g):
    z = np.array(g).reshape(len(g), -1)
    z = z - z.mean(1, keepdims=True)
    return z / (np.linalg.norm(z, axis=1, keepdims=True) + 1e-9)


def templates():
    G, L = [], []
    for n in (58, 59, 60, 61, 63, 65, 66, 67, 68, 70):
        T = table(PAGES[n])
        for flip in (False, True):
            a = load(n, flip)
            c = cells(a, T.shape[0])
            g1, l1 = [], []
            for (i, j), box in c.items():
                if i % 2 == 0 and j == 9:
                    continue
                g = glyphs(a, box)
                if len(g) == 5:
                    g1 += g
                    l1 += [int(q) for q in f"{abs(T[i // 2, j if i % 2 == 0 else 9 + j]):.5f}".split(".")[1][:5]]
            if len(g1) < 500:
                continue
            Z, l1 = norm(g1), np.array(l1)
            tm = norm([np.median(Z[l1 == d], 0) for d in range(10)])
            if ((Z @ tm.T).argmax(1) == l1).mean() > 0.9:
                G.append(Z)
                L.append(l1)
                break
    Z, L = np.concatenate(G), np.concatenate(L)
    # several examples per digit: k-means-like averaging by page keeps print variation
    return Z, L


def allcells(a, fixed_pitch):
    w = [b for b in words(a) if 14 < b[1] - b[0] < 60 and 85 < b[3] - b[2] < 235]
    R = np.array([b[3] for b in w], float)
    y = np.array([(b[0] + b[1]) / 2 for b in w])

    def pick(v0, gap, k):
        o = np.sort(v0)
        return [np.median(g) for g in np.split(o, np.where(np.diff(o) > gap)[0] + 1) if len(g) >= k]

    best = None
    for s in np.arange(-0.05, 0.0501, 0.001):
        q = np.sort(y - s * R)
        d = np.diff(q)
        sc = np.sort(d)[-45:].sum()
        if best is None or sc > best[0]:
            best = (sc, s)
    s = best[1]
    yy = y - s * R
    lines = pick(yy, 9, 4)
    b2 = None
    for t in np.arange(-0.05, 0.0501, 0.002):
        q = np.sort(R - t * y)
        sc = np.sort(np.diff(q))[-12:].sum()
        if b2 is None or sc > b2[0]:
            b2 = (sc, t)
    RR = R - b2[1] * y
    cols = pick(RR, 30, 10)
    if fixed_pitch:
        P = np.median(np.diff(lines))
        y0 = lines[len(lines) // 2]
        L0 = np.array(lines)
        k = np.round((L0 - y0) / P)
        P, y0 = np.polyfit(k, L0, 1)
        lo = int(k.min())
        lines = [y0 + P * q for q in range(lo, int(k.max()) + 1)]
    return (
        [
            (int(np.argmin(np.abs(np.array(lines) - q))), int(np.argmin(np.abs(np.array(cols) - c))), b)
            for b, q, c in zip(w, yy, RR)
        ],
        len(lines),
        len(cols),
        (round(s, 3), round(b2[1], 3)),
    )


if __name__ == "__main__":
    Z, L = templates()
    tot = read = good = 0
    miss = []
    signs = []
    seen = {}
    for n, key in PAGES.items():
        T = table(key)
        best = None
        for flip, fp in ((False, 0), (False, 1), (True, 0), (True, 1)):
            a = load(n, flip)
            C, nl, nc, sh = allcells(a, fp)
            G = []
            W = []
            for i, j, b in C:
                g = glyphs(a, b)
                if len(g) == 5:
                    G += g
                    W.append((i, j, b))
            S = norm(G) @ Z.T
            sc = np.stack([np.sort(S[:, L == d], 1)[:, -15:].mean(1) for d in range(10)], 1)
            val = sc.argmax(1).reshape(-1, 5) @ np.array([0.1, 0.01, 1e-3, 1e-4, 1e-5])
            o = np.sort(sc, 1)
            cf = (o[:, -1] - o[:, -2]).reshape(-1, 5).min(1)
            for di in range(-6, 7):
                for dj in range(-3, 4):
                    m = 0
                    hit = {}
                    for (i, j, b), x, c in zip(W, val, cf):
                        I, J = i + di, j + dj
                        if not (0 <= I < 2 * T.shape[0] and 0 <= J < 10) or (I % 2 == 0 and J == 9):
                            continue
                        t = T[I // 2, J if I % 2 == 0 else 9 + J]
                        ok = abs(abs(t) % 1 - x) < 1.5e-5
                        m += ok
                        hit[(I // 2, J if I % 2 == 0 else 9 + J)] = (
                            ok,
                            x,
                            c,
                            a[b[0] - 6 : b[1] + 6, max(b[3] - 205, 0) : b[3] + 6],
                        )
                    if best is None or m > best[0]:
                        best = (m, hit, nl, nc, sh)
        m, hit, nl, nc, sh = best
        tot += T.size
        read += len(hit)
        g = sum(h[0] for h in hit.values())
        good += g
        print(n, key, "lines", nl, "cols", nc, sh, f"read {len(hit)}/{T.size} match {g / len(hit):.1%}", flush=True)
        ax = D["alpha1"] if T.shape[0] == 20 else D["alpha2"]
        for (i, j), h in hit.items():
            c = h[3]
            w = c.shape[1]
            neg = c[10:-10, max(w - 6 - 172, 0) : w - 6 - 146].mean() if w >= 178 else 0
            signs.append((n, key, ax[i], D["beta1"][j], T[i, j], neg, c))
        seen[key] = set(hit)
        miss += [(n, key, ax[i], D["beta1"][j], T[i, j], h[1], h[3], h[2]) for (i, j), h in hit.items() if not h[0]]
    print("cells", tot, "read", read, "digits match", good, "to judge by eye", len(miss))
    s = [q for q in signs if q[4] != 0 and (q[1][0] != "Cz" or abs(q[4]) < 1)]
    odd = [q for q in s if (q[5] > 0.12) != (q[4] < 0)]
    print("signs checked", len(s), "to judge by eye", len(odd))
    if len(sys.argv) > 1:
        for name, group in (("digits", [(t[4], t[6]) for t in miss]), ("signs", [(t[4], t[6]) for t in odd])):
            sheet = Image.new("L", (6 * 330, (len(group) // 6 + 1) * 48), 255)
            d = ImageDraw.Draw(sheet)
            for k, (val, crop) in enumerate(group):
                x, y = k % 6 * 330, k // 6 * 48
                sheet.paste(Image.fromarray(((~crop) * 255).astype("uint8")), (x + 105, y))
                d.text((x, y + 8), f"{val:.4f}", fill=0, font_size=20)
            sheet.save(Path(sys.argv[1]) / f"check_{name}.png")
