"""The wing box: spars, ribs and skins as a shell mesh, load transfer from the air pressures, and thickness sizing.

Inches, pounds, psi. x aft, y right, z up, in the CFD's coordinates. Skins are placed half their thickness inside the outer shape.
Spars run along lines of constant chord fraction, so they fan together towards the tip; every second one stops at a rib part-way out.
"""

from dataclasses import dataclass
import numpy as np
from scipy.sparse import csr_matrix
from cad.dimensions import airfoil
from wings.aircraft import PLANFORMS

G = 386.09


@dataclass
class Layout:
    aircraft: str = "larger"
    bays: int = 12  # chordwise bays between spars at the root; must be even
    front: float = 0.16  # chord fraction of the front spar (behind the leading-edge flap)
    rear: float = 0.78  # rear spar (ahead of the flaperon hinge at 79%)
    root: float = 41.5 / 12  # ft; buttline of the wing-to-body joint, as on the F-16 (AFWAL-TR-88-3041)
    ribs: tuple = (0.0, 0.20, 0.40, 0.60, 0.80, 1.0)  # fractions of the span from joint to tip
    half_from: int = 3  # from this rib outboard, every second spar is gone
    per_bay: int = 2  # elements across a bay
    size: float = 5.0  # target element length along the span, in
    deep: int = 2  # elements through the depth of a web
    chord_zones: int = 3
    joints: tuple = (
        4,
        6,
        8,
        10,
    )  # spars bolted to the body frames, counted from the front; () = the whole root edge held
    joint_width: float = 6.0  # in; length of skin edge each fitting grips
    joint_zone: float = 7.0  # in; thickened skin and web pads beside the fittings (one element row on the sizing mesh)
    root_zone: float = 0.10  # thicker skin zone next to the joint, fraction of the span

    @property
    def pf(self):
        return PLANFORMS[self.aircraft]

    @property
    def tip(self):
        return self.pf.span / 2 - 0.12

    def y_rib(self):
        return np.array([self.root + f * (self.tip - self.root) for f in self.ribs]) * 12

    def le(self, y):
        return (self.pf.wing[2](np.asarray(y) / 12) + 2.5) * 12

    def chord(self, y):
        return (self.pf.wing[3](np.asarray(y) / 12) - self.pf.wing[2](np.asarray(y) / 12)) * 12


def _section():
    xz = np.array(airfoil())
    i = int(np.argmin(xz[:, 0]))
    up, lo = xz[: i + 1][::-1], xz[i:]
    if up[len(up) // 2, 1] < lo[len(lo) // 2, 1]:
        up, lo = lo, up
    return lambda s: np.interp(s, up[:, 0], up[:, 1]), lambda s: np.interp(s, lo[:, 0], lo[:, 1])


UP, LO = _section()
ZWING = 8.359 * 12


class Box:
    """Mesh of 8-node quads. Every quad belongs to a zone; a zone has one thickness."""

    def __init__(self, lay: Layout, t=None):
        self.lay = lay
        L = lay
        yr = L.y_rib()
        self.nx = L.bays * L.per_bay
        ny = [max(2, int(round((b - a) / L.size))) for a, b in zip(yr, yr[1:])]
        e = [yr[0]]
        ny[0] = 2 * max(1, ny[0] // 2)
        for (a, b), n in zip(zip(yr, yr[1:]), ny):
            e += list(np.linspace(a, b, n + 1)[1:])
        self.ye = np.array(e)
        self.ribj = np.cumsum([0] + ny)
        self.s = np.linspace(L.front, L.rear, self.nx + 1)
        self.key, self.quads, self.zone, self.names = {}, [], [], []
        zid = {}

        def zone(name):
            if name not in zid:
                zid[name] = len(self.names)
                self.names.append(name)
            return zid[name]

        def node(i, j, k):
            return self.key.setdefault((i, j, k), len(self.key))  # doubled grid indices: chord, span, depth

        def quad(a, z):  # a = 8 index triples
            self.quads.append([node(*q) for q in a])
            self.zone.append(zone(z))

        ring = lambda f: [f(0, 0), f(2, 0), f(2, 2), f(0, 2), f(1, 0), f(2, 1), f(1, 2), f(0, 1)]
        D = 2 * L.deep
        bay = lambda j: int(np.searchsorted(self.ribj, j, side="right") - 1)
        for j in range(len(self.ye) - 1):
            for i in range(self.nx):
                c = i * L.chord_zones // self.nx
                for k, n in ((D, "upper"), (0, "lower")):
                    quad(
                        ring(lambda p, q: (2 * i + p, 2 * j + q, k)),
                        f"{n} skin {'J' if self.ye[j + 1] <= yr[0] + L.joint_zone + 0.1 else 'R' if self.ye[j + 1] <= yr[0] + L.root_zone * (yr[-1] - yr[0]) + 0.1 else bay(j)} {c}",
                    )
            for b in range(L.bays + 1):
                if bay(j) >= L.half_from and b % 2:
                    continue
                n = "front" if b == 0 else "rear" if b == L.bays else "inner"
                for k in range(L.deep):
                    quad(
                        ring(lambda p, q: (2 * b * L.per_bay, 2 * j + p, 2 * k + q)),
                        f"{n} spar {'J' if self.ye[j + 1] <= yr[0] + L.joint_zone + 0.1 else bay(j)}",
                    )
        for r, j in enumerate(self.ribj):
            for i in range(self.nx):
                for k in range(L.deep):
                    quad(ring(lambda p, q: (2 * i + p, 2 * j, 2 * k + q)), f"rib {r}")
        self.quads, self.zone = np.array(self.quads), np.array(self.zone)
        self.ijk = np.array(list(self.key))
        self.kind = np.array([n.split()[0 if "rib" in n else 1] for n in self.names])
        start = dict(skin=0.25, spar=0.10, rib=0.08)
        self.t = np.array([start[k] for k in self.kind]) if t is None else np.array(t, float)
        self.place()

    def grid(self, j):
        return np.interp(j / 2, np.arange(len(self.ye)), self.ye)

    def frac(self, i):
        return np.interp(i / 2, np.arange(self.nx + 1), self.s)

    def place(self):
        """Node positions, skins moved in by half the local thickness."""
        i, j, k = self.ijk.T
        y, s = self.grid(j), self.frac(i)
        c = self.lay.chord(y)
        D = 2 * self.lay.deep
        off = {}
        for face, kk in (("upper", D), ("lower", 0)):
            w, h = np.zeros(len(i)), np.zeros(len(i))
            for q, z in zip(self.quads, self.zone):
                if self.names[z].startswith(face):
                    w[q] += 1
                    h[q] += self.t[z]
            off[kk] = {(a, b): v for a, b, d, v in zip(i, j, k, h / np.maximum(w, 1) / 2) if d == kk}
        zu = ZWING + UP(s) * c - np.array([off[D].get((a, b), 0) for a, b in zip(i, j)])
        zl = ZWING + LO(s) * c + np.array([off[0].get((a, b), 0) for a, b in zip(i, j)])
        self.nodes = np.column_stack([self.lay.le(y) + s * c, y, zl + (zu - zl) * k / D])
        self.depth = zu - zl
        self.corner = self.quads[:, :4]
        p = self.nodes[self.corner]
        self.area = np.linalg.norm(np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 1]), axis=1) / 2
        return self

    def weight(self, rho):
        w = self.area * self.t[self.zone] * rho
        return {k: float(w[self.kind[self.zone] == k].sum()) for k in ("skin", "spar", "rib")}

    def fixed(self):
        i, j, k = self.ijk.T
        edge = j == 0
        if self.lay.joints:
            c = float(self.lay.chord(self.ye[0]))
            at = np.array([self.frac(2 * b * self.lay.per_bay) for b in self.lay.joints])
            edge &= np.abs(self.frac(i)[:, None] - at).min(1) * c <= self.lay.joint_width / 2 + 1e-6
        return [(np.flatnonzero(edge), (1, 2, 3))]

    def volume(self):
        """Inside volume of the box, in3 (one side)."""
        A = [np.trapezoid((UP(self.s) - LO(self.s)) * c * c, self.s) for c in self.lay.chord(self.ye)]
        return float(np.trapezoid(A, self.ye))

    # ---- loads ----
    def spread(self, pts, F):
        """Put point forces on the mesh so that total force and moment are kept. pts in inches. Points on the box go to the skin element below or
        above them; points ahead of the front spar or behind the rear one go to that spar and one a third of the box away, as a hinge would."""
        tag = (len(pts), float(pts.sum()))
        if getattr(self, "_tag", None) != tag:
            self._tag, self._map = tag, self.transfer(pts)
        return self._map @ F

    def transfer(self, pts):
        L = self.lay
        y = np.clip(pts[:, 1], self.ye[0], self.ye[-1])
        s = (pts[:, 0] - L.le(y)) / L.chord(y)
        zm = ZWING + (UP(np.clip(s, 0, 1)) + LO(np.clip(s, 0, 1))) / 2 * L.chord(y)
        D = 2 * L.deep
        j = np.clip(np.searchsorted(self.ye, y, side="right") - 1, 0, len(self.ye) - 2)
        eta = 2 * (y - self.ye[j]) / (self.ye[j + 1] - self.ye[j]) - 1
        far = 2 * (self.nx // 3)
        index = np.full(self.ijk.max(0) + 1, -1)
        index[tuple(self.ijk.T)] = np.arange(len(self.ijk))
        si = np.clip(s, L.front, L.rear)
        i = np.clip(np.searchsorted(self.s, si, side="right") - 1, 0, self.nx - 1)
        xi = 2 * (si - self.s[i]) / (self.s[i + 1] - self.s[i]) - 1
        r, c, v = [], [], []

        def add(m, i2, j2, k2, w):
            n = index[i2, j2, k2]
            assert (n >= 0).all()
            r.append(n)
            c.append(m)
            v.append(w)

        m = np.flatnonzero((s >= L.front) & (s <= L.rear))
        a, b, k = xi[m], eta[m], np.where(pts[m, 2] > zm[m], D, 0)
        for (p, q), w in zip(
            [(0, 0), (2, 0), (2, 2), (0, 2), (1, 0), (2, 1), (1, 2), (0, 1)],
            [
                (1 - a) * (1 - b) * (-a - b - 1) / 4,
                (1 + a) * (1 - b) * (a - b - 1) / 4,
                (1 + a) * (1 + b) * (a + b - 1) / 4,
                (1 - a) * (1 + b) * (-a + b - 1) / 4,
                (1 - a * a) * (1 - b) / 2,
                (1 + a) * (1 - b * b) / 2,
                (1 - a * a) * (1 + b) / 2,
                (1 - a) * (1 - b * b) / 2,
            ],
        ):
            add(m, 2 * i[m] + p, 2 * j[m] + q, k, w)
        for m, near, away in (
            (np.flatnonzero(s < L.front), 0, far),
            (np.flatnonzero(s > L.rear), 2 * self.nx, 2 * self.nx - far),
        ):
            sa, sb = self.frac(near), self.frac(away)
            w = (s[m] - sb) / (sa - sb)
            e = eta[m]
            for ii, wi in ((near, w), (away, 1 - w)):
                for q, h in ((0, e * (e - 1) / 2), (1, 1 - e * e), (2, e * (e + 1) / 2)):
                    for k in (0, D):
                        add(m, np.full(len(m), ii), 2 * j[m] + q, np.full(len(m), k), wi * h / 2)
        return csr_matrix(
            (np.concatenate(v), (np.concatenate(r), np.concatenate(c))), shape=(len(self.nodes), len(pts))
        )

    def structure_mass(self, rho):
        """Node weights of the structure itself, lb."""
        w = np.zeros(len(self.nodes))
        np.add.at(w, self.quads.ravel(), np.repeat(self.area * self.t[self.zone] * rho / 8, 8))
        return w

    def fluid(self, pounds):
        """Fuel as node weights, by local depth."""
        w = np.zeros(len(self.nodes))
        k = self.ijk[:, 2]
        ok = np.isin(k, (0, 2 * self.lay.deep))
        w[ok] = self.depth[ok] * self.lay.chord(self.nodes[ok, 1])
        return w * pounds / w.sum()


# ---- local strength and buckling rules ----
def panel_reserve(E, t, b, sc, tau, ks_comp=3.62, ks_shear=4.83):
    """Reserve factor of a long simply supported panel, width b, under edge compression sc and shear tau: Rc + Rs^2 = 1."""
    rc, rs = np.maximum(sc, 0) / (ks_comp * E * (t / b) ** 2), np.abs(tau) / (ks_shear * E * (t / b) ** 2)
    return 2 / (rc + np.sqrt(rc**2 + 4 * rs**2) + 1e-9)
