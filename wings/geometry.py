"""Planforms of the three aircraft (and NASA's Falcon 21 test shape) as spanwise strips. Feet; x aft, y right.

Each planform is a list of parts (y0, y1, le, te): between two buttlines, le(y) and te(y) give leading and trailing edge.
The body, strake and tail are included as flat plates, as NASA's linear-theory studies of the same aircraft do.
"""

from dataclasses import dataclass, field
from pathlib import Path
import numpy as np
import yaml

ROOT = Path(__file__).parents[1]
SPEC = yaml.safe_load((ROOT / "data/aircraft.yaml").read_text(encoding="utf8"))
tan = lambda d: np.tan(np.radians(d))


@dataclass
class Planform:
    name: str
    sref: float  # reference area, ft2
    span: float
    cref: float  # reference chord, ft
    xref: float  # x of the published moment reference
    parts: list = field(repr=False)
    wing: tuple = field(repr=False, default=())  # exposed main wing: (y0, y1, le, te, thickness ratio(y))
    root_y: float = 0.0  # buttline where the exposed wing starts
    body_stretch: float = 0.0  # ft added to the fuselage ahead of the wing trailing edge
    htail: bool = True

    def strips(self, n=26):
        """Strip edges and, for each strip, its chord segments [(le0, le1, te0, te1)]."""
        ys = sorted({0.0, *(round(p[i], 9) for p in self.parts for i in (0, 1))})
        h = self.span / 2 / n
        e = [0.0]
        for a, b in zip(ys, ys[1:]):
            e += list(np.linspace(a, b, max(1, int(round((b - a) / h))) + 1)[1:])
        out = []
        for a, b in zip(e, e[1:]):
            m, d = (a + b) / 2, 1e-7
            out.append(
                (a, b, [(p[2](a + d), p[2](b - d), p[3](a + d), p[3](b - d)) for p in self.parts if p[0] < m < p[1]])
            )
        return out


def body_edge():
    """Leading edge of the flat body and strake: x where the traced outline first reaches half-width y."""
    o, k = SPEC["outer_shape"], SPEC["baseline"]["model_scale"] / 12
    m = [(s[0], s[1]) for s in o["main_body"]["sections"] if s[0] < 5.5] + [
        (s[0], s[1]) for s in o["strake_shelf"]["sections"] if 6 <= s[0] <= 17.1
    ]
    y = np.maximum.accumulate([q[1] * k for q in m]) + 1e-9 * np.arange(len(m))
    x = np.array([q[0] * k for q in m])
    return lambda q: np.interp(q, np.r_[0, y], np.r_[x[0], x])


def trapezoid(kind="baseline", factor=1.0):
    """Baseline F-16 wing, or the same wing scaled in area at constant shape. The moment reference (35% mean chord) stays put."""
    b, o = SPEC["baseline"], SPEC["outer_shape"]
    k = b["model_scale"] / 12
    w = b["wing"]
    S = w["area_ft2"] * factor
    span = (w["aspect_ratio"] * S) ** 0.5
    lam = w["taper"]
    cr = 2 * S / span / (1 + lam)
    c = lambda y: cr * (1 - (1 - lam) * 2 * y / span)
    mac = 2 / 3 * cr * (1 + lam + lam**2) / (1 + lam)
    ymac = span / 6 * (1 + 2 * lam) / (1 + lam)
    xref = o["moment_reference_fs_in"] * k
    x0 = xref - 0.35 * mac - ymac * tan(w["le_sweep_deg"])
    le = lambda y: x0 + y * tan(w["le_sweep_deg"])
    te = lambda y: le(y) + c(y)
    shelf, tail_te = o["htail_placement"]["root_bl"] * k, o["htail_placement"]["te_fs"] * k
    h = b["htail_model_scale"]
    body = body_edge()
    grid = np.linspace(0.3, 4.4, 4000)
    yj = grid[np.argmin(abs(body(grid) - le(grid)))]  # where the strake meets the wing
    th = h["semispan_in"] * k * np.cos(np.radians(10))
    rc = (
        h["area_both_ft2"] * b["model_scale"] ** 2 / 2 * 2 / (h["semispan_in"] * k)
        + h["semispan_in"] * k * tan(h["le_sweep_deg"])
    ) / 2
    hle = lambda y: tail_te - rc + (y - shelf) / np.cos(np.radians(10)) * tan(h["le_sweep_deg"])
    parts = [
        (0, shelf, body, lambda y: tail_te + 0 * y),
        (shelf, yj, body, te),
        (yj, span / 2, le, te),
        (shelf, shelf + th, hle, lambda y: tail_te + 0 * y),
    ]
    return Planform(kind, S, span, mac, xref, parts, (yj, span / 2, le, te, lambda y: 0.04 + 0 * y), yj)


def cranked_arrow():
    """F-16XL. Published span, crank, sweeps, tip chord, areas and moment reference; root junction and trailing edge from NASA's Fig. 2."""
    a = SPEC["cranked_arrow"]
    g = a["planform"]
    semi, yc = a["span_ft"] / 2, a["crank_buttline_in"] / 12
    xtip_te = g["tip_te_x_ft"]
    tip_le = xtip_te - a["tip_chord_ft"]
    crank_le = tip_le - (semi - yc) * tan(a["le_sweep_outboard_deg"])
    inner = lambda y: crank_le - (yc - y) * tan(a["le_sweep_inboard_deg"])
    outer = lambda y: crank_le + (y - yc) * tan(a["le_sweep_outboard_deg"])
    te = lambda y: np.interp(
        y, [g["shelf_bl_ft"], g["te_crank_bl_ft"], semi], [g["inboard_te_x_ft"], g["crank_te_x_ft"], xtip_te]
    )
    body = body_edge()
    ys, sh, yj, L = g["strake_bl_ft"], g["shelf_bl_ft"], g["root_bl_ft"], g["body_end_x_ft"]
    bx, by = zip(*g["blend_x_bl_ft"])
    glove = lambda y: np.interp(y, [ys, *by, yj], [body(ys), *bx, inner(yj)])
    end = lambda y: L + 0 * y
    parts = [(0, ys, body, end), (ys, sh, glove, end), (sh, yj, glove, te), (yj, yc, inner, te), (yc, semi, outer, te)]
    le = lambda y: np.where(y < yc, inner(y), outer(y))
    t = lambda y: np.interp(y, [yj, yc, semi], g["thickness_root_crank_tip"])
    return Planform(
        "cranked",
        a["reference_area_ft2"],
        a["span_ft"],
        a["reference_chord_ft"],
        g["moment_ref_x_ft"],
        parts,
        (yj, semi, le, te, t),
        yj,
        a["fuselage_stretch_in"] / 12,
        False,
    )


def falcon21():
    """NASA's Falcon 21 model (TP-3355 Table I) at full scale: 630 ft2 clipped delta on the F-16 body, no tail. For checking only."""
    f = SPEC["falcon21_model_scale"]
    k = 15 / 12
    semi = f["span_in"] * k / 2
    root, tip = f["root_chord_in"] * k, f["tip_chord_in"] * k
    xref = f["moment_reference_fs_in"] * k
    mac = f["mac_in"] * k
    ymac = semi / 3 * (root + 2 * tip) / (root + tip)
    x0 = xref - 0.30 * mac - ymac * tan(f["le_sweep_deg"])
    le = lambda y: x0 + y * tan(f["le_sweep_deg"])
    te = lambda y: le(y) + root + (tip - root) * y / semi
    body = body_edge()
    sh = SPEC["outer_shape"]["htail_placement"]["root_bl"] * k
    end = SPEC["outer_shape"]["htail_placement"]["te_fs"] * k
    grid = np.linspace(0.3, 4.4, 4000)
    yj = grid[np.argmin(abs(body(grid) - le(grid)))]
    parts = [(0, min(sh, yj), body, lambda y: end + 0 * y)] + (
        [(sh, yj, body, te), (yj, semi, le, te)]
        if yj > sh
        else [(yj, sh, le, lambda y: end + 0 * y), (sh, semi, le, te)]
    )
    return Planform(
        "falcon21",
        f["area_ft2"] * 225,
        2 * semi,
        mac,
        xref,
        parts,
        (max(sh, yj), semi, le, te, lambda y: np.interp(y, [sh, semi], f["thickness_root_tip"])),
        max(sh, yj),
        0.0,
        False,
    )
