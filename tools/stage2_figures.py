"""Draw the CAD solid over NASA's three-view, measure the outline difference, and crop the pictures for the report.

Run after python -m cad.check:  python tools/stage2_figures.py
"""

import json
import sys
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from PIL import Image

ROOT = Path(__file__).parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "tools")]
import trace_threeview as T
from cad.dimensions import SHIFT, load

OUT = ROOT / "docs/img"
BLUE, INK, GREY = "#2a78d6", "#0b0b0b", "#52514e"


def outlines():
    """Triangles and stations of the CAD mesh in model inches: fs, half width, height above the reference line."""
    y = load()
    k = y["baseline"]["model_scale"]
    m = np.load(ROOT / "cad/mesh.npz")
    P = m["P"].astype(float)
    return np.c_[(P[:, 2] - SHIFT) / k, P[:, 0] / k, P[:, 1] / k - y["outer_shape"]["wl_reference_in"]], m["F"]


def cut(P, F, fs):
    """Points where the mesh crosses a fuselage station."""
    t = P[F]
    out = []
    for i, j in ((0, 1), (1, 2), (2, 0)):
        a, b = t[:, i], t[:, j]
        m = (a[:, 0] - fs) * (b[:, 0] - fs) < 0
        q = (fs - a[m, 0]) / (b[m, 0] - a[m, 0])
        out.append(a[m] + (b[m] - a[m]) * q[:, None])
    return np.vstack(out)


def compare(P, F, im):
    """Distance from the CAD outline to the nearest drawn line, model inches. Stations where stores or labels hide the outline are skipped."""
    rows = []
    for view, edge, stations in (
        ("side, top", "top", [1, 2, 3, 4, 5, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 18, 20, 22, 25, 27, 30, 32, 35, 36]),
        (
            "side, bottom",
            "bottom",
            [1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 12, 13, 14, 15, 16, 18, 20, 22, 24, 30, 31, 32, 33, 34, 36],
        ),
        ("top, half width", "side", [1, 2, 3, 4, 5, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 28, 30]),
    ):
        for fs in stations:
            S = cut(P, F, fs + 0.003)
            if edge == "side":
                v = S[:, 1].max()
                x = T.TOP["mrc"] + (fs - 21.377) * T.TOP["sx"]
                up, dn = (
                    [abs(T.TOP["cl"] - y) / T.TOP["sy"] for y, _ in T.runs(im[:, int(x * T.K)], *r)]
                    for r in ((760, 848), (855, 945))
                )
                lines = [
                    (min(up, key=lambda q: abs(q - v)) + min(dn, key=lambda q: abs(q - v))) / 2
                ]  # both sides averaged: the drawing is slightly tilted
            else:
                S = S[abs(S[:, 1]) < 0.02 * 15] if edge == "bottom" else S
                fin = 21.5 < fs
                if edge == "top" and fin:
                    S = S[abs(S[:, 1]) > 0.6]  # beside the fin fairing
                if edge == "top" and fs in (22, 25, 27, 30, 32, 35, 36):
                    continue  # hidden by the fairing in the drawing
                v = S[:, 2].max() if edge == "top" else S[:, 2].min()
                x = T.side_px(fs)
                lines = [(T.side_wl(x) - y) / T.SIDE["sz"] for y, _ in T.runs(im[:, int(x * T.K)], 1240, 1400)]
            rows.append((view, fs, v, min(lines, key=lambda q: abs(q - v)) - v))
    return rows


def overlay(P, F, im):
    K = T.K
    fig, ax = plt.subplots(
        2, 1, figsize=(13, 13.6), gridspec_kw=dict(height_ratios=[215, 455], hspace=0.08), facecolor="#fcfcfb"
    )
    side = lambda q: np.c_[T.side_px(q[:, 0]), T.side_wl(T.side_px(q[:, 0])) - q[:, 2] * T.SIDE["sz"]]
    top = lambda q: np.c_[T.TOP["mrc"] + (q[:, 0] - 21.377) * T.TOP["sx"], T.TOP["cl"] - q[:, 1] * T.TOP["sy"]]
    for a, f, (x0, x1, y0, y1), t in (
        (ax[0], side, (530, 1290, 1175, 1390), "Side view"),
        (ax[1], top, (530, 1290, 625, 1080), "Top view"),
    ):
        a.add_collection(PolyCollection(f(P)[F], facecolors=BLUE, edgecolors=BLUE, linewidths=0.15, zorder=1))
        crop = ~im[int(y0 * K) : int(y1 * K), int(x0 * K) : int(x1 * K)]
        rgba = np.zeros((*crop.shape, 4))
        rgba[..., 3] = ~crop
        a.imshow(rgba, extent=(x0, x1, y1, y0), zorder=2, interpolation="antialiased")
        a.set_xlim(x0, x1)
        a.set_ylim(y1, y0)
        a.set_aspect("equal")
        a.axis("off")
        a.set_title(t, loc="left", color=INK, fontsize=12)
    fig.suptitle(
        "The SolidWorks solid (blue) under NASA's own drawing (black, TP-3355 Fig. 2)",
        x=0.125,
        ha="left",
        y=0.925,
        color=INK,
        fontsize=14,
    )
    fig.text(
        0.125,
        0.09,
        "The drawing also shows wing-tip launchers and missiles, which this model leaves off.",
        color=GREY,
        fontsize=11,
    )
    fig.savefig(OUT / "cad_vs_nasa.png", dpi=110, bbox_inches="tight")
    plt.close(fig)


def crops():
    for n in ("iso", "side", "top", "front", "bottom", "rear"):
        im = Image.open(ROOT / f"cad/img/{n}.png")
        b = im.convert("L").point(lambda v: 255 if v < 150 else 0).getbbox()
        c = im.crop((max(0, b[0] - 40), max(0, b[1] - 40), b[2] + 40, b[3] + 40))
        c.save(OUT / f"cad_{n}.png")


if __name__ == "__main__":
    P, F = outlines()
    im = T.page()
    rows = compare(P, F, im)
    e = {}
    for v, fs, z, r in rows:
        e.setdefault(v, []).append(r)
    out = {
        v: dict(
            stations=len(q),
            mean_abs_in=round(float(np.mean(np.abs(q))), 3),
            largest_in=round(float(np.max(np.abs(q))), 3),
        )
        for v, q in e.items()
    }
    print(json.dumps(out, indent=1))
    print([(v, fs, round(r, 3)) for v, fs, z, r in rows if abs(r) > 0.06])
    (ROOT / "cad/outline_error.json").write_text(json.dumps(out, indent=1))
    overlay(P, F, im)
    crops()
