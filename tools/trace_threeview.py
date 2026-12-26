"""Trace the F-16C outline from NASA TP-3355 Fig. 2 (1/15-scale model). Run: python tools/trace_threeview.py

Coordinates are model inches: FS = fuselage station, z = height above WL 6.607, y = distance from the centreline.
The scan is squashed vertically: 24.00 in of span is 3.84% short against 39.47 in of length, and the printed 40 and
47.5 deg edges measure steep by the same few percent. Heights and widths use their own scale.
Scale comes from the drawing's own dimensions: length 39.47 in, FS -1.783, wing span 24.00 in, moment centre FS 21.377.
"""

from pathlib import Path
import numpy as np
import pymupdf

ROOT = Path(__file__).parents[1]
DPI = 600
K = DPI / 72 / 2.6  # drawing positions below were read from a 2.6x page image


def page():
    p = pymupdf.open(ROOT / "refs/nasa/TP-3355_F16_wing.pdf")[20].get_pixmap(
        matrix=pymupdf.Matrix(DPI / 72, DPI / 72), colorspace=pymupdf.csGRAY
    )
    return np.frombuffer(p.samples, np.uint8).reshape(p.height, p.stride)[:, : p.width] < 128


def runs(col, lo, hi):
    """Dark runs (centre positions) in one pixel column between lo and hi, in 2.6x units."""
    s = col[int(lo * K) : int(hi * K)].astype(int)
    d = np.diff(np.r_[0, s, 0])
    a, b = np.where(d == 1)[0], np.where(d == -1)[0]
    return [(lo + (i + j) / 2 / K, (j - i) / K) for i, j in zip(a, b) if j - i >= 3]


SIDE = dict(x0=547.7, s=17.245, sz=17.245 / 1.0384)  # sz: heights, corrected for the scan's vertical squash
# px = x0 + (FS + 1.783) * s
side_px = lambda fs: SIDE["x0"] + (fs + 1.783) * SIDE["s"]
side_wl = lambda x: 1321.7 + (x - 600) * (1323.3 - 1321.7) / 560  # the reference line is slightly tilted
TOP = dict(mrc=952.6, sx=17.3, cl=851.3, sy=16.66)

if __name__ == "__main__":
    im = page()
    print("SIDE VIEW   FS   z of every line crossed (upper to lower)")
    for fs in np.r_[
        -1.5,
        -1,
        -0.5,
        0,
        0.5,
        1,
        2,
        3,
        4,
        5,
        6,
        7,
        8,
        9,
        10,
        10.3,
        11,
        12,
        13,
        14,
        15,
        16,
        18,
        20,
        22,
        23,
        24,
        25,
        26,
        27,
        28,
        29,
        30,
        31,
        32,
        33,
        34,
        34.5,
        35,
        36,
        36.3,
        36.6,
    ]:
        x = side_px(fs)
        r = runs(im[:, int(x * K)], 1240, 1400)
        print(f"{fs:6.1f}  ", " ".join(f"{(side_wl(x) - y) / SIDE['sz']:+.2f}" for y, w in r))
    print("TOP VIEW   FS   y of every line crossed, px from the centreline / lateral scale")
    for fs in np.r_[
        -1,
        -0.5,
        0,
        0.5,
        1,
        2,
        3,
        4,
        5,
        5.5,
        6,
        6.5,
        7,
        8,
        9,
        10,
        11,
        12,
        13,
        14,
        15,
        16,
        17,
        18,
        28,
        30,
        32,
        34,
        35,
        36,
        36.4,
    ]:
        x = TOP["mrc"] + (fs - 21.377) * TOP["sx"]
        r = runs(im[:, int(x * K)], 760, 945)
        print(f"{fs:6.1f}  ", " ".join(f"{(TOP['cl'] - y) / TOP['sy']:+.2f}" for y, w in r))
