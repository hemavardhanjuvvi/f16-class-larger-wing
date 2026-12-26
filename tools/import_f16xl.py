"""Read the static force tables of NASA TM-1999-209703 (0.18-scale F-16XL) into data/f16xl_static.csv.

Run: python tools/import_f16xl.py      Rows are matched by their position on the page; any row that does not parse is reported.
"""

import csv
import re
from pathlib import Path
import pymupdf

ROOT = Path(__file__).parents[1]
COLS = ("run", "qbar", "alpha", "beta", "CL", "CD", "Cm", "Cl", "Cn", "CY")
NUM = re.compile(r"^-?\d*\.\d+$")


def rows(page):
    lines = {}
    for x0, y0, x1, y1, w, *_ in page.get_text("words"):
        lines.setdefault(round((y0 + y1) / 2), []).append((x0, w))
    out, keys = [], sorted(lines)
    used = set()
    for k in keys:
        if k in used:
            continue
        words = [w for j in range(k, k + 6) if j in lines and j not in used for w in lines[j]]
        used |= set(range(k, k + 6))
        out.append([w for _, w in sorted(words)])
    return out


if __name__ == "__main__":
    d = pymupdf.open(ROOT / "refs/nasa/TM-1999-209703_F16XL_lowspeed.pdf")
    good, bad = [], []
    for p in range(25, 151):
        for r in rows(d[p]):
            t = " ".join(r).replace("I", "1").replace("- ", "-").replace(",", "").split()
            if len(t) >= 9 and re.match(r"^\d{3}$", t[0]):
                (good if len(t) == 10 and all(NUM.match(v) for v in t[1:]) else bad).append((p + 1, t))
    with open(ROOT / "data/f16xl_static.csv", "w", newline="", encoding="utf8") as f:
        w = csv.writer(f)
        w.writerow(COLS)
        w.writerows(t for _, t in good)
    print(len(good), "rows read;", len(bad), "not parsed")
    print(bad[:6])
