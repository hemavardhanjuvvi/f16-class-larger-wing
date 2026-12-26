"""Pictures and gust data for portfolio/index.html. Run: python -m tools.portfolio_data      (after tools.before_after)"""

import json
from pathlib import Path
import pymupdf
from PIL import Image

ROOT = Path(__file__).parents[1]
OUT = ROOT / "portfolio"
PICTURES = {
    "flight": "docs/stage7/flight.png",
    "inside": "docs/stage7/flight_inside.png",
    "pressure": "docs/img/cfd_pressure.png",
    "joint": "docs/stage7/wing_joint.png",
}


def main():
    (OUT / "img").mkdir(parents=True, exist_ok=True)
    for name, path in PICTURES.items():
        im = Image.open(ROOT / path).convert("RGB")
        im.thumbnail((1500, 1500))
        im.save(OUT / f"img/{name}.jpg", quality=86)
    with pymupdf.open(ROOT / "docs/stage7/drawings.pdf") as f:
        p = f[0].get_pixmap(dpi=int(1500 / (f[0].rect.width / 72)))
        Image.frombytes("RGB", (p.width, p.height), p.samples).save(OUT / "img/drawing.jpg", quality=88)
    runs = json.loads((ROOT / "data/stage6_results.json").read_text(encoding="utf8"))["gusts"]
    gusts = {}
    for length in (30, 100, 350):
        off, on = (runs[f"gust_larger_{r}_M0.8_1000_H{length}_up"] for r in ("off", "on"))
        t = off["series"]["t"]
        assert t == on["series"]["t"]
        pick = [i for i in range(len(t)) if t[i] <= 3]
        gusts[length] = dict(
            # the recorded times are rounded to 0.01 s but evenly spaced
            t=[round(i * t[-1] / (len(t) - 1), 4) for i in pick],
            off=[round(off["series"]["bend_r"][i] / 1e3, 1) for i in pick],
            on=[round(on["series"]["bend_r"][i] / 1e3, 1) for i in pick],
            peak=[round(off["bend_max"] / 1e3), round(on["bend_max"] / 1e3)],
            cut=round(100 * (1 - on["bend_max"] / off["bend_max"])),
        )
    rows = json.loads((ROOT / "data/before_after.json").read_text(encoding="utf8"))["performance"]
    keep = ("name", "unit", "digits", "before", "after", "change", "better")
    data = dict(gusts=gusts, rows=[{k: r[k] for k in keep} for r in rows])
    (OUT / "data.js").write_text(f"const DATA = {json.dumps(data, ensure_ascii=False)};\n", encoding="utf8")
    print({k: (v["peak"], v["cut"]) for k, v in gusts.items()})


if __name__ == "__main__":
    main()
