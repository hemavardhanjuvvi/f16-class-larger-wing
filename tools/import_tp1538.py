"""Build data/tp1538_aero.npz from the MIT-licensed F16Model.jl tables, corrected to NASA TP-1538 as printed.

The digital file differs from the printed Table III in two ways, both found by reading the page scans:
1. Sideforce, yawing- and rolling-moment tables keep the wind-tunnel model's asymmetry. NASA's printed tables have
   the zero-sideslip value removed, row by row, for each tail or flap setting. We remove it too.
2. Clp, Cmq, Cnp and Cnr differ at higher angles of attack. The printed values are used.
"""

import sys
from pathlib import Path
import h5py
import numpy as np

root = Path(__file__).parents[1]
sys.path.insert(0, str(root / "tests/data"))
from scan_transcription import ONE_D

h = h5py.File(root / "refs/f16model_jl/F16AeroData.h5", "r")
a1, a2, b1, d1, d2 = (h[k][()].ravel().astype(float) for k in ("alpha1", "alpha2", "beta1", "dh1", "dh2"))
sizes = {
    len(a1) * len(b1) * len(d1): (20, 19, 5),
    len(a1) * len(b1) * len(d2): (20, 19, 3),
    len(a1) * len(b1): (20, 19),
    len(a2) * len(b1): (14, 19),
}
out = {"alpha1": a1, "alpha2": a2, "beta1": b1, "dh1": d1, "dh2": d2}
for k in h:
    if k not in out:
        x = h[k][()].ravel().astype(float)
        out[k.lstrip("_")] = x.reshape(sizes[x.size], order="F") if x.size in sizes else x

zero = int(np.where(b1 == 0)[0][0])
tail0 = int(np.where(d2 == 0)[0][0])
for n in ("Cy", "Cn", "Cl"):
    bias = out[n][:, zero].copy()  # (alpha,) or (alpha, tail)
    clean = bias if n == "Cy" else bias[:, tail0]
    for suffix in ("_a20", "_r30"):
        out[n + suffix] = out[n + suffix] - clean[:, None]
    flap = out[n + "_lef"][:, zero].copy()
    for suffix in ("_lef", "_a20_lef"):
        out[n + suffix] = out[n + suffix] - flap[:, None]
    out[n] = out[n] - bias[:, None]
for n in ("Clp", "Cmq", "Cnp", "Cnr"):
    out[n] = np.array(ONE_D[n].split(), float)
np.savez_compressed(root / "data/tp1538_aero.npz", **out)
print("tables written:", len(out))
