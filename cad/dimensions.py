"""Turn data/aircraft.yaml into cad/dimensions.txt, the file the SolidWorks part is linked to.

Everything in the text file is in full-scale inches or degrees. Lines are SolidWorks equations, so wing chords, tail
chords and similar are worked out by formula inside the file. `evaluate` computes the same formulas in Python for checking.
CAD axes: X = right wing, Y = up (waterline), Z = aft (fuselage station + a fixed shift, so no dimension is negative).
"""

import math
import re
from pathlib import Path
import numpy as np
import yaml
from scipy.optimize import brentq
from scipy.special import gamma

ROOT = Path(__file__).parents[1]
FILE = ROOT / "cad/dimensions.txt"
SHIFT = 30.0
THETA = np.radians([32.0, 62.0])  # where each quarter of a cross-section is sampled


def load():
    return yaml.safe_load((ROOT / "data/aircraft.yaml").read_text(encoding="utf8"))


def quarter(n):
    """Fractions (across, up) of the two in-between points on a quarter superellipse of exponent n."""
    return [(math.cos(t) ** (2 / n), math.sin(t) ** (2 / n)) for t in THETA]


def quarter_area(n):
    return gamma(1 + 1 / n) ** 2 / gamma(1 + 2 / n)


def airfoil():
    """NACA 64A204 as (x, z) chord fractions, upper trailing edge round to lower. 4% thickness is scaled from the 64A010 and
    camber taken from the 64A210 mean line (same design lift, 0.2). Coordinates: UIUC database, shipped with AeroSandbox."""
    import aerosandbox as asb

    x = np.array([1, 0.8, 0.6, 0.4, 0.22, 0.1, 0.04, 0.014, 0.004, 0.0008])

    def halves(name):
        c = asb.Airfoil(name).coordinates
        i = int(np.argmin(c[:, 0]))
        up, lo = c[: i + 1][::-1], c[i:]
        return (lambda q: np.interp(np.sqrt(q), np.sqrt(np.maximum(up[:, 0], 0)), up[:, 1])), (
            lambda q: np.interp(np.sqrt(q), np.sqrt(np.maximum(lo[:, 0], 0)), lo[:, 1])
        )

    u, l = halves("naca64a010")
    cu, cl = halves("naca64a210")
    t = 0.4 * (u(x) - l(x)) / 2
    m = (cu(x) + cl(x)) / 2
    m[0] = 0
    t[0] = load()["outer_shape"]["wing_placement"]["te_half_thickness_chord"]
    return np.r_[np.c_[x, m + t], [[0, 0]], np.c_[x, m - t][::-1]]


def tail_chords(area, span, sweep_deg, clip=0.0):
    """Root and tip chord of a tail panel with a straight unswept trailing edge and a clipped tip corner."""
    d = span * math.tan(math.radians(sweep_deg))
    root = ((area + clip) * 2 / span + d) / 2
    return root, root - d


def variables(y=None):
    """Ordered list of (name, formula)."""
    y = y or load()
    b, o = y["baseline"], y["outer_shape"]
    k = b["model_scale"]
    out = []
    add = lambda n, e: out.append((n, e if isinstance(e, str) else f"{e:.5f}"))
    z = lambda v: (v + o["wl_reference_in"]) * k
    fs = lambda v: v * k + SHIFT
    # wing: sources first, everything else by formula
    w, wp = b["wing"], o["wing_placement"]
    add("wing_area", w["area_ft2"] * 144)
    add("wing_aspect_ratio", w["aspect_ratio"])
    add("wing_taper", w["taper"])
    add("wing_le_sweep", w["le_sweep_deg"])
    add("wing_moment_ref_z", fs(o["moment_reference_fs_in"]))
    add("wing_wl", z(wp["z"]))
    add("wing_bl_in", wp["inboard_bl"] * k)
    add("wing_half_span", 'sqr("wing_area"*"wing_aspect_ratio")/2')
    add("wing_root_chord", '"wing_area"/("wing_half_span"*(1+"wing_taper"))')
    add("wing_mac", '2/3*"wing_root_chord"*(1+"wing_taper"+"wing_taper"*"wing_taper")/(1+"wing_taper")')
    add("wing_mac_bl", '"wing_half_span"/3*(1+2*"wing_taper")/(1+"wing_taper")')
    add("wing_root_le_z", '"wing_moment_ref_z"-0.35*"wing_mac"-"wing_mac_bl"*tan("wing_le_sweep")')
    for s, bl in (("in", '"wing_bl_in"'), ("tip", '"wing_half_span"')):
        add(f"wing_{s}_chord", f'"wing_root_chord"*(1-(1-"wing_taper")*{bl}/"wing_half_span")')
        add(f"wing_{s}_le_z", f'"wing_root_le_z"+{bl}*tan("wing_le_sweep")')
    # horizontal tail (exposed, one side), semispan measured along the drooped panel
    h, hp = b["htail_model_scale"], o["htail_placement"]
    ca, cs = hp["corner_clip"]
    cr, ct = tail_chords(h["area_both_ft2"] * 144 / 2, h["semispan_in"], h["le_sweep_deg"], ca * cs / 2)
    add("htail_semispan", h["semispan_in"] * k)
    add("htail_dihedral", -h["dihedral_deg"])
    add("htail_le_sweep", h["le_sweep_deg"])
    add("htail_root_chord", cr * k)
    add("htail_te_z", fs(hp["te_fs"]))
    add("htail_root_bl", hp["root_bl"] * k)
    add("htail_root_wl", z(hp["root_z"]))
    add("htail_tip_chord", '"htail_root_chord"-"htail_semispan"*tan("htail_le_sweep")')
    add("htail_tip_bl", '"htail_root_bl"+"htail_semispan"*cos("htail_dihedral")')
    add("htail_tip_wl", '"htail_root_wl"-"htail_semispan"*sin("htail_dihedral")')
    for s, t in zip(("root", "tip"), h["thickness_root_tip"]):
        add(f"htail_{s}_half_thk", f'"htail_{s}_chord"*{t / 2}/cos("htail_dihedral")')
    # the modelled panel starts slightly inboard of the exposed root so that it joins the shelf
    add("htail_in_bl", f'"htail_root_bl"-{hp["bury"] * k:.4f}')
    add("htail_in_chord", f'"htail_root_chord"+{hp["bury"] * k:.4f}*tan("htail_le_sweep")/cos("htail_dihedral")')
    add("htail_in_wl", f'"htail_root_wl"+{hp["bury"] * k:.4f}*tan("htail_dihedral")')
    add("htail_in_half_thk", f'"htail_in_chord"*{h["thickness_root_tip"][0] / 2}/cos("htail_dihedral")')
    add("htail_clip_z", f'"htail_te_z"-{ca * k:.4f}')
    add("htail_clip_bl", f'"htail_tip_bl"-{cs * k:.4f}*cos("htail_dihedral")')
    # vertical tail: chords from printed area, span and mean chord
    v = b["vtail_model_scale"]
    mean = v["area_ft2"] * 144 / v["exposed_span_in"]
    r = 1 - (v["mac_in"] / mean) * 0.75
    q = 1 / r - 2
    tap = (q - math.sqrt(q * q - 4)) / 2
    cr = 2 * mean / (1 + tap)
    add("vtail_span", v["exposed_span_in"] * k)
    add("vtail_le_sweep", v["le_sweep_deg"])
    add("vtail_root_chord", cr * k)
    add("vtail_tip_chord", cr * tap * k)
    add("vtail_tip_wl", z(o["vtail_placement"]["tip_z"]))
    add("vtail_tip_te_z", fs(o["fs_probe_tip_in"] + o["overall_length_in"]))
    add("vtail_root_wl", '"vtail_tip_wl"-"vtail_span"')
    add("vtail_tip_le_z", '"vtail_tip_te_z"-"vtail_tip_chord"')
    add("vtail_root_le_z", '"vtail_tip_le_z"-"vtail_span"*tan("vtail_le_sweep")')
    for s, t in zip(("root", "tip"), v["thickness_root_tip"]):
        add(f"vtail_{s}_half_thk", f'"vtail_{s}_chord"*{t / 2}')
    f = o["fin_fairing"]
    for i, s in enumerate(("low", "high")):
        add(f"fairing_{s}_wl", z(f[f"z_{s}"]))
        add(f"fairing_{s}_le_z", fs(f["le_fs"][i]))
        add(f"fairing_{s}_te_z", fs(f["te_fs"][i]))
        add(f"fairing_{s}_half_thk", f["half_thickness"][i] * k)
    # ventral fins
    n = o["ventral_placement"]
    cant = b["ventral_model_scale"]["cant_deg"]
    add("ventral_cant", cant)
    add("ventral_base_bl", n["bl_root"] * k)
    for i, s in enumerate(("root", "mid", "tip")):
        add(f"ventral_{s}_wl", z(n[f"z_{s}"]))
        add(f"ventral_{s}_le_z", fs(n["le_fs"][i]))
        add(f"ventral_{s}_te_z", fs(n["te_fs"][i]))
        add(f"ventral_{s}_bl", f'"ventral_base_bl"+("ventral_root_wl"-"ventral_{s}_wl")*tan("ventral_cant")')
        add(f"ventral_{s}_half_thk", f'("ventral_{s}_te_z"-"ventral_{s}_le_z")*{n["thickness_ratio"] / 2}')
    # bodies
    for body, code in BODIES.items():
        for i, (x, hw, t, bt, s) in enumerate(o[body]["sections"]):
            for q, val in (("z", fs(x)), ("w", hw * k), ("t", z(t)), ("b", z(bt)), ("s", z(s))):
                add(f"{code}{i:02d}_{q}", val)
    add("strake_edge_wl", z(o["strake_shelf"]["edge_z"]))
    for i, (x, hw, t, bt, e) in enumerate(o["strake_shelf"]["sections"]):
        for q, val in (("z", fs(x)), ("w", hw * k), ("t", z(t)), ("b", z(bt)), ("e", e * k)):
            add(f"S{i:02d}_{q}", val)
    # duct, nozzle, probe: rows of round-ish sections like the bodies
    for code, rows in internal(o).items():
        for i, (x, hw, t, bt, s) in enumerate(rows):
            for q, val in (("z", fs(x)), ("w", hw * k), ("t", z(t)), ("b", z(bt)), ("s", z(s))):
                add(f"{code}{i:02d}_{q}", val)
    seen = set()
    for n, e in out:  # each name once, and only names already defined above it
        if n in seen or not set(re.findall(r'"([^"]+)"', e)) <= seen:
            raise ValueError(f"bad definition: {n} = {e}")
        seen.add(n)
    return out


BODIES = {"main_body": "M", "canopy": "C", "inlet_body": "N"}
EXPONENTS = {"Q": (2.0, 2.0), "X": (2.0, 2.0), "P": (2.0, 2.0)}


def exponents(code, o):
    for body, c in BODIES.items():
        if c == code:
            return o[body]["exponents"]
    return (2.0, 2.0) if code != "Q" else o["inlet_body"]["exponents"]


def internal(o):
    d, n, p = o["inlet_duct"], o["nozzle"], o["probe"]
    lip = o["inlet_body"]["sections"][0]
    nu, nl = o["inlet_body"]["exponents"]
    area = lambda g: (
        2 * (lip[1] - g) * ((lip[2] - g - lip[4]) * quarter_area(nu) + (lip[4] - lip[3] - g) * quarter_area(nl))
    )
    g = brentq(lambda g: area(g) - d["inlet_area_in2"], 0.0, 0.3)
    m, e = d["mid"], d["engine_face"]
    circle = lambda x, r, zc: (x, r, zc + r, zc - r, zc)
    return {
        "Q": [
            (lip[0], lip[1] - g, lip[2] - g, lip[3] + g, lip[4]),
            (m["fs"], m["half_width"], m["z_top"], m["z_bottom"], m["z_widest"]),
            circle(e["fs"], e["radius"], e["z"]),
        ],
        "X": [circle(n["fs_end"], n["end_radius"], n["z"]), circle(n["fs_exit"], n["exit_radius"], n["z"])],
        "P": [circle(o["fs_probe_tip_in"], p["tip_radius"], p["z"]), circle(p["fs_base"], p["base_radius"], p["z"])],
    }


def evaluate(vs):
    """Work out every formula the way SolidWorks does (angles in degrees)."""
    env = {
        "tan": lambda a: math.tan(math.radians(a)),
        "cos": lambda a: math.cos(math.radians(a)),
        "sin": lambda a: math.sin(math.radians(a)),
        "sqr": math.sqrt,
    }
    val = {}
    for n, e in vs:
        val[n] = float(eval(re.sub(r'"([^"]+)"', r"val['\1']", e), dict(env, val=val)))
    return val


def write(path=FILE, y=None):
    vs = variables(y)
    path.write_text("".join(f'"{n}"= {e}\n' for n, e in vs), encoding="utf-8-sig")
    return vs


def section_points(code, i, o):
    """12 points round a body section, from the top, as (sign, across formula, up formula). across None = on the centreline."""
    nu, nl = exponents(code, o)
    p = f"{code}{i:02d}"
    up = f'"{p}_s"+("{p}_t"-"{p}_s")*'
    dn = f'"{p}_s"-("{p}_s"-"{p}_b")*'
    u, l = quarter(nu), quarter(nl)
    w = f'"{p}_w"*'
    right = [
        (w + f"{u[1][0]:.6f}", up + f"{u[1][1]:.6f}"),
        (w + f"{u[0][0]:.6f}", up + f"{u[0][1]:.6f}"),
        (f'"{p}_w"', f'"{p}_s"'),
        (w + f"{l[0][0]:.6f}", dn + f"{l[0][1]:.6f}"),
        (w + f"{l[1][0]:.6f}", dn + f"{l[1][1]:.6f}"),
    ]
    return (
        [(0, None, f'"{p}_t"')] + [(1, *q) for q in right] + [(0, None, f'"{p}_b"')] + [(-1, *q) for q in right[::-1]]
    )


if __name__ == "__main__":
    vs = write()
    v = evaluate(vs)
    print(len(vs), "variables written to", FILE.name)
    for n in (
        "wing_half_span",
        "wing_root_chord",
        "wing_mac",
        "wing_root_le_z",
        "wing_tip_chord",
        "htail_root_chord",
        "htail_tip_chord",
        "vtail_root_chord",
        "vtail_tip_chord",
        "vtail_root_le_z",
        "ventral_tip_bl",
    ):
        print(f"{n:18s} {v[n]:.3f}")
