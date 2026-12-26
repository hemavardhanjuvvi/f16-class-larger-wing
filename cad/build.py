"""Build the baseline outer shape in SolidWorks. Run: python -m cad.build      (SolidWorks must be closed)

Afterwards the part follows cad/dimensions.txt: see cad/update.py.
"""

import sys
import time
from . import dimensions as d
from .sw import Part, solidworks

LINK = "--nolink" not in sys.argv
PART = d.ROOT / ("cad/f16_class_baseline.SLDPRT" if LINK else "cad/trial_unlinked.SLDPRT")


def biconvex(le, te, bl, up, half, kind="WL"):
    """Thin two-arc section, on a waterline plane (kind WL, thickness sideways) or a buttline plane (kind BL, thickness up)."""
    mid = f"({le}+{te})/2"
    if kind == "WL":
        side = (lambda s: (1, f"{bl}{s}{half}", mid)) if bl else (lambda s: (1 if s == "+" else -1, half, mid))
        end = lambda z: (1, bl, z) if bl else (0, None, z)
        return [end(le), side("+"), end(te), side("-")]
    return [(1, le, up), (1, mid, f"{up}+{half}"), (1, te, up), (1, mid, f"{up}-{half}")]


ARCS = [[0, 1, 2], [2, 3, 0]]


def build(part, y, log=print):
    o = y["outer_shape"]
    T = time.time()
    say = lambda *a: log(f"{time.time() - T:6.1f}s", *a)
    states = {}

    def add(name, kind, offset, pts, curves):
        at, st = part.sketch(name, kind, offset, pts, curves)
        states[name] = st
        return name, at

    rows = {c: len(o[b]["sections"]) for b, c in d.BODIES.items()} | {"Q": 3, "X": 2, "P": 2}
    ring = [[*range(12), 0]]

    def rounds(code, title, cut=False):
        s = [
            add(f"{code}{i:02d}", "FS", f'"{code}{i:02d}_z"', d.section_points(code, i, o), ring)
            for i in range(rows[code])
        ]
        part.loft(title, s, cut)
        say(title)

    rounds("M", "Main body")
    rounds("C", "Canopy")
    rounds("N", "Inlet body")
    rounds("P", "Probe")
    # strakes and rear shelf: two shallow arches meeting at a thin edge
    s = []
    for i in range(len(o["strake_shelf"]["sections"])):
        q = f"S{i:02d}"
        e = '"strake_edge_wl"'
        arch = lambda f, far, sg: f'{e}{sg}"{q}_e"+("{q}_{far}"-{e}{"-" if sg == "+" else "+"}"{q}_e")*{1 - f * f:.6f}'
        P = lambda far, sg: [
            (1, f'"{q}_w"', f'{e}{sg}"{q}_e"'),
            (1, f'"{q}_w"*0.66', arch(0.66, far, sg)),
            (1, f'"{q}_w"*0.33', arch(0.33, far, sg)),
            (0, None, f'"{q}_{far}"'),
            (-1, f'"{q}_w"*0.33', arch(0.33, far, sg)),
            (-1, f'"{q}_w"*0.66', arch(0.66, far, sg)),
            (-1, f'"{q}_w"', f'{e}{sg}"{q}_e"'),
        ]
        s.append(
            add(q, "FS", f'"{q}_z"', P("t", "+") + P("b", "-"), [[*range(7)], [6, 13], [*range(13, 6, -1)], [7, 0]])
        )
    part.loft("Strakes and shelf", s)
    say("Strakes and shelf")
    # wing
    af = d.airfoil()
    n = len(af)
    s = []
    for k in ("in", "tip"):
        pts = [(1, f'"wing_{k}_le_z"+"wing_{k}_chord"*{x:.6f}', f'"wing_wl"+"wing_{k}_chord"*({z:.6f})') for x, z in af]
        s.append(
            add(f"Wing_{k}", "BL", {"in": '"wing_bl_in"', "tip": '"wing_half_span"'}[k], pts, [[*range(n)], [n - 1, 0]])
        )
    part.loft("Wing", s)
    say("Wing")
    # horizontal tail, carried slightly into the shelf by its own thickness
    s = [
        add(
            f"Htail_{k}",
            "BL",
            f'"htail_{k}_bl"',
            biconvex(
                f'"htail_te_z"-"htail_{k}_chord"',
                '"htail_te_z"',
                None,
                f'"htail_{k}_wl"',
                f'"htail_{k}_half_thk"',
                "BL",
            ),
            ARCS,
        )
        for k in ("in", "tip")
    ]
    part.loft("Horizontal tail", s)
    add(
        "Htail_clip",
        "WL",
        '"htail_root_wl"',
        [
            (1, '"htail_tip_bl"', '"htail_clip_z"'),
            (1, '"htail_tip_bl"*1.05', '"htail_clip_z"'),
            (1, '"htail_tip_bl"*1.05', '"htail_te_z"*1.01'),
            (1, '"htail_clip_bl"', '"htail_te_z"*1.01'),
            (1, '"htail_clip_bl"', '"htail_te_z"'),
        ],
        [[0, 1], [1, 2], [2, 3], [3, 4], [4, 0]],
    )
    part.m.ClearSelection2(True)
    part.select("Htail_clip", "SKETCH")
    f = part.fm.FeatureCut4(
        False,
        False,
        False,
        1,
        1,
        0.01,
        0.01,
        False,
        False,
        False,
        False,
        0,
        0,
        False,
        False,
        False,
        False,
        False,
        True,
        True,
        True,
        True,
        False,
        0,
        0,
        False,
        False,
    )
    if f is None:
        raise RuntimeError("tail corner cut failed")
    f.Name = "Tail corner"
    say("Horizontal tail")
    # fin, its fairing and the ventral fins
    s = [
        add(
            "Fairing_low",
            "WL",
            '"fairing_low_wl"',
            biconvex('"fairing_low_le_z"', '"fairing_low_te_z"', None, None, '"fairing_low_half_thk"'),
            ARCS,
        ),
        add(
            "Fairing_high",
            "WL",
            '"fairing_high_wl"',
            biconvex('"fairing_high_le_z"', '"fairing_high_te_z"', None, None, '"fairing_high_half_thk"'),
            ARCS,
        ),
    ]
    part.loft("Fin fairing", s)
    s = [
        add(
            f"Vtail_{k}",
            "WL",
            f'"vtail_{k}_wl"',
            biconvex(f'"vtail_{k}_le_z"', f'"vtail_{k}_le_z"+"vtail_{k}_chord"', None, None, f'"vtail_{k}_half_thk"'),
            ARCS,
        )
        for k in ("root", "tip")
    ]
    part.loft("Vertical tail", s)
    s = {
        k: add(
            f"Ventral_{k}",
            "WL",
            f'"ventral_{k}_wl"',
            biconvex(
                f'"ventral_{k}_le_z"', f'"ventral_{k}_te_z"', f'"ventral_{k}_bl"', None, f'"ventral_{k}_half_thk"'
            ),
            ARCS,
        )
        for k in ("root", "mid", "tip")
    }
    part.loft("Ventral fin", [s["root"], s["mid"]])
    part.loft("Ventral fin tip", [s["mid"], s["tip"]])
    say("Fins")
    part.mirror("Left side", ["Wing", "Tail corner", "Ventral fin", "Ventral fin tip"])
    part.combine("Airframe")
    say("Joined; bodies:", len(part.bodies()))
    rounds("Q", "Inlet duct", True)
    rounds("X", "Nozzle", True)
    if LINK:  # last, because every open equation slows down sketching
        part.link(d.FILE, d.variables(y))
        say("variables linked to the file")
        say("dimensions tied to them:", part.apply_equations())
    say("bodies:", len(part.bodies()), "not fully defined:", [k for k, v in states.items() if v != 3])
    return states


if __name__ == "__main__":
    y = d.load()
    vals = d.evaluate(d.write(y=y))
    with solidworks() as app:
        part = Part(app, vals)
        build(part, y)
        t = time.time()
        part.finish()
        print(f"rebuilt in {time.time() - t:.0f}s; problems: {part.problems()}; {part.measure()}")
        print("saved, code", part.m.SaveAs3(str(PART), 0, 1))
        part.pictures(d.ROOT / "cad/img")
