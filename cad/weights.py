"""Weight check of the full CAD. Run: python -m cad.weights

What is drawn is weighed from the CAD. The rest (systems, equipment) comes from D. Raymer's statistical equations for fighters (Aircraft Design: A Conceptual
Approach, chapter 15), written here from memory and not checked against a copy of the book. The statistical weight of each drawn group is listed beside it.
"""

import json
import numpy as np
from . import dimensions as d, layout as L

NZ, KG = 13.5, None  # ultimate load factor: 9 g x 1.5
S6 = json.loads((d.ROOT / "data/stage6_wing.json").read_text(encoding="utf8"))


def gear(landing=17000.0):
    g = L.gear()
    n = landing * 4.5
    return dict(main=float(0.826 * n**0.25 * g["main_leg"] ** 0.973), nose=float(n**0.29 * g["nose_leg"] ** 0.5))


def statistics(W=20855.0):
    L.Y["baseline"]
    wn = W * NZ
    Sw = 375.0
    g = gear()
    sht = (
        2
        * 0.5
        * (L.VAL["htail_root_chord"] + L.VAL["htail_tip_chord"])
        * (L.VAL["htail_tip_bl"] - L.VAL["htail_root_bl"])
        / 144
    )
    svt = 0.5 * (L.VAL["vtail_root_chord"] + L.VAL["vtail_tip_chord"]) * L.VAL["vtail_span"] / 144
    struct = {
        "wing": 0.0103
        * wn**0.5
        * Sw**0.622
        * 3**0.785
        * 0.04**-0.4
        * 1.2275**0.05
        / np.cos(np.radians(32.2))
        * 85**0.04,
        "horizontal tail": 3.316 * (1 + 6.9 / 18.4) ** -2 * (wn / 1000) ** 0.26 * sht**0.806,
        "fin and rudder": 0.452
        * 1.047
        * wn**0.488
        * svt**0.718
        * 2.0**0.341
        / 15.0
        * 1.21**0.348
        * 1.294**0.223
        * 1.4**0.25
        * np.cos(np.radians(47.5)) ** -0.323,
        "body": 0.499 * W**0.35 * NZ**0.25 * 45.6**0.5 * 5.2**0.849 * 6.0**0.685,
        "landing gear": g["main"] + g["nose"],
    }
    T = 23830.0
    kit = {
        "engine mounts, section, firewall": 0.013 * T**0.579 * NZ + 0.01 * 3234**0.717 * NZ + 1.13 * 15,
        "engine cooling, oil, controls, starter": 4.55 * 3.9 * 15.9 + 37.8 + 22 + 0.025 * T**0.76,
        "fuel system": 7.45 * 1030**0.47 * 2**-0.095 * 4**0.066 * (T * 1.9 / 1000) ** 0.249 / 1.0,
        "flight controls": 36.28 * 2**0.003 * 200**0.489 * 4**0.484,
        "instruments": 8 + 36.37 * 4**0.237 + 26.4 * 2**1.356,
        "hydraulics": 37.23 * 10**0.664,
        "electrical": 172.2 * 110**0.152 * 30**0.1,
        "avionics": 2.117 * 1000**0.933,
        "cockpit furnishings": 217.6,
        "air conditioning": 201.6 * 1.2**0.735,
        "handling gear": 3.2e-4 * W,
    }
    return struct, kit


GROUPS = {
    "wing": ("wing_", "leading_edge_flap", "flaperon", "joint_pins"),
    "horizontal tail": ("horizontal_tail",),
    "fin and rudder": ("fin", "rudder"),
    "body": ("body_", "radome", "canopy", "ventral", "main_gear_door", "nose_gear_door", "speed_brake", "inlet_duct"),
    "landing gear": ("main_leg", "main_wheel", "nose_leg", "nose_wheel"),
    "engine": ("engine",),
}


def group_of(n):
    return next(
        (
            g
            for g, k in GROUPS.items()
            if (n.startswith(k) and not (g == "fin and rudder" and n not in ("fin", "rudder")))
        ),
        "body" if n == "fin_fairing" else None,
    )


def main():
    p = json.loads((d.ROOT / "data/stage7_parts.json").read_text(encoding="utf8"))
    struct, kit = statistics()
    cad = {}
    for n, v in p.items():
        g = group_of(n)
        g and cad.update({g: cad.get(g, 0) + v["weight_lb"]})
    side = S6["l_roll"]["weight_lb"]
    skin = p["wing_upper_skin_right"]["weight_lb"] + p["wing_lower_skin_right"]["weight_lb"]
    S6["check"]["weight"]
    fuel = sum(v["volume_in3"] for n, v in p.items() if n.startswith("space_fuel")) / 1728
    extra = sum(side.values()) * 2 * 0.333 - 2 * sum(
        p[f"{k}_right"]["weight_lb"] for k in ("wing_lugs", "joint_pins")
    )  # fasteners, sealant and other parts of the box that are not drawn: stage 5's factor less the lugs that are
    o = dict(
        drawn=cad,
        statistical=struct,
        not_drawn=kit | {"wing fasteners and small parts": extra},
        wing_skin_lb=dict(drawn=skin, sized=side["skin"]),
        body_fuel_space_ft3=fuel,
    )
    o["total_lb"] = sum(cad.values()) + sum(o["not_drawn"].values())
    o["estimate_lb"] = 16641.0
    o["difference"] = o["total_lb"] / 16641 - 1
    o["wing_estimate_lb"] = 2899 + 38
    (d.ROOT / "data/stage7_weights.json").write_text(json.dumps(o, indent=1, default=float), encoding="utf8")
    print(json.dumps(o, indent=0, default=lambda v: round(float(v), 1)))


if __name__ == "__main__":
    main()
