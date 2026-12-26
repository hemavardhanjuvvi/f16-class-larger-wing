"""Weight and fuel. Handbook wing equation (Raymer, fighter wing) for changes, checked against the real F-16XL."""

import numpy as np
from .geometry import SPEC, tan

D, B, X = SPEC["wing_study"], SPEC["baseline"], SPEC["cranked_arrow"]


def raymer_wing(weight, area, aspect, tc, taper, sweep_quarter, controls, delta=False, nz=13.5):
    return (
        0.0103
        * (0.768 if delta else 1)
        * (weight * nz) ** 0.5
        * area**0.622
        * aspect**0.785
        * tc**-0.4
        * (1 + taper) ** 0.05
        / np.cos(np.radians(sweep_quarter))
        * controls**0.04
    )


def _trapezoid(area, weight):
    w = B["wing"]
    quarter = np.degrees(np.arctan(tan(w["le_sweep_deg"]) - (1 - w["taper"]) / (1 + w["taper"]) / w["aspect_ratio"]))
    return raymer_wing(
        weight, area, w["aspect_ratio"], w["thickness_ratio"], w["taper"], quarter, 0.33 * area
    )  # flaps and flaperons about a third


def build(realism=None, area_factor=None):
    """Empty weight and internal fuel of the three aircraft, lb."""
    k = D["weight_realism_factor"] if realism is None else realism
    f = area_factor or SPEC["larger_wing"]["area_factor"]
    e0, w0 = D["empty_weight_lb"]["baseline"], D["design_weight_lb"]["baseline"]
    extra_fuel = D["wing_fuel_baseline_lb"] * (f**1.5 - 1)
    grow = 0
    for _ in range(20):
        grow = k * (_trapezoid(300 * f, w0 + grow + extra_fuel) - _trapezoid(300, w0))
    return dict(
        baseline=(e0, D["internal_fuel_lb"]["baseline"]),
        larger=(e0 + grow, D["internal_fuel_lb"]["baseline"] + extra_fuel),
        cranked=(D["empty_weight_lb"]["cranked"], D["internal_fuel_lb"]["cranked"]),
    )


def cranked_handbook():
    """What the same handbook method predicts for the F-16XL's extra weight: wing + fuselage plugs - horizontal tail."""
    s = X["wing_area_ft2"] if "wing_area_ft2" in X else 646.37
    wing = raymer_wing(
        D["design_weight_lb"]["cranked"], s, X["span_ft"] ** 2 / s, 0.036, 0.13, 60.0, 90.0, True
    ) - _trapezoid(300, D["design_weight_lb"]["baseline"])
    body = (
        0.499
        * 35000**0.35
        * 9**0.25
        * 13.5**0.25
        * ((47.5 + X["fuselage_stretch_in"] / 12) ** 0.5 - 47.5**0.5)
        * 5.5**0.849
        * 5.5**0.685
    )  # Raymer fighter fuselage
    tail = 0.283 * 225 * 4.0  # about 4 lb/ft2 of exposed area
    return wing, body, -tail
