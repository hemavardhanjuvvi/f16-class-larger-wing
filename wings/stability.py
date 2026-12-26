"""Pitch and yaw stability and control, per unit dynamic pressure and per unit inertia, so aircraft of different size compare fairly."""

import numpy as np
from .aircraft import PLANFORMS, SPEC, _vlm, f16, theory, xl_runs

M = SPEC["baseline"]["mass"]
S0, C0, B0 = 300.0, 11.32, 30.0


def inertia(ac):
    """Iyy, Izz at half fuel. F-16XL: NASA's F-16 values scaled with weight and size squared. Larger wing: F-16 plus the heavier, wider wing."""
    if ac.name == "cranked":
        L0 = 47.5
        L = L0 + ac.pf.body_stretch
        k = ac.mass() / M["weight_lb"]
        return M["iyy_slug_ft2"] * k * (L / L0) ** 2, M["izz_slug_ft2"] * k * ((L + ac.pf.span) / (L0 + B0)) ** 2
    extra = (ac.mass() - M["weight_lb"]) / 32.174
    wing = 3000 / 32.174
    arm = 0.45 * ac.pf.span / 2
    old = 0.45 * 15  # about 3,000 lb of wing and wing fuel, centred 45% out
    return M["iyy_slug_ft2"] + extra * 5**2, M["izz_slug_ft2"] + wing * (arm**2 - old**2) + max(extra, 0) * (
        arm**2 + 5**2
    )


def pitch(name, alpha, control):
    """Pitching moment / q, ft3. control -1 = full nose-up, 0 = neutral, +1 = full nose-down. CG: 35% chord (F-16 and larger wing, same fuselage station), 46% (F-16XL)."""
    if name == "cranked":
        run = {0: 200, 1: 205, -1: 210}[control]
        r = xl_runs()[run]
        return float(np.interp(alpha, r[:, 0], r[:, 3])) * 600 * PLANFORMS[name].cref
    base = f16(alpha, 0)[2] * S0 * C0
    ctl = (f16(alpha, 25 * control)[2] - f16(alpha, 0)[2]) * S0 * C0
    if name == "larger":
        base = (
            base * _vlm["larger"] * 375 / (_vlm["baseline"] * 300)
        )  # extra lift acts at the same station; the tail is unchanged
    return base + ctl


def yaw_stiffness(name, alpha):
    """Restoring yawing moment / q per degree of sideslip, ft3/deg."""
    if name == "cranked":
        lo, hi = (np.interp(alpha, xl_runs()[r][:, 0], xl_runs()[r][:, 5]) for r in (189, 191))
        return (hi - lo) / 5 * 600 * PLANFORMS[name].span
    return (f16(alpha, 0, 2.5)[4] - f16(alpha, 0, -2.5)[4]) / 5 * S0 * B0  # the larger wing keeps the same fin and body


def measured_margin(name):
    """Static margin from the tunnel moment curves, % of own mean chord."""
    if name == "cranked":
        r = xl_runs()[190]
        i = (r[:, 0] >= 2.5) & (r[:, 0] <= 15)
        return -np.polyfit(r[i, 1], r[i, 3], 1)[0] * 100
    lo, hi = f16(0, lef=0), f16(5, lef=0)
    return -(hi[2] - lo[2]) / (hi[0] - lo[0]) * 100


def margins(ac):
    """Static margin, % of own mean chord: at low speed and at Mach 1.4, theory; positive = stable."""
    return [(theory(ac.name, m)[1] - ac.pf.xref) / ac.pf.cref * 100 for m in (0.2, 0.85, 1.4)]


def summary(ac, qbar=100.0):
    iy, iz = inertia(ac)
    d = 57.2958 * qbar
    return dict(
        nose_down_25=-pitch(ac.name, 25, 1) / iy * d,
        nose_up_10=pitch(ac.name, 10, -1) / iy * d,
        yaw_5=yaw_stiffness(ac.name, 5) / iz * d,
        yaw_20=yaw_stiffness(ac.name, 20) / iz * d,
        yaw_25=yaw_stiffness(ac.name, 25) / iz * d,
        margins=margins(ac),
    )
