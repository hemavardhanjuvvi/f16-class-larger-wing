"""US Standard Atmosphere 1976, 0 to 32 km. Input geometric altitude in feet, output in slug-ft-s units."""

import math

FT, R_EARTH, G0, R_AIR = 0.3048, 6356766.0, 9.80665, 287.05287
LAYERS = ((0.0, 288.15, -0.0065), (11000.0, 216.65, 0.0), (20000.0, 216.65, 0.001), (32000.0, 228.65, 0.0028))
_P = [101325.0]
for (h0, t0, lr), (h1, t1, _) in zip(LAYERS, LAYERS[1:]):
    _P.append(_P[-1] * (math.exp(-G0 * (h1 - h0) / (R_AIR * t0)) if lr == 0 else (t1 / t0) ** (-G0 / (R_AIR * lr))))


def atmosphere(alt_ft):
    """Return (density slug/ft3, speed of sound ft/s, pressure lbf/ft2, temperature degR)."""
    z = alt_ft * FT
    h = R_EARTH * z / (R_EARTH + z)
    if not -2000 <= h <= 32000:
        raise ValueError(f"altitude {alt_ft:.0f} ft is outside the atmosphere model (-6,500 to 105,000 ft)")
    i = 0 if h < 11000 else 1 if h < 20000 else 2
    h0, t0, lr = LAYERS[i]
    T = t0 + lr * (h - h0)
    p = _P[i] * (math.exp(-G0 * (h - h0) / (R_AIR * t0)) if lr == 0 else (T / t0) ** (-G0 / (R_AIR * lr)))
    return p / (R_AIR * T) / 515.378818, math.sqrt(1.4 * R_AIR * T) / FT, p / 47.880259, T * 1.8
