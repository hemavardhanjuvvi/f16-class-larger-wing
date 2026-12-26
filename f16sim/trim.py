"""Straight-and-level trim and linearisation about it."""

import math
from dataclasses import dataclass
import numpy as np
from scipy.optimize import least_squares
from .dynamics import FlatEarth, RotatingEarth, ned_dcm
from .models import Controls

BOUNDS = ([-10.0, -25.0, 0.0], [45.0, 25.0, 100.0])


@dataclass
class Trim:
    alpha: float
    controls: Controls
    state: np.ndarray
    residual: float

    @property
    def ok(self):
        return self.residual < 1e-6


def _solve(residual, guess):
    best = None
    for g in (guess, (8.0, -2.0, 20.0), (15.0, -3.0, 45.0), (2.0, -2.0, 60.0)):
        s = least_squares(residual, g, bounds=BOUNDS, x_scale=(1.0, 1.0, 10.0), xtol=1e-14, ftol=1e-14, gtol=1e-14)
        if best is None or s.cost < best.cost:
            best = s
        if np.max(np.abs(best.fun)) < 1e-8:
            break
    return best.x, float(np.max(np.abs(best.fun)))


def trim_flat(vehicle, alt, V, guess=(3.0, -2.0, 15.0), g=None):
    """Solve angle of attack, tail and throttle for zero acceleration in level flight."""
    model = FlatEarth(vehicle) if g is None else FlatEarth(vehicle, g)
    state = lambda a: model.state(alt, V, math.radians(a), theta=math.radians(a))
    con = lambda z: Controls(throttle=float(z[2]), tail=float(z[1]))
    z, res = _solve(lambda z: model.derivative(state(z[0]), con(z))[[3, 5, 11]], guess)
    return Trim(float(z[0]), con(z), state(z[0]), res)


def trim_rotating(vehicle, lat, lon, alt, v_ned, psi, guess=(3.0, -2.0, 15.0)):
    """Level flight that holds attitude to the local horizon over the rotating ellipsoid."""
    model = RotatingEarth(vehicle)
    lat, lon, psi = math.radians(lat), math.radians(lon), math.radians(psi)
    v_ned = np.asarray(v_ned, float)
    N, rate = ned_dcm(lat, lon), model.transport_rate(lat, alt, v_ned[0], v_ned[1])
    state = lambda th: model.state(lat, lon, alt, v_ned, 0.0, math.radians(th), psi)
    con = lambda z: Controls(throttle=float(z[2]), tail=float(z[1]))

    def residual(z):
        d = model.derivative(state(z[0]), con(z))
        a = N @ d[3:6] - np.cross(rate, v_ned)
        return np.array([a @ v_ned / np.linalg.norm(v_ned), a[2], d[11]])

    z, res = _solve(residual, guess)
    return Trim(float(z[0]), con(z), state(z[0]), res)


STATES = ("V", "alpha", "theta", "q", "beta", "phi", "p", "r")
INPUTS = ("throttle", "tail", "aileron", "rudder")


def linearise(vehicle, trim, alt):
    """Central-difference A, B matrices. States in ft/s and rad; surface inputs in deg, throttle in percent."""
    model = FlatEarth(vehicle)
    V0, a0 = float(np.linalg.norm(trim.state[3:6])), math.radians(trim.alpha)
    y0 = np.array([V0, a0, a0, 0, 0, 0, 0, 0.0])
    u0 = np.array([trim.controls.throttle, trim.controls.tail, 0, 0.0])

    def f(y, u):
        V, al, th, q, be, ph, p, r = y
        x = model.state(alt, V, al, be, ph, th, 0.0, (p, q, r))
        d = model.derivative(x, Controls(*map(float, u)))
        uu, v, w = x[3:6]
        du, dv, dw = d[3:6]
        Vd = (uu * du + v * dv + w * dw) / V
        return np.array(
            [
                Vd,
                (uu * dw - w * du) / (uu**2 + w**2),
                q * math.cos(ph) - r * math.sin(ph),
                d[11],
                (dv * V - v * Vd) / (V * math.sqrt(uu**2 + w**2)),
                p + math.tan(th) * (q * math.sin(ph) + r * math.cos(ph)),
                d[10],
                d[12],
            ]
        )

    hy = np.array([1.0, 1e-3, 1e-3, 1e-3, 1e-3, 1e-3, 1e-3, 1e-3])
    hu = np.array([0.1, 0.05, 0.05, 0.05])
    A = np.column_stack([(f(y0 + e, u0) - f(y0 - e, u0)) / (2 * h) for h, e in zip(hy, np.diag(hy))])
    Bm = np.column_stack([(f(y0, u0 + e) - f(y0, u0 - e)) / (2 * h) for h, e in zip(hu, np.diag(hu))])
    return A, Bm
