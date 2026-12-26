"""Gusts and turbulence for the closed-loop tests. Each builder returns gust(t, outputs) -> (ug, vg, wg): velocity of the AIR in ft/s TRUE, earth axes,
ug + north, vg + east, wg + up. outputs is the dict from Plant.step (V, alt, north, east, course); a dict with only V also works.

one_minus_cosine(H, Uds)   14 CFR 25.341(a)(2) shape against distance flown into the gust; design_gust(H, alt) gives its peak in true ft/s
dryden(seed, level)        continuous turbulence, Dryden form of MIL-F-8785C
step, sine, sine_sweep     simple test inputs against time
Sources and page numbers: data/autopilot.yaml, sections gust and turbulence. Gust rotation rates (p, q, r) are not modelled. The gust's delay from wing to tail is modelled in plant.py, for vertical gusts.
"""

import math
from functools import lru_cache
from pathlib import Path
import numpy as np
import yaml

AXES = dict(up=(0, 0, 1), down=(0, 0, -1), north=(1, 0, 0), south=(-1, 0, 0), east=(0, 1, 0), west=(0, -1, 0))
KT = 1.68781


@lru_cache
def _data():
    return yaml.safe_load((Path(__file__).parents[1] / "data/autopilot.yaml").read_text(encoding="utf-8"))


def _along(direction, u):
    a = AXES[direction]
    return a[0] * u, a[1] * u, a[2] * u


def design_gust(H, alt):
    """Peak gust velocity, ft/s true, at the speeds between VB and VC: Uref (H/350)^(1/6), flight-profile factor taken as 1 (the most severe)."""
    from f16sim.atmosphere import atmosphere

    r = _data()["gust"]["uref_eas"]["value"]
    return (
        float(np.interp(alt, r["alt"], r["ft_s"]))
        * (H / 350) ** (1 / 6)
        * math.sqrt(atmosphere(0)[0] / atmosphere(alt)[0])
    )


def one_minus_cosine(H, Uds, direction="up", start=1.0):
    """Uds/2 (1 - cos(pi s/H)) for 0 <= s <= 2H. H: distance to the peak, ft. Uds: peak, ft/s TRUE. start: time the nose enters the gust, s.
    s is the straight-line distance from the entry point (north and east), or V x time if outputs has no position. Reusable: time going back resets it."""
    entry = None

    def gust(t, outputs):
        nonlocal entry
        if t < start:
            entry = None
            return 0.0, 0.0, 0.0
        V, here = outputs["V"], (outputs.get("north"), outputs.get("east", 0.0))
        if entry is None or t <= entry[0]:
            entry = (t, V * (t - start), here)
        s = V * (t - start) if here[0] is None else entry[1] + math.hypot(here[0] - entry[2][0], here[1] - entry[2][1])
        return _along(direction, Uds / 2 * (1 - math.cos(math.pi * s / H)) if s < 2 * H else 0.0)

    return gust


def step(U, direction="up", start=1.0):
    return lambda t, outputs=None: _along(direction, float(U) if t >= start else 0.0)


def sine(U, hz, direction="up", start=0.0):
    return lambda t, outputs=None: _along(
        direction, U * math.sin(2 * math.pi * hz * (t - start)) if t >= start else 0.0
    )


def sine_sweep(U, f0=0.1, f1=15.0, duration=60.0, direction="up", start=1.0):
    """Amplitude U, frequency rising exponentially from f0 to f1 Hz."""
    k = math.log(f1 / f0) / duration
    return lambda t, outputs=None: _along(
        direction,
        U * math.sin(2 * math.pi * f0 * math.expm1(k * (t - start)) / k) if start <= t <= start + duration else 0.0,
    )


def scales(alt):
    """(Lu = Lv, Lw) in ft at a height above ground, MIL-F-8785C with Lw = h low down; straight line between 1,000 and 2,000 ft."""
    h = max(alt, 10.0)
    if h <= 1000:
        return h / (0.177 + 0.000823 * h) ** 1.2, h
    L = 1000 + 750 * min((h - 1000) / 1000, 1.0)
    return L, L


def intensity(level, alt):
    """(sigma_u = sigma_v, sigma_w) in ft/s for "light", "moderate" or "severe"."""
    d = _data()["turbulence"]
    h = max(alt, 10.0)
    low = 0.1 * d["wind_at_20ft_kt"]["value"][level] * KT
    if h <= 1000:
        return low / (0.177 + 0.000823 * h) ** 0.4, low
    f = d["sigma_high"]["value"]
    s = low + min((h - 1000) / 1000, 1.0) * (float(np.interp(max(h, 2000), f["alt"], f[level])) - low)
    return s, s


class Dryden:
    """Seeded Dryden turbulence. u along the ground track, v to its right, w up, then turned to earth axes with outputs["course"].

    level: light, moderate, severe. sigma (ft/s) replaces it with equal intensity on all axes. alt: fixed height for scales and intensity; None follows outputs["alt"].
    The noise depends only on the seed and the step number, so two aircraft get the same noise at the same time step; each filters it at its own airspeed.
    The filters are discretised exactly for each step's V: the rms equals sigma at any V, L and dt. Between steps the value is held. Time going back restarts it.
    Transfer functions (T = L/V): u 1/(1 + Ts); v and w (1 + sqrt(3) Ts)/(1 + Ts)^2."""

    BLOCK = 4096

    def __init__(self, seed=1, level="moderate", sigma=None, alt=None, dt=1 / 160):
        if sigma is None and level not in ("light", "moderate", "severe"):
            raise ValueError(level)
        self.seed, self.level, self.sigma, self.alt, self.dt = seed, level, sigma, alt, dt
        self._blocks = {}
        self._restart()

    def _noise(self, k):
        b, i = divmod(k, self.BLOCK)
        if b not in self._blocks:
            self._blocks[b] = np.random.default_rng([self.seed, b]).standard_normal((self.BLOCK, 5)).tolist()
        return self._blocks[b][i]

    def _restart(self):
        n = self._noise(0)
        self.k, self.u, self.v, self.w = (
            0,
            n[0],
            (n[1] / 2, n[2] / 2),
            (n[3] / 2, n[4] / 2),
        )  # stationary start: no build-up

    @staticmethod
    def _second(x, r, a, b):
        """One step of x'' + 2x' + x = noise in the time r = V dt/L; stationary covariance I/4."""
        e = math.exp(-r)
        p, q, s = e * (1 + r), e * r, e * (1 - r)
        q11, q12, q22 = (1 - p * p - q * q) / 4, (p * q - q * s) / 4, (1 - q * q - s * s) / 4
        l11 = math.sqrt(max(q11, 1e-300))
        l21 = q12 / l11
        l22 = math.sqrt(max(q22 - l21 * l21, 0.0))
        return p * x[0] + q * x[1] + l11 * a, -q * x[0] + s * x[1] + l21 * a + l22 * b

    def __call__(self, t, outputs):
        k, V, alt = (
            int(math.floor(t / self.dt + 1e-6)),
            max(outputs["V"], 1.0),
            self.alt if self.alt is not None else outputs["alt"],
        )
        if k < self.k:
            self._restart()
        if k > self.k:
            Lu, Lw = scales(alt)
            ru, rw = V * self.dt / Lu, V * self.dt / Lw
            a, g = math.exp(-ru), math.sqrt(-math.expm1(-2 * ru))
            while self.k < k:
                self.k += 1
                n = self._noise(self.k)
                self.u = a * self.u + g * n[0]
                self.v = self._second(self.v, ru, n[1], n[2])
                self.w = self._second(self.w, rw, n[3], n[4])
        su, sw = (self.sigma, self.sigma) if self.sigma is not None else intensity(self.level, alt)
        u, v, w = su * self.u, su * (self.v[0] + math.sqrt(3) * self.v[1]), sw * (self.w[0] + math.sqrt(3) * self.w[1])
        c = math.radians(outputs.get("course", 0.0))
        return u * math.cos(c) - v * math.sin(c), u * math.sin(c) + v * math.cos(c), w


dryden = Dryden


def spectrum(f, sigma, L, V, axis="w"):
    """Theoretical one-sided Dryden power density, (ft/s)^2 per Hz, whose integral over f from 0 up is sigma^2."""
    x = (2 * np.pi * np.asarray(f) * L / V) ** 2
    return 4 * sigma**2 * L / V / (1 + x) if axis == "u" else 2 * sigma**2 * L / V * (1 + 3 * x) / (1 + x) ** 2
