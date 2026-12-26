"""Outer loops: turn height, speed, heading, waypoint and turn targets into pilot commands (nz, roll_rate, throttle). Also the four missions.

    g = Guide(aircraft); g.reset(outputs); pilot = g.step(outputs, target)      called at the control rate
target is a dict; any key left out means "hold what the aircraft had when the leg began":
    alt (ft), climb (greatest climb or descent rate, ft/min)          height
    mach, or keas (knots equivalent), or throttle (percent)            speed
    course (deg true), or leg=(north0, east0, north1, east1)           track; a leg is followed with cross-track correction
    g (load factor) and side (+1 right, -1 left)                       level turn at a set g: bank keeps the height, the wing gives the g
    bank (greatest bank, deg)
Method: height error -> climb rate -> vertical acceleration -> nz = (cos(path angle) + a/g) / cos(bank). Speed error -> throttle by PI control.
Course error -> bank -> roll rate. When full power cannot hold the speed in a climb, the climb rate is cut back instead (speed first).
Change of target: the new command starts from the old one and the difference fades out along a fifth-order curve (TRANSITIONS, seconds).
Protection, always on: lowest speed, 800 knots equivalent, 9 g and -3 g. Angle of attack is limited inside law.py.
Fuel: the project holds tank sizes and drag but no engine fuel-flow data. TSFC below is ASSUMED (typical handbook values for an afterburning
turbofan), so fuel burned is good for comparing the two aircraft and about +/-20% in absolute terms.
"""

import math
from dataclasses import dataclass, field

G0, KT, RHO0 = 32.174, 0.592484, 0.0023769
TSFC = dict(military=0.80, afterburner=2.20)  # lb fuel per hour per lb thrust; assumed
FUEL_IDLE = 800.0  # lb/h at idle, assumed
LIMITS = dict(
    nz_max=9.0,
    nz_min=-3.0,
    keas_max=800.0,
    keas_min=150.0,
    bank=60.0,
    bank_turn=85.0,
    roll_rate=60.0,
    climb=6000.0,
    descent=6000.0,
)  # 9 g, -3 g and 800 knots: stage 5; the rest assumed
TRANSITIONS = dict(default=3.0, climb=6.0, cruise=6.0, descent=6.0, turn=2.5, dash=5.0, hold=4.0)  # seconds, assumed
GAIN = dict(alt=0.12, hdot=0.9, bank=1.6, course=0.35, xtrack=0.06, speed=1.2, speed_i=0.10, path=0.8)
clip = lambda x, a, b: max(a, min(b, x))
wrap = lambda d: (d + 180.0) % 360.0 - 180.0


def smooth(s):
    """Fifth-order blend from 0 to 1 with no jump in slope or curvature."""
    s = clip(s, 0.0, 1.0)
    return s * s * s * (10 - 15 * s + 6 * s * s)


def keas_of(qbar):
    return math.sqrt(max(2 * qbar / RHO0, 0.0)) * KT


def fuel_flow(thrust, throttle):
    """Pounds per second. Fuel use per pound of thrust is flat up to military power (50%) and rises to the afterburner value at 100%."""
    c = TSFC["military"] + (TSFC["afterburner"] - TSFC["military"]) * clip((throttle - 50) / 50, 0, 1)
    return max(c * thrust, FUEL_IDLE) / 3600


class Guide:
    def __init__(self, aircraft=None, rate=80, **limits):
        self.aircraft, self.dt, self.lim = aircraft, 1.0 / rate, {**LIMITS, **limits}
        self.last = None

    def reset(self, o, throttle=None):
        self.trim = float(o.get("power", 40.0) if throttle is None else throttle)
        self.integral = 0.0
        self.last = dict(nz=o["nz"], roll_rate=0.0, throttle=self.trim)
        self.hold(o)
        self.target = None
        self.offset = dict.fromkeys(self.last, 0.0)
        self.age, self.span = 1.0, 1.0
        self.climb = o["hdot"]
        self.flags = set()

    def hold(self, o):
        self.held = dict(alt=o["alt"], mach=o["mach"], course=o["course"])

    def step(self, o, target):
        fresh = target is not self.target
        if fresh:
            self.hold(o)
            self.target = target
            self.climb = o["hdot"]
        raw = dict(nz=self._nz(o, target), roll_rate=0.0, throttle=self._throttle(o, target))
        raw["roll_rate"] = self._roll(o, target)
        if fresh:
            self.offset = {k: self.last[k] - raw[k] for k in raw}
            self.age = 0.0
            self.span = target.get("blend", TRANSITIONS.get(target.get("name"), TRANSITIONS["default"]))
        w = 1 - smooth(self.age / self.span)
        self.age += self.dt
        u = {k: raw[k] + w * self.offset[k] for k in raw}
        self.last = self._protect(o, u)
        return dict(self.last, sideslip=0.0)

    # ---- speed ----
    def _vref(self, o, t):
        """Wanted true airspeed, ft/s; None when the throttle is set directly."""
        if "throttle" in t:
            return None
        a = o["V"] / max(o["mach"], 0.05)
        v = t["keas"] / keas_of(o["qbar"]) * o["V"] if "keas" in t else t.get("mach", self.held["mach"]) * a
        k = max(keas_of(o["qbar"]), 1.0)
        return clip(v, self.lim["keas_min"] / k * o["V"], 0.985 * self.lim["keas_max"] / k * o["V"])

    def _throttle(self, o, t):
        v = self._vref(o, t)
        if v is None:
            self.verr = 0.0
            self.trim, self.integral = float(t["throttle"]), 0.0
            return self.trim
        self.verr = e = v - o["V"]
        u = self.trim + GAIN["speed"] * e + self.integral
        if (u < 100 or e < 0) and (u > 0 or e > 0) and abs(e) < 60:
            self.integral += GAIN["speed_i"] * e * self.dt
        return clip(u, 0.0, 100.0)

    # ---- height ----
    def _climb_rate(self, o, t):
        up, down = t.get("climb", self.lim["climb"]) / 60, t.get("climb", self.lim["descent"]) / 60
        e = t.get("alt", self.held["alt"]) - o["alt"]
        h = clip(GAIN["alt"] * e, -down, up)
        if self.last["throttle"] > 99 and self.verr > 5 and h > 0:
            h *= clip(1 - (self.verr - 5) / 25, 0, 1)
            self.flags.add("full power: climb cut back to keep speed")
        step = 8.0 * self.dt
        self.climb += clip(h - self.climb, -step, step)
        return self.climb  # quarter-g change of climb rate at most

    def _lift(self, o, t):
        """Vertical share of load factor needed: gravity along the path plus the height loop."""
        c = self._climb_rate(o, t)
        return math.cos(math.radians(o["gamma"])) + clip(GAIN["hdot"] * (c - o["hdot"]) / G0, -0.5, 0.5)

    def _nz(self, o, t):
        self.up = self._lift(o, t)
        need = lambda bank: self.up / max(math.cos(math.radians(bank)), math.cos(math.radians(self.lim["bank_turn"])))
        if "g" in t:
            return min(
                need(abs(o["phi"]) + 4.0), t["g"]
            )  # the pull builds up with the bank, so the height holds during entry; full g from 4 deg short of the bank, where 1 deg is worth almost 1 g
        return need(o["phi"])

    # ---- track ----
    def _course_error(self, o, t):
        if "leg" not in t:
            return wrap(t.get("course", self.held["course"]) - o["course"])
        n0, e0, n1, e1 = t["leg"]
        track = math.degrees(math.atan2(e1 - e0, n1 - n0))
        s, c = math.sin(math.radians(track)), math.cos(math.radians(track))
        off = -(o["north"] - n0) * s + (o["east"] - e0) * c
        self.offtrack = off
        cut = math.degrees(math.atan(clip(GAIN["xtrack"] * off / o["V"] * 1.6, -1.0, 1.0)))
        return wrap(track - cut - o["course"])

    def _bank(self, o, t):
        if "g" in t:
            return t.get("side", 1) * min(
                math.degrees(math.acos(clip(self.up / max(t["g"], 1.0), -1, 1))), self.lim["bank_turn"]
            )
        e, top = self._course_error(o, t), t.get("bank", self.lim["bank"])
        return clip(math.degrees(math.atan(o["V"] / G0 * math.radians(GAIN["course"] * e))), -top, top)

    def _roll(self, o, t):
        self.bank = self._bank(o, t)
        r = t.get("roll", self.lim["roll_rate"])
        return clip(GAIN["bank"] * wrap(self.bank - o["phi"]), -r, r)

    # ---- protection ----
    def _protect(self, o, u):
        k, L = keas_of(o["qbar"]), self.lim
        bank = math.cos(math.radians(o["phi"]))
        if k > 0.985 * L["keas_max"]:
            u["throttle"] = 0.0
            u["nz"] += clip((k - 0.985 * L["keas_max"]) / 12, 0, 1.5) * (1 if bank > 0 else 0)
            self.flags.add("dive speed protection")
        if k < 1.03 * L["keas_min"]:
            u["throttle"] = 100.0
            u["nz"] = min(u["nz"], 1.0) - clip((1.03 * L["keas_min"] - k) / 20, 0, 0.6)
            self.flags.add("low speed protection")
        return dict(
            nz=clip(u["nz"], L["nz_min"], L["nz_max"]),
            roll_rate=clip(u["roll_rate"], -300, 300),
            throttle=clip(u["throttle"], 0, 100),
        )


# ---- missions ----
@dataclass
class Leg:
    """One target and the test that ends it: a time (s), a waypoint passed, or a condition on (outputs, seconds in the leg)."""

    name: str
    target: dict
    seconds: float = 1e9  # longest time allowed
    to: tuple | None = None  # waypoint (north, east), ft
    until: object = None


@dataclass
class Mission:
    name: str
    alt: float
    mach: float
    legs: list
    gust: str | None = None  # "moderate" turbulence
    note: str = ""
    fuel: float = 1.0  # share of internal fuel at the start
    course: float = 0.0
    log: list = field(default_factory=list)


class Pilot:
    """Flies a mission: gives the guide its target, moves on when a leg is done, and stops at the end."""

    def __init__(self, mission, guide):
        self.m, self.g, self.i, self.t0, self.done, self.log = mission, guide, 0, 0.0, False, []
        self.start = None

    def _begin(self, o):
        leg = self.m.legs[self.i]
        self.start = (o["north"], o["east"])
        self.t0 = o["t"]
        tg = dict(leg.target, name=leg.target.get("name", leg.name))
        if leg.to:
            tg["leg"] = (
                (*self.start, *leg.to)
                if self.i == 0 or not self.m.legs[self.i - 1].to
                else (*self.m.legs[self.i - 1].to, *leg.to)
            )
        self.target = tg
        self.log.append([round(o["t"], 1), leg.name])

    def _over(self, o):
        leg, t = self.m.legs[self.i], o["t"] - self.t0
        if t > leg.seconds or (leg.until and leg.until(o, t)):
            return True
        if not leg.to:
            return False
        n0, e0, n1, e1 = self.target["leg"]
        d = math.hypot(n1 - n0, e1 - e0)
        left = ((n1 - o["north"]) * (n1 - n0) + (e1 - o["east"]) * (e1 - e0)) / d
        lead = 0.0  # distance left along the leg; start the turn early
        nxt = self.m.legs[self.i + 1] if self.i + 1 < len(self.m.legs) else None
        if nxt and nxt.to:
            turn = abs(wrap(math.degrees(math.atan2(nxt.to[1] - e1, nxt.to[0] - n1) - math.atan2(e1 - e0, n1 - n0))))
            R = o["V"] ** 2 / G0 / math.tan(math.radians(nxt.target.get("bank", 30.0)))
            lead = R * math.tan(math.radians(min(turn, 150) / 2)) + 1.5 * o["V"]
        return left < lead

    def step(self, o):
        if self.start is None:
            self.g.reset(o)
            self._begin(o)
        elif not self.done and self._over(o):
            if self.i + 1 < len(self.m.legs):
                self.i += 1
                self._begin(o)
            else:
                self.done = True
        return self.g.step(o, self.target)


def missions(sustained=(4.0, 7.0), nm=6076.12):
    """The four flights. sustained: (g the engine can hold, hard-turn g) at Mach 0.9 and 15,000 ft."""
    P = lambda n, e: (n * nm, e * nm)
    at = lambda key, v, tol: lambda o, t: abs(o[key] - v) < tol
    at("alt", 40000, 300)
    s, h = sustained
    out = dict(alt=15000, mach=0.9, roll=35, bank=30)  # roll out at 35 deg/s: the g needs about a second to come off

    def to(course, g, least=5):
        lead = 3.2 * math.degrees(G0 * math.sqrt(g * g - 1) / (0.9 * 1057))
        return lambda o, t: t > least and abs(wrap(course - o["course"])) < lead  # start the roll-out 3.2 s early

    return dict(
        cruise=Mission(
            "Climb and cruise",
            10000,
            0.6,
            [
                Leg("hold", {}, 10),
                Leg("climb", dict(alt=40000, mach=0.85, climb=9000, bank=30), to=P(45, 0), seconds=500),
                Leg("cruise", dict(alt=40000, mach=0.85, bank=30), to=P(60, 25)),
                Leg("cruise", dict(alt=40000, mach=0.85, bank=30), to=P(45, 50)),
                Leg("descent", dict(alt=10000, mach=0.6, climb=6000, bank=30), to=P(-10, 50)),
                Leg("hold", dict(alt=10000, mach=0.6), 30),
            ],
        ),
        dash=Mission(
            "Supersonic dash",
            40000,
            0.9,
            [
                Leg("hold", {}, 10),
                Leg("dash", dict(alt=40000, mach=1.4), 420, until=lambda o, t: o["mach"] > 1.395),
                Leg("hold", dict(alt=40000, mach=1.4), 60),
                Leg("cruise", dict(alt=40000, mach=0.9), 150, until=lambda o, t: o["mach"] < 0.91),
            ],
            note="thrust above Mach 1 is a placeholder",
        ),
        turns=Mission(
            "Turning circuit",
            15000,
            0.9,
            [
                Leg("hold", {}, 8),
                Leg("turn", dict(alt=15000, mach=0.9, g=s, side=1, roll=120), 60, until=to(0, s, 15)),
                Leg("hold", dict(out, course=0), 20),
                Leg("turn", dict(alt=15000, mach=0.9, g=h, side=-1, roll=120), 60, until=to(180, h)),
                Leg("hold", dict(out, course=180), 25),
                Leg("turn", dict(alt=15000, mach=0.9, g=h, side=1, roll=120), 60, until=to(0, h)),
                Leg("hold", dict(out, course=0), 20),
            ],
            fuel=0.5,
        ),
        low=Mission(
            "Low-altitude leg in moderate turbulence",
            1000,
            0.8,
            [
                Leg("hold", {}, 5),
                Leg("cruise", dict(alt=1000, mach=0.8, bank=45), to=P(8, 0)),
                Leg("cruise", dict(alt=1000, mach=0.8, bank=45), to=P(14, 8)),
                Leg("cruise", dict(alt=1000, mach=0.8, bank=45), to=P(22, 8)),
            ],
            gust="moderate",
            fuel=0.5,
        ),
    )
