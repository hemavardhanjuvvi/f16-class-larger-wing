"""Inner flight-control loops, 80 Hz, and their automatic tuning. Units and signs: see autopilot/__init__.py.

Pitch: two separate parts. Command path: a second-order model of the g response (damping 0.85, CAP about 0.6) and the tail that response takes, from a
       table of trims and the linear model. Feedback, for margins and gusts only, acts on the difference from the model:
       tail = lead[ ff + Ka*(a - a_model) + Kq*(qe - qe_model) - Kp*e - Ki*integral(e) ],   e = g_model + Kc*qe_model - nz - Kc*qe
       qe = q less the rate a steady turn needs (so it is the rate of change of alpha); a = lagged alpha vane plus 0.1 s of qe, which removes the
       vane filter's lag; Upper limit: the g command never exceeds the TP-1538 g/alpha line
       (9 g to 15 deg, 1 g at about 25 deg). Lower limit: nz_min(qbar) and alpha_min.
Roll:  roll rate about the velocity vector, proportional + integral + feedforward, command cut at high alpha and with large tail angles (TP-1538 system B).
Yaw:   washed-out (yaw rate about the lift axis less the coordinated-turn rate), lateral acceleration, aileron-rudder interconnect.
Sensors: lags of TP-1538 inside the law (alpha 0.1 s, rates and accelerations 0.02 s). Output is one frame (12.5 ms) late.
Run `python -m autopilot.law` to redo data/stage6_gains.json.
"""

import json
import math
from functools import lru_cache
from pathlib import Path
import numpy as np
import yaml

ROOT = Path(__file__).parents[1]
GAINS = ROOT / "data/stage6_gains.json"
R2D, G0, RATE = 180 / math.pi, 32.174, 80.0
CFG = yaml.safe_load((ROOT / "data/autopilot.yaml").read_text(encoding="utf-8"))
_v = lambda *k: __import__("functools").reduce(lambda d, i: d[i], k, CFG)["value"]
LIM = {s: (*_v("actuators", s, "pos"), _v("actuators", s, "rate")) for s in ("tail", "flap", "aileron", "rudder")}
TAU_A, TAU_G, TAU_N = _v("sensors", "alpha_lag"), _v("sensors", "rate_gyro_lag"), _v("sensors", "nz_lag")
NZ_MAX, NZ_MIN, A_MIN = (
    _v("command_limits", "nz_max"),
    _v("command_limits", "nz_min"),
    _v("command_limits", "alpha_min"),
)
A_BRK, A_SLOPE = _v("command_limits", "nz_reduction_with_alpha").values()
P_MAX, P_RED = _v("command_limits", "roll_rate_max"), _v("command_limits", "roll_rate_reduction")
FLAP_Q = 600.0  # psf, as in plant.py
T_REF = 0.08  # s: sensors, computing frame, hold and what the lead filter leaves of the actuator lag; the model is compared this much later
ZETA, KICK, T_CMD = (
    0.85,
    8.0,
    0.12,
)  # damping of the g model; largest tail kick for its acceleration, deg; s, lag on the stick that keeps the tail inside 60 deg/s
W_REF, INERTIA = (
    dict(baseline=20500.0, larger=21746.0),
    0.96,
)  # lb, weight the gains belong to; (Izz - Ixx) / Iyy, both aircraft
TAIL_USE = 0.5  # share of the nose-down tail still free that roll coupling may use
SLIP = 0.0  # weight of a sideslip term in the angle rate. Keep it at 0: at 1 it steadies g in a single fast roll, but control was lost
# in hard roll reversals and rolls while pushing (Mach 0.6 to 0.9, 20,000 to 35,000 ft), see tests/test_law.py
CALM = (
    350.0,
    700.0,
    0.6,
    1.1,
)  # psf, psf: between these the g model slows to 0.6 of its frequency and the tail feedforward grows to 1.1, which
# keeps pulls inside the g limits when the aircraft is less stable than the data says. Feedback, so margins, unchanged
BOOST = 8.0  # integrator gain times this while g is outside its limits
LOW_Q = (25.0, 60.0)  # psf: the g command falls from 9 to 0.3 here, so that the nose drops before the airspeed is gone
ROLL_PUSH = 120.0  # deg/s, roll command limit at -1 g and below
A_ROLL_OFF = 29.0  # TP-1538: above this alpha the ailerons and rudder only stop yaw rate
WASH, AW, P_TAU, LEAD = (
    3.0,
    0.15,
    0.30,
    0.4,
)  # s: yaw washout; anti-windup; roll model time constant; alpha limiter look-ahead (assumed)
# Filters on the commands. Tail: lead that cancels part of the actuator lag (zero, pole, s). Ailerons: wide notch for a wing bending mode anywhere from
# 5 to 14 Hz, 1.3 times that in roll (centre Hz, damping top and bottom). Rudder: none. All assumed.
NOTCH = dict(np=(0.0495, 0.022), nr=(10.5, 0.20, 1.00), ny=None)
KC_MAX, KC_Q = (
    0.08,
    (250.0, 500.0),
)  # g per deg/s of qe added to nz at low dynamic pressure, faded out between these qbar, psf (assumed)

PITCH, LAT = ("Ka", "Kq", "Kp", "Ki"), ("Lp", "Li", "Yr", "Yn", "ARI")
NODES = (
    -4.0,
    0.0,
    2.0,
    4.0,
    6.0,
    8.0,
    10.0,
)  # g beyond 1 g (at the reference weight) where the law knows angle of attack (A) and tail (D), less their 1 g values
TAB = {c: tuple(f"{c}{i}" for i in range(len(NODES))) for c in "AD"}
FF = (*TAB["A"], *TAB["D"], "F1", "F2", "W1", "W2", "L0", "L1")  # command path: see Tuner.feedforward
POWER = dict(
    Ka=1,
    Kq=1,
    Kp=1,
    Ki=1,
    Lp=1,
    Li=1,
    Yr=1,
    Yn=1,
    ARI=0,
    n_alpha=-1,
    dr_beta=0,
    **{n: 1 for c in "AD" for n in TAB[c]},
    F1=1,
    F2=2,
    W1=0,
    W2=0,
    L0=0,
    L1=1,
)  # K*qbar^power is interpolated
IN = ("nz", "q", "alpha", "p", "r", "ny", "phi", "theta")
OUT = ("tail", "flap", "aileron", "rudder")
ST = (
    "beta",
    "nz",
    "q",
    "alpha",
    "acomp",
    "p",
    "r",
    "ny",
    "wash",
    "gc",
    "gm",
    "gd",
    "gl",
    "dl",
    "pm",
    "pl",
    "Ip",
    "Ir",
    "np1",
    "np2",
    "nr1",
    "nr2",
    "ny1",
    "ny2",
    "utail",
    "uflap",
    "uail",
    "urud",
)
IX = {k: i for i, k in enumerate(ST)}


def lag(tau, T):
    """Bilinear first-order lag: y = b*x + s, s' = b*x + a*y."""
    return T / (2 * tau + T), (2 * tau - T) / (2 * tau + T)


def notch_coef(spec, T):
    if spec is None:
        return 1.0, 0.0, 0.0, 0.0, 0.0
    if len(spec) == 2:  # lead (1 + a s) / (1 + b s)
        a, b = spec
        return (2 * a + T) / (2 * b + T), (T - 2 * a) / (2 * b + T), 0.0, (T - 2 * b) / (2 * b + T), 0.0
    hz, z1, z2 = spec
    w = 2 / T * math.tan(math.pi * hz * T)
    k = 2 / T
    d = k * k + 2 * z2 * w * k + w * w
    return (
        (k * k + 2 * z1 * w * k + w * w) / d,
        2 * (w * w - k * k) / d,
        (k * k - 2 * z1 * w * k + w * w) / d,
        2 * (w * w - k * k) / d,
        (k * k - 2 * z2 * w * k + w * w) / d,
    )


def flap_limit(qbar):
    """Travel of each flaperon, deg: 21.5, less above 600 psf (Plant.flap_limit)."""
    return LIM["aileron"][1] * min(1.0, FLAP_Q / max(qbar, 1.0))


def clip(x, lo, hi):
    return lo if x < lo else hi if x > hi else x


def table(g, k, names):
    """Straight-line interpolation in NODES at g, carried on beyond both ends."""
    v = g - 1.0
    i = 1
    while i < len(NODES) - 1 and v > NODES[i]:
        i += 1
    a, b = k[names[i - 1]], k[names[i]]
    return a + (b - a) * (v - NODES[i - 1]) / (NODES[i] - NODES[i - 1])


def kc(qbar):
    return KC_MAX * clip((KC_Q[1] - qbar) / (KC_Q[1] - KC_Q[0]), 0.0, 1.0)


def nz_line(a):
    """Largest g command at this alpha (TP-1538 Fig. 63): the lowest of three straight lines, each (value here, slope in g/deg)."""
    return (
        (NZ_MAX, 0.0),
        (NZ_MAX - A_SLOPE[0] * (a - A_BRK[0]), A_SLOPE[0]),
        (NZ_MAX - A_SLOPE[0] * (A_BRK[1] - A_BRK[0]) - A_SLOPE[1] * (a - A_BRK[1]), A_SLOPE[1]),
    )


@lru_cache(None)
def _load(path, stamp):
    return json.loads(Path(path).read_text())


class Schedule:
    """Gains against Mach and dynamic pressure for one aircraft."""

    def __init__(self, name, data=None):
        d = (data or _load(str(GAINS), GAINS.stat().st_mtime))["gains"][name]
        self.mach = [r["mach"] for r in d]
        self.rows = [
            (
                np.log(r["qbar"]),
                np.array(
                    [np.array(r.get(k, [0.0] * len(r["qbar"]))) * np.array(r["qbar"]) ** p for k, p in POWER.items()]
                ),
            )
            for r in d
        ]
        self.key = None

    def __call__(self, mach, qbar):
        key = (round(mach, 3), round(qbar, 0))
        if key != self.key:
            m, lq = clip(mach, self.mach[0], self.mach[-1]), math.log(max(qbar, 20.0))
            j = min(max(int(np.searchsorted(self.mach, m)) - 1, 0), len(self.mach) - 2)
            f = (m - self.mach[j]) / (self.mach[j + 1] - self.mach[j])
            row = lambda r: np.array([np.interp(lq, r[0], v) for v in r[1]])
            v = (1 - f) * row(self.rows[j]) + f * row(self.rows[j + 1])
            self.key, self.val = key, {k: float(x) * max(qbar, 20.0) ** -p for (k, p), x in zip(POWER.items(), v)}
        return self.val


class Law:
    def __init__(self, aircraft, relief=True, rate=RATE, gains=None):
        self.name = aircraft if isinstance(aircraft, str) else aircraft.name
        self.T = T = 1.0 / rate
        self.sched, self.fixed = (Schedule(self.name) if gains is None else None), gains
        self.fa, self.fg, self.fn = lag(TAU_A, T), lag(TAU_G, T), lag(TAU_N, T)
        self.notch = {k: notch_coef(v, T) for k, v in NOTCH.items()}
        self.relief = None
        if relief:
            try:
                from .relief import Relief
            except ImportError:
                pass
            else:
                self.relief = Relief(aircraft)
        self.heavy = getattr(aircraft, "weight", W_REF[self.name]) / W_REF[self.name]  # fuel gauge at the start
        self.x, self.info = [0.0] * len(ST), {}

    def gains(self, y):
        k = dict(self.fixed or self.sched(y["mach"], y["qbar"]))
        f = clip((y["qbar"] - CALM[0]) / (CALM[1] - CALM[0]), 0.0, 1.0)
        w, d = 1 + (CALM[2] - 1) * f, 1 + (CALM[3] - 1) * f
        k["W1"] *= w
        k["W2"] *= w * w
        for n in TAB["D"]:
            k[n] *= d
        return k

    def core(self, x, y, pilot, k, extra=(0.0, 0.0), limits=True):
        """One frame. Returns new state and the commands computed now (they leave the computer one frame later)."""
        T, n = self.T, list(x)

        def filt(name, u, c):
            i = IX[name]
            v = c[0] * u + x[i]
            n[i] = c[0] * u + c[1] * v
            return v

        def notch(name, u):
            b0, b1, b2, a1, a2 = self.notch[name]
            i = IX[name + "1"]
            v = b0 * u + x[i]
            n[i], n[i + 1] = b1 * u - a1 * v + x[i + 1], b2 * u - a2 * v
            return v

        c = R2D * G0 / max(y["V"], 100.0)
        th, ph = y["theta"] / R2D, y["phi"] / R2D
        nz, q, av = filt("nz", y["nz"], self.fn), filt("q", y["q"], self.fg), filt("alpha", y["alpha"], self.fa)
        p, r, ny = filt("p", y["p"], self.fg), filt("r", y["r"], self.fg), filt("ny", y["ny"], self.fn)
        # Pitch
        qe = (
            q
            - c * (nz - math.cos(th) * math.cos(ph))
            - SLIP * math.tan(filt("beta", y.get("beta", 0.0), self.fg) / R2D) * p
        )  # rolling with sideslip changes the angle too
        al = av + TAU_A * filt("acomp", qe, self.fa)
        cmd, na = pilot.get("nz", 1.0), max(k["n_alpha"], 0.02) / self.heavy
        lo = float(np.interp(y["qbar"], NZ_MIN["qbar_psf"], NZ_MIN["nz"]))
        if limits:  # g the lift slope reaches at the alpha limits, from where the aircraft is now
            up = min(nz + (g - nz) * na / (na + d) for g, d in nz_line(al)[1:])
            cmd = max(clip(cmd, lo, NZ_MAX), nz + na * (A_MIN - al))
            cmd = min(
                cmd, max(up, 0.0), 0.3 + (NZ_MAX - 0.3) * clip((y["qbar"] - LOW_Q[0]) / (LOW_Q[1] - LOW_Q[0]), 0.0, 1.0)
            )
        cmd = n[IX["gc"]] = x[IX["gc"]] + (1 - math.exp(-T / T_CMD)) * (cmd - x[IX["gc"]])
        # Command path: second-order model of the g response, and the tail it takes. The feedback only sees the difference from the model
        w1, w2, gm, gd = k["W1"], k["W2"], x[IX["gm"]], x[IX["gd"]]
        gdd = w2 * (cmd - gm) - w1 * gd
        if limits:
            m = KICK / max(abs(k["F2"]), 1e-3)
            gdd = clip(gdd, -m, m)
        n[IX["gd"]] = gd + T * gdd
        gm = n[IX["gm"]] = gm + T * n[IX["gd"]]
        gd, b = n[IX["gd"]], 1 - math.exp(-T / T_REF)
        gl = n[IX["gl"]] = x[IX["gl"]] + b * (gm - x[IX["gl"]])
        dl = n[IX["dl"]] = x[IX["dl"]] + b * (gd - x[IX["dl"]])
        h = self.heavy

        def steady(g, c):  # table over g at the reference weight; heavier = more lift for the same g
            if not limits:
                return k[c[2]] / NODES[2] * g * h
            return table(g * h, k, c) - table(h, k, c)

        ff = steady(gm, TAB["D"]) + h * (k["F1"] * gd + k["F2"] * gdd)
        am, qm = steady(gl, TAB["A"]), dl / na
        cb = kc(y["qbar"])
        e = gl + cb * qm - nz - cb * qe
        if limits:
            soon = al + LEAD * qe  # alpha LEAD seconds from now
            e = min(e, *((g - nz) * na / (na + d) for g, d in nz_line(soon)[1:]))
            e = max(e, na * (A_MIN - soon), lo - nz - cb * qe)
        integ = x[IX["Ip"]] - k["Ki"] * T * e * (
            BOOST if limits and (nz > NZ_MAX and e < 0 or nz < lo and e > 0) else 1.0
        )
        # pitch-up from rolling, (Izz - Ixx) p r, cancelled with the tail; m_tail = deg/s2 per deg
        m_tail = 1 / max(-k["F2"] * max(k["n_alpha"], 0.02), 1e-3)
        couple = INERTIA * p * r / R2D / m_tail if limits else 0.0
        raw = notch("np", k["Ka"] * (al - am) + k["Kq"] * (qe - qm) - k["Kp"] * e + integ + ff + couple) + extra[0]
        old = x[IX["utail"]]
        tail = (
            raw if not limits else clip(clip(raw, old - LIM["tail"][2] * T, old + LIM["tail"][2] * T), *LIM["tail"][:2])
        )
        n[IX["Ip"]] = integ + (
            (clip(raw, *LIM["tail"][:2]) - raw) * min(1.0, T / AW) if limits else 0.0
        )  # travel only: bleeding on the rate limit spoils the integrator
        # Roll
        ca, sa = math.cos(al / R2D), math.sin(al / R2D)  # the filtered vane, as everywhere else in the law
        if not limits:
            ca, sa = math.cos(self.a0 / R2D), math.sin(self.a0 / R2D)
        ps, rs = p * ca + r * sa, r * ca - p * sa
        pc = pilot.get("roll_rate", 0.0)
        if limits:
            free = max(LIM["tail"][1] - 2.0 - max(old - couple, 0.0), 0.0)  # nose-down tail left for roll coupling
            pm = min(
                max(P_RED["floor"], P_MAX - P_RED["per_deg_alpha_above_15"] * max(al - 15, 0)),
                P_MAX * clip(y["qbar"] / 300.0, 0.25, 1.0),
            )
            pm = min(pm, P_MAX + (ROLL_PUSH - P_MAX) * clip(-min(gm, nz), 0.0, 1.0))
            pm = min(
                pm, math.sqrt(TAIL_USE * free * m_tail * R2D * 2 / INERTIA / max(math.sin(2 * abs(al) / R2D), 0.02))
            )
            pc = clip(pc, -pm, pm)
        pm_ = x[IX["pm"]]
        pd = (pc - pm_) / P_TAU
        pm_ = n[IX["pm"]] = pm_ + T * pd
        pl = n[IX["pl"]] = x[IX["pl"]] + b * (pm_ - x[IX["pl"]])
        ep = pl - ps
        ir = x[IX["Ir"]] - k["Li"] * T * ep
        raw = notch("nr", -k["Lp"] * ep + k["L0"] * k["L1"] * pm_ + k["L1"] * pd + ir)
        if limits and al > A_ROLL_OFF:
            raw = r  # departure prevention: aileron rolls against the yaw
        old = x[IX["uail"]]
        room = flap_limit(y["qbar"])
        ail = (
            raw
            if not limits
            else clip(clip(raw, old - LIM["aileron"][2] * T, old + LIM["aileron"][2] * T), -room, room)
        )
        n[IX["Ir"]] = ir + ((clip(raw, -room, room) - raw) * min(1.0, T / AW) if limits else 0.0)
        # Yaw
        yr = rs - c * math.sin(ph) * math.cos(th)
        w = x[IX["wash"]]
        n[IX["wash"]] = w + T / WASH * (yr - w)
        fade = clip((30 - al) / 10, 0.0, 1.0)
        raw = (
            notch("ny", k["Yr"] * (yr - w) + k["Yn"] * ny)
            + k["ARI"] * ail
            + k["dr_beta"] * pilot.get("sideslip", 0.0) * fade
        )
        if limits and al > A_ROLL_OFF:
            raw = 0.75 * r
        old = x[IX["urud"]]
        rud = (
            raw
            if not limits
            else clip(clip(raw, old - LIM["rudder"][2] * T, old + LIM["rudder"][2] * T), *LIM["rudder"][:2])
        )
        # Flaps get what the ailerons leave
        flap, old = extra[1], x[IX["uflap"]]
        if limits:
            room -= abs(ail)
            flap = clip(clip(flap, old - LIM["flap"][2] * T, old + LIM["flap"][2] * T), -room, room)
        n[IX["utail"]], n[IX["uflap"]], n[IX["uail"]], n[IX["urud"]] = tail, flap, ail, rud
        self.info = dict(
            nz_ref=gm, nz_limit=min(g for g, _ in nz_line(al)), alpha_est=al, error=e, integral=n[IX["Ip"]]
        )
        return n, (tail, flap, ail, rud)

    def reset(self, start, cmd=None):
        """Start in steady flight: start = a Trim or an outputs dict; cmd = the commands that hold it."""
        y = start if isinstance(start, dict) else start.outputs
        cmd = cmd if cmd is not None else getattr(start, "cmd", None) or {s: y.get(s, 0.0) for s in OUT + ("throttle",)}
        _T, x, k = self.T, [0.0] * len(ST), self.gains(y)
        c = R2D * G0 / max(y["V"], 100.0)
        cth, ph = math.cos(y["theta"] / R2D), y["phi"] / R2D
        qe = y["q"] - c * (y["nz"] - cth * math.cos(ph))
        for name, u, f in (
            ("nz", y["nz"], self.fn),
            ("q", y["q"], self.fg),
            ("alpha", y["alpha"], self.fa),
            ("acomp", qe, self.fa),
            ("p", y["p"], self.fg),
            ("r", y["r"], self.fg),
            ("ny", y["ny"], self.fn),
        ):
            x[IX[name]] = u * (1 - f[0])
        x[IX["gc"]] = x[IX["gm"]] = x[IX["gl"]] = y["nz"]
        h, g = self.heavy, y["nz"]
        a_ref, d_ref = (table(g * h, k, TAB[c]) - table(h, k, TAB[c]) for c in "AD")
        ca, sa = math.cos(y["alpha"] / R2D), math.sin(y["alpha"] / R2D)
        ps, rs = y["p"] * ca + y["r"] * sa, y["r"] * ca - y["p"] * sa
        x[IX["pm"]] = x[IX["pl"]] = ps
        yr = rs - c * math.sin(ph) * cth
        ail = cmd.get("aileron", 0.0)
        x[IX["wash"]] = yr - (cmd.get("rudder", 0.0) - k["ARI"] * ail - k["Yn"] * y["ny"]) / k["Yr"] if k["Yr"] else yr
        for nm, u in (("np", cmd["tail"]), ("nr", ail), ("ny", cmd.get("rudder", 0.0) - k["ARI"] * ail)):
            b0, b1, b2, a1, a2 = self.notch[nm]
            x[IX[nm + "1"]], x[IX[nm + "2"]] = u * (1 - b0), u * (b2 - a2)
        x[IX["Ip"]] = cmd["tail"] - k["Ka"] * (y["alpha"] + TAU_A * qe) - k["Kq"] * qe - k["Kp"] * kc(y["qbar"]) * qe
        x[IX["Ip"]] += k["Ka"] * a_ref - d_ref
        x[IX["Ir"]] = ail - k["L0"] * k["L1"] * ps
        for s, nm in zip(OUT, ("utail", "uflap", "uail", "urud")):
            x[IX[nm]] = cmd.get(s, 0.0)
        self.x, self.throttle = x, cmd.get("throttle", 0.0)
        if self.relief:
            self.relief.reset(y)

    def step(self, y, pilot):
        extra, pilot = (0.0, 0.0), dict(pilot)
        if self.relief:
            nzc = clip(pilot.get("nz", 1.0), float(np.interp(y["qbar"], NZ_MIN["qbar_psf"], NZ_MIN["nz"])), NZ_MAX)
            o = self.relief.step(y, nzc, self.T)
            pilot["nz"], extra = o.get("nz_cmd", nzc), (o.get("tail", 0.0), o.get("flap", 0.0))
        i = IX["utail"]
        late = self.x[i : i + 4]
        self.x, _ = self.core(self.x, y, pilot, self.gains(y), extra)
        throttle, self.throttle = self.throttle, pilot.get("throttle", self.throttle)
        return dict(zip(OUT, late), throttle=throttle)

    def linear(self, alt=None, mach=None, outputs=None, gains=None):
        """Discrete controller x' = A x + B y, u = C x about a flight condition (limits off, schedule frozen).
        y = IN (deg, deg/s, g), then the commands nz, roll_rate, sideslip, then the relief tail and flap; u = OUT."""
        y0 = outputs
        if y0 is None:
            from f16sim.atmosphere import atmosphere

            rho, a, *_ = atmosphere(alt)
            y0 = dict(V=a * mach, mach=mach, qbar=0.5 * rho * (a * mach) ** 2, alpha=2.0, theta=2.0)
        y0 = {**dict(nz=1.0, q=0.0, p=0.0, r=0.0, ny=0.0, phi=0.0), **y0}
        k = gains or self.gains(y0)
        self.a0, nx, names = y0["alpha"], len(ST), IN + ("c_nz", "c_p", "c_b", "r_tail", "r_flap")
        x0 = [0.0] * nx

        def f(x, d):
            y = dict(y0)
            for s, v in zip(IN, d):
                y[s] = y0[s] + v
            return np.array(
                self.core(x, y, dict(nz=1 + d[8], roll_rate=d[9], sideslip=d[10]), k, (d[11], d[12]), limits=False)[0]
            )

        z, h = np.zeros(len(names)), 1e-3
        A = np.column_stack([(f(list(e), z) - f(list(-e), z)) / (2 * h) for e in h * np.eye(nx)])
        B = np.column_stack([(f(x0, e) - f(x0, -e)) / (2 * h) for e in h * np.eye(len(names))])
        C = np.zeros((4, nx))
        C[range(4), range(nx - 4, nx)] = 1.0
        return dict(
            A=A, B=B, C=C, D=np.zeros((4, len(names))), states=ST, inputs=names, outputs=OUT, dt=self.T, gains=k
        )


# Tuning ------------------------------------------------------------------------------------------------------------------------------------------------
SIG, NOM, COR = (
    0.05,
    (6.6, 49.0),
    (5.0, 34.0),
)  # 1/s: growth allowed for the spiral; design targets, dB and deg, a little above the requirement
WORKERS, STRUCT = 5, 9.0
# Pitch is searched as: stiffness (deg of tail per g at 300 psf), the share of it that g feedback carries (the rest is alpha feedback), Kq, 1 / integral time.
# At least half goes to g: that costs 0.1 dB, and an error in the assumed lift slope then no longer sets the g reached.
UNIT = dict(Kq=0.5, Lp=0.1, Li=0.1, Yr=0.6, Yn=15.0, ARI=0.5)  # typical size at 300 psf
BOUNDS = dict(
    Ka=(0.2, 12),
    Kp=(0.5, 1.5),
    Kq=(0, 6),
    Ki=(0.1, 4),
    Lp=(0.05, 6),
    Li=(0.4, 5),
    Yr=(0.05, 5),
    Yn=(-4, 4),
    ARI=(-1, 4),
)
LON = [0, 1, 6, 7]  # alpha, q and the leading-edge flap in the reduced model


class Tuner:
    """Reduced models (nominal and uncertainty corners) at one flight point as frequency responses, and the cost of a set of gains."""

    def __init__(self, name, alt, mach):
        from . import margins as M

        T, self.name, self.alt, self.mach = 1 / RATE, name, alt, mach
        self.y = M.rigid(name, alt, mach)["y"]
        self.q, a0, V = self.y["qbar"], self.y["alpha"] / R2D, self.y["V"]
        w = np.unique(np.concatenate([np.geomspace(0.02, math.pi * RATE, 150), np.geomspace(35, 130, 24)]))
        flex = [2 * math.pi * hz * f for hz in M.BEND_SWEEP for f in (1, M.ANTI)]
        ws = np.array([v * d for v in flex for d in (1 - 2 * M.ZETA, 1 - M.ZETA, 1, 1 + M.ZETA, 1 + 2 * M.ZETA)])
        nf = 640
        wt = np.arange(nf // 2 + 1) * 2 * math.pi * RATE / nf
        self.t, self.up = np.arange(nf) * T, np.exp(SIG * np.arange(nf) * T)
        z = np.exp((SIG + 1j * np.concatenate([w, wt, ws])) * T)
        z[len(w) + len(wt) :] = np.exp(1j * ws * T)
        self.nw, self.ns, c = len(w), len(w) + len(wt), R2D * G0 / V
        F = lambda f: f[0] * (z + 1) / (z - f[1])
        N, Nr, Ny = (
            (b0 + b1 / z + b2 / z**2) / (1 + a1 / z + a2 / z**2) / z
            for b0, b1, b2, a1, a2 in (notch_coef(NOTCH[k], T) for k in NOTCH)
        )  # with the frame of delay
        self.I = T / (1 - 1 / z)
        keep, idx, self.unst = (
            ("alpha", "q", "beta", "p", "r", "phi", "lef_lead", "lef"),
            {k: i for i, k in enumerate(IN)},
            [],
        )
        # the same gains serve all angles of attack: 1 g, two pull-ups (about 5 and 9 deg more, at most 5 and 8 g), then the uncertainty corners
        r1 = M.rigid(name, alt, mach)
        slope = r1["C"][IN.index("nz"), r1["states"].index("alpha")]
        main = [r1] + [
            M.rigid(name, alt, mach, nz=round(min(1 + a * slope, g), 2), mode="pullup") for a, g in ((5, 5.0), (9, 8.0))
        ]
        main = [m for m in main if m]
        models, self.nm = main + [m for m in [M.rigid(name, alt, mach, **k) for k in M.CORNERS] if m], len(main)
        P, L = [], []
        for r in models:
            i = [r["states"].index(k) for k in keep]
            R = dict(
                A=r["A"][np.ix_(i, i)],
                B=r["B"][i],
                C=np.vstack([r["C"][:, i], [0, 0, 1, 0, 0, 0, 0, 0]]),
                D=np.vstack([r["D"], np.zeros(4)]),
            )
            G = M.freq(M.aircraft(R, M.BEND_HZ[name]), z)
            for i, hz in enumerate(M.BEND_SWEEP):  # each peak with the mode moved there
                j = slice(self.ns + 10 * i, self.ns + 10 * i + 10)
                G[j] = M.freq(M.aircraft(R, hz), z[j])
            self.unst.append(
                [sum(np.linalg.eigvals(A).real > SIG) for A in (R["A"][np.ix_(LON, LON)], R["A"][2:6, 2:6])]
            )
            g = lambda y, u: G[:, idx[y] if y != "beta" else len(IN), OUT.index(u)]
            nz, qe = F(lag(TAU_N, T)) * g("nz", "tail"), F(lag(TAU_G, T)) * g("q", "tail")
            qe = qe - c * nz
            fa = F(lag(TAU_A, T))
            P.append([N * (fa * g("alpha", "tail") + TAU_A * fa * qe), N * qe, N * (nz + kc(self.q) * qe)])
            fg, ca, sa = F(lag(TAU_G, T)), math.cos(a0), math.sin(a0)
            wash = (z - 1) / (z - 1 + T / WASH)
            two = ("aileron", "rudder")
            ps = [fg * (g("p", u) * ca + g("r", u) * sa) for u in two]
            yr = [
                fg * (g("r", u) * ca - g("p", u) * sa) - c / R2D * math.cos(self.y["theta"] / R2D) * g("phi", u)
                for u in two
            ]
            ny = [F(lag(TAU_N, T)) * g("ny", u) for u in two]
            L.append([[Nr * ps[j], Ny * wash * yr[j], Ny * ny[j]] for j in (0, 1)])
            if r is models[0]:
                self.raw = dict(
                    nz=g("nz", "tail"),
                    q=g("q", "tail"),
                    ps=[g("p", u) * ca + g("r", u) * sa for u in two],
                    beta=[g("beta", u) for u in two],
                )
                self.n_alpha, self.dc = float(R["C"][idx["nz"], 0]), R
                self.act, self.per_deg = 1.0, abs(R["B"][1, 0]) * abs(self.n_alpha) / 9.0
        self.P, self.L, self.z, self.N, self.Nr, self.unst = (
            np.array(P),
            np.array(L),
            z,
            N,
            Nr,
            np.array(self.unst),
        )  # (model, [input,] term, freq)
        self.weight = np.array([1.0, 0.5, 0.25])
        self.main = main

    def feedforward(self, k):
        """Command path from the trims and the linear model at this point: angle of attack and tail against g (fitted to 1 g and the pull-ups), tail per
        unit of g rate and g acceleration, the model's frequency (CAP 0.6 aimed at), aileron per unit of roll acceleration, roll damping."""
        A, B, y0 = self.dc["A"], self.dc["B"], self.main[0]["y"]
        c, na = R2D * G0 / y0["V"], self.n_alpha
        tab = self.trims()
        w = clip(math.sqrt(0.6 * na * R2D), 2.5, 5.5 if self.mach < 1 else 4.5)
        roll = B[3, 2] + k["ARI"] * B[3, 3]
        return dict(
            **tab,
            F1=(c - A[1, 1] / na) / B[1, 0],
            F2=1 / na / B[1, 0],
            W1=2 * ZETA * w,
            W2=w * w,
            L0=-A[3, 3],
            L1=1 / roll,
        )

    def trims(self):
        """Angle of attack and tail at each node of g. Beyond 22 deg, 24 deg of tail or a failed trim the last slope is carried on."""
        from .plant import Aircraft, Plant

        p, out = Plant(Aircraft(self.name)), {}
        t0 = p.trim(self.alt, self.mach)
        a0, d0 = t0.outputs["alpha"], t0.outputs["tail"]
        got = {0.0: (0.0, 0.0)}
        for side in ([v for v in NODES if v > 0], [NODES[0]]):
            for v in side:
                for part in (1.0, 0.5, 0.25, 0.1):  # as far towards the node as the aircraft can be trimmed
                    t = p.trim(self.alt, self.mach, nz=1 + v * part, mode="pullup")
                    if t.ok and -12 < t.outputs["alpha"] < 22 and abs(t.outputs["tail"]) < 24:
                        break
                last = max((g for g in got if g <= v), default=0.0) if v > 0 else 0.0
                if t.ok and v * part > last or v < 0:
                    f = (v - last) / (v * part - last)
                    got[v] = tuple(
                        l + (t.outputs[s] - z - l) * f for l, s, z in zip(got[last], ("alpha", "tail"), (a0, d0))
                    )
                else:  # nothing new beyond the last node
                    prev = max(g for g in got if g < last) if last > 0 else 0.0
                    f = (v - last) / max(last - prev, 1e-6)
                    got[v] = tuple(l + (l - m) * f for l, m in zip(got[last], got[prev]))
        for i, v in enumerate(NODES):
            out[TAB["A"][i]], out[TAB["D"][i]] = got[v]
        return out

    def phys(self, x, names):
        if names is PITCH:  # order as in PITCH: stiffness, Kq, share, 1 / integral time
            u = 300 / self.q
            return dict(
                Ka=float(x[0] * (1 - x[2]) * self.n_alpha * u),
                Kq=float(x[1] * UNIT["Kq"] * u),
                Kp=float(x[0] * x[2] * u),
                Ki=float(x[0] * x[3] * u),
            )
        return {n: float(v * UNIT[n] * (300 / self.q) ** POWER[n]) for n, v in zip(names, x)}

    def penalty(self, f, loops, unst):
        """f: 1 + L or the determinant, whose turns around zero show stability, (model, freq); loops: list of L, (model, freq)."""
        a = np.angle(f[:, 1:] / f[:, :-1]).sum(1)
        s = np.angle(f[:, 0])
        bad = np.abs((a + s - math.pi * np.round(s / math.pi)) / math.pi - unst) > 0.5
        p = 50.0 * bad.sum() + (100.0 if bad[0] else 0.0)
        for L in loops:
            d = np.abs(20 * np.log10(np.abs(L) + 1e-12)), np.abs(np.degrees(np.angle(-L)))
            m = np.maximum(0, 1 - (d[0] / COR[0] + d[1] / COR[1]).min(1))[self.nm :]
            n = np.maximum(0, 1 - (d[0] / NOM[0] + d[1] / NOM[1]).min(1))[: self.nm]
            p += ((300 * n * n + 10 * n) * self.weight[: len(n)]).sum() + (12 * m * m + 0.5 * m).sum()
        return p

    def flex(self, L):
        """Loop gain at the bending peaks, wherever the mode is, has to stay STRUCT dB below 1 (nominal aircraft)."""
        return 0.3 * max(0.0, STRUCT + 20 * math.log10(np.abs(L[0, self.ns :]).max() + 1e-9))

    def impulse(self, H):
        return np.fft.irfft(H, len(self.t)) * self.up

    def pitch(self, x, full=False):
        k, n = self.phys(x, PITCH), self.nw
        pi = k["Kp"] + k["Ki"] * self.I
        L = -(k["Ka"] * self.P[:, 0] + k["Kq"] * self.P[:, 1] + pi * self.P[:, 2])
        e = self.ns
        # disturbance: g after one degree of tail out of trim, relative to the short-period response; it has to die out quickly
        y = self.impulse(self.raw["nz"][n:e] * self.act / (1 - 1 / self.z[n:e]) / (1 + L[0, n:e]))
        m = self.t < 5
        y = y[m] / self.per_deg
        j = 1.5 * float((np.abs(y) * (0.3 + self.t[m])).sum() / RATE) + 0.3 * float(np.abs(y).max())
        p = self.penalty(1 + L[:, :n], [L[:, :n]], self.unst[:, 0]) + self.flex(L)
        J = min(j, 1e3) + p + 0.004 * float(np.dot(x, x))
        return (J, j, p, y) if full else (J if np.isfinite(J) else 1e6)

    def lateral(self, x, full=False):
        k, n = self.phys(x, LAT), self.nw
        pi = k["Lp"] + k["Li"] * self.I
        a = [pi * self.L[:, j, 0] for j in (0, 1)]  # aileron command for one degree of surface j
        r = [k["Yr"] * self.L[:, j, 1] + k["Yn"] * self.L[:, j, 2] + k["ARI"] * a[j] for j in (0, 1)]
        aa, ar, ra, rr = -a[0], -a[1], -r[0], -r[1]
        det = (1 + aa) * (1 + rr) - ar * ra
        loops = [det / (1 + rr) - 1, det / (1 + aa) - 1]
        e = self.ns
        s = 2 * RATE * (self.z - 1) / (self.z + 1)
        l1 = 1 / (self.dc["B"][3, 2] + k["ARI"] * self.dc["B"][3, 3])
        ua = (-pi / (1 + T_REF * s) + l1 * (s - self.dc["A"][3, 3])) * self.Nr / (1 + P_TAU * s)
        ub = k["ARI"] * ua
        da, db = ((1 + rr[0]) * ua - ar[0] * ub) / det[0], ((1 + aa[0]) * ub - ra[0] * ua) / det[0]
        G, m = self.raw, self.t < 5
        t = self.t[m]
        p, beta = (np.cumsum(self.impulse((G[y][0] * da + G[y][1] * db)[n:e]))[m] for y in ("ps", "beta"))
        kick = self.impulse(((G["beta"][1] * (1 + aa[0]) - G["beta"][0] * ar[0]) / det[0])[n:e])[
            m
        ]  # Dutch roll: sideslip after a rudder pulse
        e = p - (1 - np.exp(-np.maximum(t - 0.07, 0) / P_TAU))
        j = (
            5 * float((e * e).sum() / RATE)
            + 8 * max(0.0, p.max() - 1.10)
            + 20 * float(np.abs(beta[t < 2]).max())
            + 1.5 * float((t * (kick / (np.abs(kick).max() + 1e-9)) ** 2).sum() / RATE)
        )
        pen = self.penalty(det[:, :n], [L[:, :n] for L in loops], self.unst[:, 1]) + sum(self.flex(L) for L in loops)
        J = min(j, 1e3) + pen + 0.004 * float(np.dot(x, x))
        return (J, j, pen, p, beta) if full else (J if np.isfinite(J) else 1e6)

    def solve(self, names, cost, start=None, pull=None):
        from scipy.optimize import differential_evolution, minimize

        b = [BOUNDS[n] for n in names]
        lo, hi = np.array(b).T
        f = cost if pull is None else lambda x: cost(x) + 0.5 * float(((np.asarray(x) - pull) ** 2).sum())
        g = lambda x: f(np.clip(x, lo, hi)) + 10 * float(np.abs(x - np.clip(x, lo, hi)).sum())
        if start is None:
            start = differential_evolution(f, b, popsize=8, maxiter=45, tol=1e-4, seed=1, polish=False, init="sobol").x
        r = min(
            (
                minimize(g, s, method="Nelder-Mead", options=dict(maxfev=450, xatol=1e-3, fatol=1e-4, adaptive=True))
                for s in (start, start * 0.8)
            ),
            key=lambda r: r.fun,
        )
        return np.clip(r.x, lo, hi)


def tune_point(job):
    """One flight point. pull = gains of the neighbours (normalised), to keep the schedule smooth."""
    from . import margins as M

    name, alt, mach, start, pull = job
    if M.rigid(name, alt, mach) is None:
        return None
    t, x = Tuner(name, alt, mach), {}
    out = dict(name=name, alt=alt, mach=mach, qbar=t.q, n_alpha=t.n_alpha)
    for g, names, cost in (("pitch", PITCH, t.pitch), ("lat", LAT, t.lateral)):
        x[g] = t.solve(names, cost, start and np.array(start[g]), pull and np.array(pull[g]))
        out.update(t.phys(x[g], names))
        out[g + "_cost"] = [round(float(v), 3) for v in cost(x[g], True)[:3]]
    out.update({a: float(b) for a, b in t.feedforward(out).items()})
    out["x"] = {k: list(map(float, v)) for k, v in x.items()}
    # rudder for one degree of steady sideslip, less what the ny feedback and interconnect already give
    R, i = t.dc, IN.index("ny")
    ail, rud = np.linalg.solve(R["B"][3:5, 2:], -R["A"][3:5, [2]]).ravel()
    out["dr_beta"] = float(rud - out["ARI"] * ail - out["Yn"] * (R["C"][i, 2] + R["D"][i, 2:] @ (ail, rud)))
    return out


def tune(names=("baseline", "larger"), passes=1):
    from concurrent.futures import ProcessPoolExecutor
    from . import margins as M

    with ProcessPoolExecutor(WORKERS) as ex:
        res = [r for r in ex.map(tune_point, [(n, h, m, None, None) for n in names for h, m in M.grid()]) if r]
        save(res)
        print("first gains saved", flush=True)
        for _ in range(passes):  # pull every point towards its neighbours in Mach and height
            by, jobs = {(r["name"], r["alt"], r["mach"]): r for r in res}, []
            for r in res:
                i, j, H, Ms = M.ALTS.index(r["alt"]), M.MACHS.index(r["mach"]), M.ALTS, M.MACHS
                nb = [by.get((r["name"], H[k], r["mach"])) for k in (i - 1, i + 1) if 0 <= k < len(H)] + [
                    by.get((r["name"], r["alt"], Ms[k])) for k in (j - 1, j + 1) if 0 <= k < len(Ms)
                ]
                nb = [b for b in nb if b] or [r]
                pull = {
                    g: list(0.5 * np.array(r["x"][g]) + 0.5 * np.mean([b["x"][g] for b in nb], 0))
                    for g in ("pitch", "lat")
                }
                jobs.append((r["name"], r["alt"], r["mach"], pull, pull))
            res = [r for r in ex.map(tune_point, jobs) if r]
    save(res)
    return res


def save(res):
    g = {}
    for r in res:
        g.setdefault(r["name"], {}).setdefault(r["mach"], []).append(r)
    out = {
        n: [
            dict(
                mach=m, qbar=[round(r["qbar"], 2) for r in rr], **{k: [float(f"{r[k]:.5g}") for r in rr] for k in POWER}
            )
            for m, rr in sorted((m, sorted(rr, key=lambda r: r["qbar"])) for m, rr in d.items())
        ]
        for n, d in g.items()
    }
    text = json.dumps(
        dict(
            about="Made by python -m autopilot.law. Degrees of surface per degree, deg/s or g; Ki and Li also per second. Interpolated as K*qbar^power in log(qbar), then in Mach.",
            power=POWER,
            notch=NOTCH,
            rate_hz=RATE,
            design_targets=dict(nominal=NOM, corner=COR),
            gains=out,
            cost=[[r["name"], r["mach"], r["alt"], r["pitch_cost"], r["lat_cost"]] for r in res],
        ),
        indent=1,
    )
    tmp = GAINS.with_suffix(".tmp")
    tmp.write_text(text)
    tmp.replace(GAINS)


if __name__ == "__main__":
    import autopilot.law as law  # so that worker processes find the same module

    for q in law.tune():
        print(
            f"{q['name']:8} M{q['mach']:<5}{q['alt']:6} q{q['qbar']:6.0f} "
            + " ".join(f"{k} {q[k]:.3g}" for k in PITCH + LAT)
            + f" | pitch {q['pitch_cost']} lat {q['lat_cost']}"
        )
