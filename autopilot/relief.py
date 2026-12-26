"""Load relief: symmetric flaperon and tail commands that cut wing-root bending in gusts, with a monitor for the vane they depend on.

Units and signs as in autopilot/__init__.py. Bending is at buttline 41.5 in.

Gusts. The vane at the nose feels the gust before the wing does. The gust angle is the vane angle less the angle the aircraft's own motion explains:
    gust = vane + q x_vane / V - integral of [q + (g/V)(cos(theta) cos(phi) - nz)] dt,   washed out with time constant WASHOUT.
Pilot manoeuvres and the aircraft's own motion cancel in it, so relief does not fight the pilot and closes almost no loop: linear() gives what is left.
An earlier version also fed back the aircraft's measured own motion. It cut long gusts further but took up to 7 dB and 18 deg from the margins, so it is gone;
predicting that motion from the gust with a filter cost no margin but did not help.
The flaperons move trailing edge up for an up gust; the tail cancels part of the flaperons' and the gust's pitching moment.
Limits: SHARE of the flaperon travel allowed at that dynamic pressure and never more than the roll command leaves over (travel and rate, from
outputs["aileron"]); less above Mach 1, where flaperons twist the wing nose up. Gusts under FADE ft/s get no response.

Monitor. One vane feeds this. It is compared with the voted angle of attack the control law uses. On a jump, a disagreement or a frozen vane that no gust
can explain, relief holds, fades out in FADE_OUT s and stays off until reset; .failed says why. The gust angle is clipped to the largest design gust.

Hard turns. At constant g the flaperons can take only a few percent off the bending (steady_turn), for drag, twist and travel a gust would need. TURN and
G_ONSET keep that option; both are off.
"""

from copy import deepcopy
from types import FunctionType
import numpy as np

G, DEG = 32.174049, 57.29578
X_VANE = 20.7  # ft, vane ahead of the centre of gravity: 6 ft behind the nose tip (assumed, the F-16's vanes are on the nose cone)
LEAD_FT = 20.0  # ft, vane ahead of the wing's centre of lift
VANE_LAG = 0.02  # s, vane and its filter (assumed). TP-1538's 0.1 s filter is for the stability loop; relief needs the faster signal
SENSOR_LAG = 0.02  # s, nz and q, TP-1538 Fig. 62(a) and 64(a)
NOTCH = dict(
    baseline=(10.5, 0.05, 0.4), larger=(8.0, 0.05, 0.4)
)  # Hz, damping top and bottom: keeps wing vibration out of the gust estimate. Centred on each wing's
# assumed bending frequency (margins.BEND_HZ), so it must be reset once that is measured. On the whole estimate, so that vane and own motion still cancel
WASHOUT = 2.0  # s
FADE = 4.0  # ft/s of gust that is ignored
SHARE, RATE_SHARE = 0.8, 1.0  # of the flaperon travel and rate; roll keeps the rest and takes priority over both
FLAP_MAX, FLAP_Q, FLAP_RATE = (
    21.5,
    600.0,
    80.0,
)  # deg, psf, deg/s: travel falls as 1/q above FLAP_Q, as in structures/loads.py
LAGS = 0.11  # s, vane, one frame and flaperon actuator; the part the preview LEAD_FT / V does not cover is made up by a lead term
# Schedule with Mach, the same for both aircraft, picked for the worst gust length and aircraft, not for one gust. Above Mach 1 the flaperons carry little lift and
# move at their rate limit, so full cancelling arrives late and adds to the rebound; and trimming their moment with the tail costs more than it saves.
SCHED = dict(
    mach=(0.6, 0.8, 0.95, 1.1),
    cancel=(
        0.8,
        0.5,
        0.5,
        0.45,
    ),  # share of the quasi-steady root bending the flaperons aim to cancel, checked with flap lift 20 % low and 80 % high
    trim=(0.25, 1.15, 1.15, 0.2),  # share of the flaperons' pitching moment the tail cancels
    tail_gust=(0.05, 0.2, 0.2, 0.2),
)  # deg of tail, trailing edge down, per deg of gust
TWIST_UP = dict(
    baseline=23000.0, larger=30000.0
)  # ft-lb: flaperons alone may not twist a wing nose up by more than its largest stage 5 nose-up case (23,400 and 30,800, net of wing weight)
UREF = ((0, 15000, 60000), (56.0, 44.0, 20.86))  # 14 CFR 25.341 reference gust, ft/s equivalent
JUMP_MARGIN, DIFF_MARGIN, FROZEN, STILL, VOTED_LAG, FADE_OUT = (
    1.0,
    1.0,
    1.0,
    0.05,
    0.1,
    0.2,
)  # deg, deg, deg, deg, s (TP-1538 Fig. 62(a)), s; assumed
TURN, TURN_G, TURN_LAG = 0.0, (6.0, 9.0), 0.15  # share of the travel used at 9 g, g range of the ramp, s
G_ONSET = 0.0  # g/s, 0 = no limit

# Per degree and per unit q, from structures/loads.py (derive() recomputes them). Columns: whole-aircraft normal force and nose-up moment per degree of angle
# (ft2, ft3), the same for both flaperons, bending on one wing per degree of angle and of flaperon (ft3), twist likewise, tail arm (ft), bending at zero angle (ft3).
# Moments are straight from the CFD: below Mach 1 its neutral point is 0.94 ft too far aft (NP_FIX adds that back).
COLUMNS = "Na Ma Nf Mf Ba Bf Ta Tf lt B0".split()
MACHS = (0.3, 0.6, 0.9, 1.4, 1.6)
NP_FIX = 0.94
TABLE = dict(
    baseline=[
        [18.481, -8.435, 3.211, -5.349, 27.705, 6.147, 5.636, -0.594, 14.456, 41.244],
        [19.479, -3.382, 3.372, -5.618, 30.453, 6.456, 6.947, -0.624, 14.456, 45.856],
        [23.594, 0.565, 4.1, -6.831, 40.348, 7.849, 8.836, -0.758, 14.456, 61.026],
        [22.166, -65.076, 1.443, -9.064, 32.877, 2.765, -1.106, -3.244, 15.918, 13.852],
        [19.529, -59.247, 1.271, -7.986, 27.935, 2.436, -1.469, -2.858, 15.918, 9.256],
    ],
    larger=[
        [22.462, -6.612, 4.209, -7.213, 41.737, 9.192, 9.01, -0.895, 14.456, 65.269],
        [23.831, -0.935, 4.42, -7.575, 45.915, 9.654, 10.752, -0.94, 14.456, 71.215],
        [29.427, 1.281, 5.374, -9.21, 61.641, 11.737, 13.007, -1.142, 14.456, 94.924],
        [26.582, -77.784, 1.886, -13.196, 48.804, 4.143, -1.746, -4.844, 15.918, 20.801],
        [23.076, -70.426, 1.661, -11.627, 41.124, 3.65, -2.262, -4.268, 15.918, 10.608],
    ],
)
# Tail per degree of flaperon that cancels its pitching moment, from Plant.linear (with the flaperons' downwash on the tail).
TRIM_MACH = (0.3, 0.6, 0.9, 1.0, 1.1, 1.2, 1.6)
TRIM = dict(
    baseline=(-0.079, -0.077, -0.095, -0.182, -0.24, -0.214, -0.226),
    larger=(-0.096, -0.111, -0.136, -0.265, -0.35, -0.31, -0.33),
)
# Twist on one wing per degree of flaperon and unit q, ft3, nose up for trailing edge up, from Plant.linear
TWIST_MACH = (0.9, 1.0, 1.1, 1.2, 1.4, 1.6)
TWIST = dict(baseline=(0.6, 2.3, 3.5, 3.1, 3.2, 2.8), larger=(0.9, 3.4, 5.2, 4.7, 4.7, 4.1))
WEIGHT = dict(baseline=20500.0, larger=21746.0)  # half fuel; only used to turn a g command into an expected angle


def derive(name, mach):
    """One TABLE row from the stage 4 pressures. Needs runs/, takes a few seconds."""
    from dataclasses import replace
    from structures import loads as L

    a, y, q = L.ANGLES[mach][1], 41.5 / 12, 300.0
    c0 = L.Case("", name, 1, mach, 0, q, 1, 0, 0, 0)
    c1 = replace(c0, alpha_deg=a)
    cf = replace(c1, flaperon_deg=5.0)
    b0, b1, bf = (np.array(L.shear_moment_torsion(c, y)).ravel() / q for c in (c0, c1, cf))
    _, X, n, _, _ = L.skin(name)
    F = L.flap_cp(cf)[:, None] / 5 * n
    N, M = (L.body(name, mach, a)[:2] - L.body(name, mach, 0)[:2]) / a
    return [
        N,
        M,
        2 * F[:, 2].sum(),
        2 * ((X[:, 2] - L.ZCG) * F[:, 0] - (X[:, 0] - L.XCG) * F[:, 2]).sum(),
        (b1 - b0)[1] / a,
        (bf - b1)[1] / 5,
        (b1 - b0)[2] / a,
        (bf - b1)[2] / 5,
        L.tail_arm(name, mach),
        b0[1],
    ]


def slopes(name, mach):
    return dict(zip(COLUMNS, (np.interp(mach, MACHS, c) for c in zip(*TABLE[name]))))


def flap_limit(q):
    return FLAP_MAX * min(1.0, FLAP_Q / max(q, 1.0))


def steady_turn(name, mach, q, nz=9.0, weight=None, flap=-1.0):
    """Root bending on one wing (air load, ft-lb) in a trimmed turn, and the change from flap degrees at the same g: bending, twist, angle, tail load, and
    the largest likely drag change (lb), taken as the flat-plate value: force normal to the wing times the change in its tilt, no leading-edge suction."""
    s = slopes(name, mach)
    W = weight or WEIGHT[name]
    Ma = s["Ma"] + (NP_FIX * s["Na"] if mach < 1 else 0)
    A = np.array([[s["Na"], 1], [Ma, -s["lt"]]])
    da, dt = np.linalg.solve(A, [-s["Nf"] * flap, -s["Mf"] * flap])
    a, t = np.linalg.solve(A, [nz * W / q, 0])
    B = q * (s["B0"] + s["Ba"] * a)
    return dict(
        bending=B,
        dbending=q * (s["Ba"] * da + s["Bf"] * flap),
        dtwist=q * (s["Ta"] * da + s["Tf"] * flap),
        dalpha=da,
        dtail_lb=q * dt,
        alpha=a,
        ddrag_max=q
        * ((s["Na"] * a + s["Na"] * da) * (a + da) - s["Na"] * a * a + s["Nf"] * flap * (a + da + flap))
        / DEG,
    )


def add_vane(o, gust):
    """Outputs plus alpha_vane, what the nose vane reads: the gust LEAD_FT ahead of the wing (autopilot/gust.py functions, by time and position), less q x / V."""
    V = max(o["V"], 1.0)
    wg = 0.0
    if gust:
        c = o.get("course", 0.0) / DEG
        ahead = dict(
            o,
            **(
                {"north": o["north"] + LEAD_FT * np.cos(c), "east": o.get("east", 0.0) + LEAD_FT * np.sin(c)}
                if "north" in o
                else {}
            ),
        )
        nose = gust
        if not isinstance(
            gust, FunctionType
        ):  # turbulence objects restart when time goes back, so the nose gets its own copy
            nose = gust.__dict__.get("_nose")
            if nose is None:
                nose = gust._nose = deepcopy(gust)
        wg = (
            nose(o["t"] + LEAD_FT / V, ahead)[2] - gust(o["t"], o)[2]
        )  # the wing last, so that a gust that remembers its entry point keeps the wing's
    return dict(o, alpha_vane=o["alpha"] + DEG * wg / V - o["q"] * X_VANE / V)


class Relief:
    """Gust relief. step() uses outputs["alpha_vane"] (deg, at the nose) if present, otherwise outputs["alpha"], which has no preview."""

    def __init__(self, aircraft, **settings):
        self.name = aircraft if isinstance(aircraft, str) else aircraft.name
        self.s = (
            dict(
                share=SHARE,
                rate_share=RATE_SHARE,
                washout=WASHOUT,
                fade=FADE,
                onset=G_ONSET,
                turn=TURN,
                lags=LAGS,
                x_vane=X_VANE,
                vane_lag=VANE_LAG,
                sensor_lag=SENSOR_LAG,
                notch=NOTCH[self.name],
                monitor=True,
            )
            | settings
        )
        self.tab = {c: np.array(v) for c, v in zip(COLUMNS, zip(*TABLE[self.name]))}
        self.reset()

    def reset(self, outputs=None):
        o = outputs or {}
        self.a = self.w = self._vane(o) if o else 0.0
        self.nz = o.get("nz", 1.0)
        self.q = o.get("q", 0.0)
        self.m = self.up = self.flap = self.gust = self.prev = 0.0
        self.ail = o.get("aileron", 0.0)
        self.nzc = None
        self.failed = None
        self.fade = 1.0
        self.raw = None
        self.diff = self.age = self.quiet = self.ref = 0.0
        self.last = dict(flap=0.0, tail=0.0)
        self.still = None
        self.p, self.r, self.b = (o.get(k, 0.0) for k in ("p", "r", "beta"))
        self.n1 = self.n2 = 0.0

    @staticmethod
    def _vane(o):
        """Vane reading. Without one: the angle at the wing less the pitch-rate part a vane would show, so that step() can treat both alike; no preview then."""
        return o["alpha_vane"] if "alpha_vane" in o else o["alpha"] - o["q"] * X_VANE / max(o["V"], 100.0)

    def gains(self, mach):
        """Flaperon per degree of gust, tail per degree of flaperon, tail per degree of gust."""
        g = {
            k: self.s[k] if k in self.s else float(np.interp(mach, SCHED["mach"], v))
            for k, v in SCHED.items()
            if k != "mach"
        }
        b = [np.interp(mach, MACHS, self.tab[k]) for k in ("Ba", "Bf")]
        return (
            -g["cancel"] * b[0] / b[1],
            g["trim"] * float(np.interp(mach, TRIM_MACH, TRIM[self.name])),
            g["tail_gust"],
        )

    def lead(self, V):
        hz, z1, z2 = self.s["notch"]
        return max(
            self.s["lags"] + (z2 - z1) / (np.pi * hz) - LEAD_FT / V, 0.0
        )  # the notch's own delay is made up as well

    def check(self, o, vane, largest, dt):
        """Reason to distrust the vane, or None. largest: design gust angle, deg. A 30 ft gust has 0.66 of the peak of a 350 ft one."""
        V = max(o["V"], 100.0)
        u = 0.664 * largest
        voted = o["alpha"]
        e = 1 - np.exp(-dt / VOTED_LAG)
        self.diff += e * (vane + o["q"] * X_VANE / V - voted - self.diff)  # both sides through the voted signal's lag
        old, self.raw = self.raw, vane
        self.age += dt
        if old is None or abs(vane - self.ref) > STILL:
            self.ref, self.quiet = vane, 0.0
        self.quiet += dt
        if self.quiet <= LEAD_FT / V + 0.05:
            self.still = voted  # the vane may rest while a gust that has left the nose crosses the wing
        if self.age <= 0.1:
            return None  # settling after reset
        if abs(vane - old) > u * min(np.pi / 2 * V * dt / 30, 1.0) + JUMP_MARGIN:
            return "jump"
        if abs(self.diff) > u * np.sin(np.pi / 3) + DIFF_MARGIN:
            return "disagrees"  # largest change of a 30 ft gust over the 20 ft to the wing
        return "frozen" if abs(voted - self.still) > FROZEN else None

    def step(self, o, nz_command, dt):
        s = self.s
        V = max(o["V"], 100.0)
        mach, qbar = o["mach"], o["qbar"]
        e = lambda tau: 1 - np.exp(-dt / tau) if tau > 0 else 1.0
        nzc = self.shape(nz_command, dt)
        vane = self._vane(o)
        largest = (
            float(np.interp(o.get("alt", 0.0), *UREF)) * np.sqrt(0.0023769 * V * V / (2 * max(qbar, 1.0))) / V * DEG
        )
        if s["monitor"] and self.failed is None:
            self.failed = self.check(o, vane, largest, dt)
        if self.failed:  # hold, then fade, and stay off
            self.fade = max(self.fade - dt / FADE_OUT, 0.0)
            self.flap = self.fade * self.last["flap"]
            return dict(flap=self.flap, tail=self.fade * self.last["tail"], nz_cmd=nzc)
        # sensors
        self.a += e(s["vane_lag"]) * (vane - self.a)
        self.nz += e(s["sensor_lag"]) * (o["nz"] - self.nz)
        self.q += e(s["sensor_lag"]) * (o["q"] - self.q)
        for k in ("p", "r"):
            setattr(self, k, getattr(self, k) + e(s["sensor_lag"]) * (o.get(k, 0.0) - getattr(self, k)))
        self.b += e(s["sensor_lag"]) * (o.get("beta", 0.0) - self.b)  # sideslip vane, assumed as fast as the others
        # gust = washout(vane + q x/V) - lag(motion)
        kf, kt, tg = self.gains(mach)
        th, ph, al = o.get("theta", 0.0) / DEG, o.get("phi", 0.0) / DEG, self.a / DEG
        rate = (
            self.q
            + DEG * G / V * ((np.cos(th) * np.cos(ph) - self.nz) * np.cos(al) + np.sin(al) * np.sin(th))
            - np.tan(self.b / DEG) * (self.p * np.cos(al) + self.r * np.sin(al))
        )
        v = self.a + self.q * s["x_vane"] / V
        k = e(s["washout"])
        self.w += k * (v - self.w)
        self.m += k * (rate * s["washout"] - self.m)
        g = float(np.clip(v - self.w - self.m, -largest, largest))
        self.gust = g
        hz, z1, z2 = s["notch"]
        wn = 2 * np.pi * hz
        self.n2 += dt * (g - wn**2 * self.n1 - 2 * z2 * wn * self.n2)
        self.n1 += dt * self.n2
        g -= 2 * (z2 - z1) * wn * self.n2
        lead = g + self.lead(V) * (g - self.prev) / dt
        self.prev = g
        lead = float(np.clip(lead, -1.5 * largest, 1.5 * largest))
        g = np.sign(lead) * max(abs(lead) - s["fade"] / V * DEG, 0.0)
        # allocation: roll first
        full = flap_limit(qbar)
        ail = o.get("aileron", 0.0)
        room = max(min(s["share"] * full, full - abs(ail)), 0.0)
        step = max(s["rate_share"] * FLAP_RATE * dt - abs(ail - self.ail), 0.0)
        self.ail = ail
        self.up += e(TURN_LAG) * (s["turn"] * full * np.interp(nzc, TURN_G, (0, 1)) - self.up)
        up = min(room, TWIST_UP[self.name] / (qbar * float(np.interp(mach, TWIST_MACH, TWIST[self.name]))))
        want = float(np.clip(kf * g - self.up, -up, room))
        self.flap += float(np.clip(want - self.flap, -step, step))
        self.last = dict(flap=self.flap, tail=float(kt * self.flap + tg * g))
        return dict(self.last, nz_cmd=nzc)

    def shape(self, nz, dt):
        """g command with a limited onset rate; letting go of the g is not limited."""
        r = self.s["onset"]
        if not r:
            return nz
        if self.nzc is None:
            self.nzc = self.nz
        up = nz > self.nzc if nz >= 1 else False
        down = nz < self.nzc if nz < 1 else False
        self.nzc = min(nz, self.nzc + r * dt) if up else max(nz, self.nzc - r * dt) if down and self.nzc < 1 else nz
        return self.nzc

    def linear(self, alt, mach):
        """Small-signal feedback from (alpha, nz, q), deg, g, deg/s, to (flap, tail), deg, without the fade-out: A, B, C, D, continuous time.
        The aircraft's own angle at the vane is alpha - q x_vane / V."""
        from f16sim.atmosphere import atmosphere

        s = self.s
        V = mach * atmosphere(alt)[1]
        kf, kt, tg = self.gains(mach)
        T, a, b, x = s["washout"], s["vane_lag"], s["sensor_lag"], s["x_vane"] / V
        ld = self.lead(V)
        # states: vane a, nz, q, washout w, motion m, notch n1 n2 (on v - w - m)
        hz, z1, z2 = s["notch"]
        wn = 2 * np.pi * hz
        I = np.eye(7)
        g = I[0] + x * I[2] - I[3] - I[4]
        A = np.array(
            [
                -I[0] / a,
                -I[1] / b,
                -I[2] / b,
                (I[0] + x * I[2] - I[3]) / T,
                I[2] - DEG * G / V * I[1] - I[4] / T,
                I[6],
                g - wn**2 * I[5] - 2 * z2 * wn * I[6],
            ]
        )
        B = np.zeros((7, 3))
        B[0] = 1 / a, 0, -x / a
        B[1, 1] = B[2, 2] = 1 / b
        c = g - 2 * (z2 - z1) * wn * I[6]
        K = np.array([[kf], [kt * kf + tg]])
        return dict(
            A=A,
            B=B,
            C=K @ (c + ld * c @ A)[None],
            D=K @ (ld * c @ B)[None],
            inputs=("alpha", "nz", "q"),
            outputs=("flap", "tail"),
        )
