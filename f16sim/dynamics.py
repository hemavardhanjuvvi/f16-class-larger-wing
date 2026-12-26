"""Rigid-body equations of motion on (a) a flat Earth and (b) the rotating WGS-84 ellipsoid with J2 gravity."""

import math
import numpy as np
from .atmosphere import atmosphere

G0 = 32.174049
FT = 0.3048
WGS_A, WGS_F, WGS_W, WGS_GM, WGS_J2 = (
    6378137.0 / FT,
    1 / 298.257223563,
    7.292115e-5,
    3.986004418e14 / FT**3,
    1.08262982e-3,
)
WGS_E2 = WGS_F * (2 - WGS_F)
OMEGA = np.array([0.0, 0.0, WGS_W])


def cross(a, b):
    return np.array([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]])


def euler_to_dcm(phi, theta, psi):
    """Rotation matrix taking NED vectors to body axes."""
    cf, sf, ct, st, cp, sp = (
        math.cos(phi),
        math.sin(phi),
        math.cos(theta),
        math.sin(theta),
        math.cos(psi),
        math.sin(psi),
    )
    return np.array(
        [
            [ct * cp, ct * sp, -st],
            [sf * st * cp - cf * sp, sf * st * sp + cf * cp, sf * ct],
            [cf * st * cp + sf * sp, cf * st * sp - sf * cp, cf * ct],
        ]
    )


def dcm_to_euler(C):
    return math.atan2(C[1, 2], C[2, 2]), -math.asin(max(-1.0, min(1.0, C[0, 2]))), math.atan2(C[0, 1], C[0, 0])


def quat_to_dcm(q):
    """Quaternion (scalar first) to rotation matrix, reference to body."""
    a, b, c, d = q / math.sqrt(float(q @ q))
    return np.array(
        [
            [a * a + b * b - c * c - d * d, 2 * (b * c + a * d), 2 * (b * d - a * c)],
            [2 * (b * c - a * d), a * a - b * b + c * c - d * d, 2 * (c * d + a * b)],
            [2 * (b * d + a * c), 2 * (c * d - a * b), a * a - b * b - c * c + d * d],
        ]
    )


def dcm_to_quat(C):
    K = (
        np.array(
            [
                [C[0, 0] - C[1, 1] - C[2, 2], 0, 0, 0],
                [C[1, 0] + C[0, 1], C[1, 1] - C[0, 0] - C[2, 2], 0, 0],
                [C[2, 0] + C[0, 2], C[2, 1] + C[1, 2], C[2, 2] - C[0, 0] - C[1, 1], 0],
                [C[1, 2] - C[2, 1], C[2, 0] - C[0, 2], C[0, 1] - C[1, 0], C[0, 0] + C[1, 1] + C[2, 2]],
            ]
        )
        / 3
    )
    v = np.linalg.eigh(K)[1][:, -1]
    q = np.array([v[3], v[0], v[1], v[2]])
    return q if q[0] >= 0 else -q


def quat_rate(q, w):
    a, b, c, d = q
    p, qq, r = w
    return 0.5 * np.array(
        [-b * p - c * qq - d * r, a * p + c * r - d * qq, a * qq - b * r + d * p, a * r + b * qq - c * p]
    )


def angular_accel(mass, M, w):
    h = mass.inertia @ w + np.array([mass.heng, 0.0, 0.0])
    return np.linalg.solve(mass.inertia, M - cross(w, h))


class FlatEarth:
    """State: north, east, altitude (ft), u v w (ft/s), quaternion NED->body, p q r (rad/s)."""

    def __init__(self, vehicle, g=G0):
        self.v, self.g = vehicle, g

    def derivative(self, x, c, wind_ned=None):
        C = quat_to_dcm(x[6:10])
        vb, w = x[3:6], x[10:13]
        air = vb if wind_ned is None else vb - C @ wind_ned
        F, M, T = self.v.loads(x[2], atmosphere(x[2]), air, w, c)
        F = F + np.array([T, 0.0, 0.0])
        vn = C.T @ vb
        acc = F / self.v.mass.mass + C[:, 2] * self.g - cross(w, vb)
        return np.concatenate(([vn[0], vn[1], -vn[2]], acc, quat_rate(x[6:10], w), angular_accel(self.v.mass, M, w)))

    @staticmethod
    def state(alt, V, alpha, beta=0.0, phi=0.0, theta=0.0, psi=0.0, w=(0, 0, 0)):
        """Angles in radians."""
        vb = V * np.array([math.cos(alpha) * math.cos(beta), math.sin(beta), math.sin(alpha) * math.cos(beta)])
        return np.concatenate(([0, 0, alt], vb, dcm_to_quat(euler_to_dcm(phi, theta, psi)), w)).astype(float)


def geodetic_to_ecef(lat, lon, h):
    n = WGS_A / math.sqrt(1 - WGS_E2 * math.sin(lat) ** 2)
    return np.array(
        [
            (n + h) * math.cos(lat) * math.cos(lon),
            (n + h) * math.cos(lat) * math.sin(lon),
            (n * (1 - WGS_E2) + h) * math.sin(lat),
        ]
    )


def ecef_to_geodetic(r):
    p, lon = math.hypot(r[0], r[1]), math.atan2(r[1], r[0])
    lat = math.atan2(r[2], p * (1 - WGS_E2))
    for _ in range(6):
        n = WGS_A / math.sqrt(1 - WGS_E2 * math.sin(lat) ** 2)
        lat = math.atan2(r[2] + WGS_E2 * n * math.sin(lat), p)
    n = WGS_A / math.sqrt(1 - WGS_E2 * math.sin(lat) ** 2)
    h = p / math.cos(lat) - n if abs(lat) < 1.4 else r[2] / math.sin(lat) - n * (1 - WGS_E2)
    return lat, lon, h


def ned_dcm(lat, lon):
    """ECEF to local geodetic north-east-down."""
    sl, cl, so, co = math.sin(lat), math.cos(lat), math.sin(lon), math.cos(lon)
    return np.array([[-sl * co, -sl * so, cl], [-so, co, 0.0], [-cl * co, -cl * so, -sl]])


def gravitation(r):
    R = math.sqrt(float(r @ r))
    k, z2 = 1.5 * WGS_J2 * (WGS_A / R) ** 2, 5 * (r[2] / R) ** 2
    return -WGS_GM / R**3 * np.array([r[0] * (1 + k * (1 - z2)), r[1] * (1 + k * (1 - z2)), r[2] * (1 + k * (3 - z2))])


class RotatingEarth:
    """Earth-fixed axes. State: position ECEF (ft), velocity relative to Earth ECEF (ft/s), quaternion ECEF->body,
    body rates relative to inertial space (rad/s). Still air rotates with the Earth."""

    def __init__(self, vehicle):
        self.v = vehicle

    def derivative(self, x, c):
        r, v, q, w = x[:3], x[3:6], x[6:10], x[10:13]
        C = quat_to_dcm(q)
        w_rel = w - C @ OMEGA
        alt = ecef_to_geodetic(r)[2]
        F, M, T = self.v.loads(alt, atmosphere(alt), C @ v, w_rel, c)
        F = F + np.array([T, 0.0, 0.0])
        acc = C.T @ F / self.v.mass.mass + gravitation(r) - 2 * cross(OMEGA, v) - cross(OMEGA, cross(OMEGA, r))
        return np.concatenate((v, acc, quat_rate(q, w_rel), angular_accel(self.v.mass, M, w)))

    @staticmethod
    def transport_rate(lat, h, vn, ve):
        """Rotation of local NED relative to Earth, in NED axes, rad/s."""
        s2 = 1 - WGS_E2 * math.sin(lat) ** 2
        rm, rn = WGS_A * (1 - WGS_E2) / s2**1.5, WGS_A / math.sqrt(s2)
        return np.array([ve / (rn + h), -vn / (rm + h), -ve * math.tan(lat) / (rn + h)])

    def state(self, lat, lon, h, v_ned, phi, theta, psi):
        """Attitude held constant relative to the local horizon (angles in radians)."""
        N = ned_dcm(lat, lon)
        Cbn = euler_to_dcm(phi, theta, psi)
        w = Cbn @ (N @ OMEGA + self.transport_rate(lat, h, v_ned[0], v_ned[1]))
        return np.concatenate((geodetic_to_ecef(lat, lon, h), N.T @ np.asarray(v_ned, float), dcm_to_quat(Cbn @ N), w))

    @staticmethod
    def outputs(x):
        lat, lon, h = ecef_to_geodetic(x[:3])
        N = ned_dcm(lat, lon)
        phi, theta, psi = dcm_to_euler(quat_to_dcm(x[6:10]) @ N.T)
        return dict(
            lat=math.degrees(lat),
            lon=math.degrees(lon),
            alt=h,
            v_ned=N @ x[3:6],
            roll=math.degrees(phi),
            pitch=math.degrees(theta),
            yaw=math.degrees(psi),
            rates=np.degrees(x[10:13]),
        )


def simulate(model, x0, controls, t_end, dt=0.01, every=1):
    """Fixed-step RK4. `controls` is a Controls object or a function of (t, x). Returns times and states."""
    f = controls if callable(controls) else (lambda t, x: controls)
    x, ts, xs = np.array(x0, float), [0.0], [np.array(x0, float)]
    for i in range(int(round(t_end / dt))):
        t = i * dt
        k1 = model.derivative(x, f(t, x))
        x2 = x + dt / 2 * k1
        k2 = model.derivative(x2, f(t + dt / 2, x2))
        x3 = x + dt / 2 * k2
        k3 = model.derivative(x3, f(t + dt / 2, x3))
        x4 = x + dt * k3
        k4 = model.derivative(x4, f(t + dt, x4))
        x = x + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        x[6:10] /= math.sqrt(float(x[6:10] @ x[6:10]))
        if (i + 1) % every == 0:
            ts.append((i + 1) * dt)
            xs.append(x.copy())
    return np.array(ts), np.array(xs)
