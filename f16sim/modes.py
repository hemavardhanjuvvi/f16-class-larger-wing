"""Open-loop modes of the baseline. Run: python -m f16sim.modes"""

import math
import numpy as np
from .models import baseline_vehicle, nasa_checkcase_vehicle
from .trim import linearise, trim_flat


def modes(A):
    """Split into longitudinal and lateral sets; returns eigenvalues of each (rad/s)."""
    return np.linalg.eigvals(A[:4, :4]), np.linalg.eigvals(A[4:, 4:])


def describe(ev):
    out = []
    for e in sorted(ev, key=lambda z: (round(z.real, 9), z.imag)):
        if e.imag > 1e-9:
            out.append(f"oscillation period {2 * math.pi / e.imag:.1f} s, damping {-e.real / abs(e):.2f}")
        elif abs(e.imag) <= 1e-9:
            out.append(
                f"{'grows' if e.real > 0 else 'decays'}, time to {'double' if e.real > 0 else 'halve'} {math.log(2) / abs(e.real):.2f} s"
            )
    return out


if __name__ == "__main__":
    for name, v, alt, V in [
        ("baseline cg 0.35", baseline_vehicle(0.35), 10000, 502),
        ("baseline cg 0.30", baseline_vehicle(0.30), 10000, 502),
        ("baseline cg 0.38", baseline_vehicle(0.38), 10000, 502),
        ("baseline cg 0.35 slow", baseline_vehicle(0.35), 10000, 300),
        ("NESC cg 0.35", nasa_checkcase_vehicle(), 0, 502),
    ]:
        if name.startswith("NESC"):
            v.mass.xcg = 0.35
        t = trim_flat(v, alt, V)
        A, B = linearise(v, t, alt)
        lon, lat = modes(A)
        cross = max(abs(A[:4, 4:]).max(), abs(A[4:, :4]).max())
        print(
            f"{name} V{V} h{alt}: alpha {t.alpha:.3f} tail {t.controls.tail:.3f} throttle {t.controls.throttle:.2f} residual {t.residual:.0e} coupling {cross:.3f}\n   long: {describe(lon)}\n   lat: {describe(lat)}"
        )
        print(
            "   Zalpha.. Malpha %.3f Mq %.3f Mtail %.4f Lp %.3f Lbeta %.2f Nbeta %.2f Laileron %.4f Nrudder %.4f"
            % (A[3, 1], A[3, 3], B[3, 1], A[6, 6], A[6, 4], A[7, 4], B[6, 2], B[7, 3])
        )
