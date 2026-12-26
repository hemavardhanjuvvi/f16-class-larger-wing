"""Clamped multilinear table lookup (no extrapolation beyond the measured data)."""

from bisect import bisect_right
import numpy as np


class Table:
    def __init__(self, axes, data):
        self.axes = [[float(v) for v in a] for a in axes]
        self.data = np.asarray(data, float).reshape([len(a) for a in self.axes])
        assert all(np.all(np.diff(a) > 0) for a in self.axes), "breakpoints must increase"
        self._flat = self.data.ravel().tolist()
        self._stride = [int(np.prod(self.data.shape[i + 1 :])) for i in range(self.data.ndim)]

    def __call__(self, *x):
        corners = [(0, 1.0)]
        for v, a, s in zip(x, self.axes, self._stride):
            i = min(max(bisect_right(a, v) - 1, 0), len(a) - 2)
            f = min(max((v - a[i]) / (a[i + 1] - a[i]), 0.0), 1.0)
            if f == 0.0:
                corners = [(o + i * s, w) for o, w in corners]
            elif f == 1.0:
                corners = [(o + (i + 1) * s, w) for o, w in corners]
            else:
                corners = [c for o, w in corners for c in ((o + i * s, w * (1 - f)), (o + (i + 1) * s, w * f))]
        flat = self._flat
        return sum(flat[o] * w for o, w in corners)
