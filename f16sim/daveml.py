"""Minimal reader for the DAVE-ML (AIAA S-119) subset used by NASA's published F-16 check-case model.

NASA's files are read at run time from refs/; none of their data is copied into this package.
"""

import re
import xml.etree.ElementTree as ET
from .tables import Table

_BIN = {
    "plus": "+",
    "times": "*",
    "divide": "/",
    "minus": "-",
    "power": "**",
    "lt": "<",
    "gt": ">",
    "leq": "<=",
    "geq": ">=",
}


def _tag(e):
    return e.tag.split("}")[-1]


def _expr(e):
    """Translate one whitelisted MathML element to a Python expression."""
    t, kids = _tag(e), list(e)
    if t == "cn":
        return repr(float(e.text))
    if t == "ci":
        name = e.text.strip()
        if not re.fullmatch(r"\w+", name):
            raise ValueError(name)
        return f"v[{name!r}]"
    if t == "math":
        return _expr(kids[0])
    if t == "piecewise":
        out = _expr(next(k for k in kids if _tag(k) == "otherwise")[0])
        for k in reversed([k for k in kids if _tag(k) == "piece"]):
            out = f"(({_expr(k[0])}) if ({_expr(k[1])}) else ({out}))"
        return out
    if t == "apply":
        op, args = _tag(kids[0]), [_expr(k) for k in kids[1:]]
        if op == "piecewise":
            return _expr(kids[0])
        if op == "abs":
            return f"abs({args[0]})"
        if op == "minus" and len(args) == 1:
            return f"(-{args[0]})"
        return "(" + _BIN[op].join(args) + ")"
    raise ValueError(f"unsupported MathML element {t}")


class DaveModel:
    def __init__(self, path):
        root = ET.parse(path).getroot()
        for e in root.iter():
            e.tag = _tag(e)
        self.root = root
        self.names = {v.get("varID"): v.get("name") for v in root.iter("variableDef")}
        self.defaults = {
            v.get("varID"): float(v.get("initialValue")) for v in root.iter("variableDef") if v.get("initialValue")
        }
        num = lambda v, k, d: float(v.get(k)) if v.get(k) else d
        inf = float("inf")
        self.limits = {
            v.get("varID"): (num(v, "minValue", -inf), num(v, "maxValue", inf))
            for v in root.iter("variableDef")
            if v.find("calculation") is not None and (v.get("minValue") or v.get("maxValue"))
        }
        bps = {b.get("bpID"): self._numbers(b.find("bpVals")) for b in root.iter("breakpointDef")}
        shared = {g.get("gtID"): g for g in root.iter("griddedTableDef")}
        steps = {}
        for f in root.iter("function"):
            d = f.find("functionDefn")
            g = d.find("griddedTableDef")
            if g is None:
                g = shared[d.find("griddedTableRef").get("gtID")]
            table = Table([bps[r.get("bpID")] for r in g.find("breakpointRefs")], self._numbers(g.find("dataTable")))
            ins = [r.get("varID") for r in f.findall("independentVarRef")]
            steps[f.find("dependentVarRef").get("varID")] = (ins, table, None)
        for v in root.iter("variableDef"):
            c = v.find("calculation")
            if c is not None:
                src = _expr(c.find("math"))
                steps[v.get("varID")] = (
                    re.findall(r"v\['(\w+)'\]", src),
                    None,
                    eval(f"lambda v: {src}", {"__builtins__": {}, "abs": abs}),
                )
        self.order, done = [], set(self.names) - set(steps)
        while steps:
            ready = [k for k, (i, _, _) in steps.items() if set(i) <= done]
            if not ready:
                raise ValueError(f"circular definitions: {sorted(steps)}")
            for k in ready:
                self.order.append((k, *steps.pop(k)))
                done.add(k)

    @staticmethod
    def _numbers(e):
        return [float(x) for x in re.split(r"[,\s]+", "".join(e.itertext()).strip()) if x]

    def evaluate(self, **inputs):
        """Inputs and result are keyed by varID."""
        v = {**self.defaults, **inputs}
        for k, ins, table, fn in self.order:
            x = fn(v) if fn else table(*[v[i] for i in ins])
            if k in self.limits:
                x = min(max(x, self.limits[k][0]), self.limits[k][1])
            v[k] = x
        return v

    def check_shots(self):
        """Yield (shot name, output name, computed, expected, tolerance) for NASA's embedded check points."""
        ids = {n: i for i, n in self.names.items()}
        for s in self.root.iter("staticShot"):
            sig = lambda block: [
                (x.findtext("signalName"), float(x.findtext("signalValue")), float(x.findtext("tol") or 0))
                for x in s.find(block)
            ]
            out = self.evaluate(**{ids[n]: val for n, val, _ in sig("checkInputs")})
            for n, val, tol in sig("checkOutputs"):
                yield s.get("name"), n, out[ids[n]], val, tol
