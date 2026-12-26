"""Does the CAD follow the data? Run: python -m cad.trial_change      (SolidWorks must be closed)

Builds the rudder and the right flaperon from a changed copy of the data (rudder hinge at 68% chord, flaperon hinge at 75%) in a temporary folder, and compares
their size with a calculation. The real parts and data are not touched. Writes data/stage7_trial_change.json.
"""

import json
import tempfile
from pathlib import Path
from . import variant

_spec = variant.spec


def changed():
    y = _spec()
    y["full_cad"]["rudder"]["hinge"] = 0.68
    y["full_cad"]["wing"]["flap_hinge"] = 0.75
    return y


def main():
    variant.spec = changed
    from . import dimensions as d, full as A  # before the modules that read the data

    real = json.loads((d.ROOT / "data/stage7_parts.json").read_text(encoding="utf8"))
    A.OUT = Path(tempfile.mkdtemp())
    A.DATA = A.OUT / "parts.json"
    A.main(["rudder", "flaperon_right"])
    new = json.loads(A.DATA.read_text(encoding="utf8"))
    out = {}
    front = {
        "rudder": lambda h: min(A.fin_at(y)[0] + h * (A.fin_at(y)[1] - A.fin_at(y)[0]) for y in A.F["rudder"]["y"]),
        "flaperon_right": lambda h: float(A.L.at(h, 0, A.W["flap_bl_in"])[0]),
    }
    for n, (h0, h1) in {"rudder": (0.72, 0.68), "flaperon_right": (0.79, 0.75)}.items():
        out[n] = dict(
            moved_in=new[n]["box"][2] - real[n]["box"][2],
            hinge_moved_in=front[n](h1) - front[n](h0),
            weight_before=real[n]["weight_lb"],
            weight_after=new[n]["weight_lb"],
            problems=new[n]["problems"],
        )
    (d.ROOT / "data/stage7_trial_change.json").write_text(json.dumps(out, indent=1), encoding="utf8")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
