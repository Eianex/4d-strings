# ruff: noqa: E501
r"""M25 = A5^4 D4 c 45: the string of the list of asym_planes_scan.py, stored with its turn x so that nobody has to repeat the scan  (task m25-paper)

Run: python m25_paper_model.py   (writes data/m25_paper_model.json; needs cypari2)
"""
import json
import pathlib

import numpy as np
from asym_planes2_flat import MIRROR
from asym_planes2_strings import String
from asym_planes_flat import flat

DATA = pathlib.Path(__file__).parents[1] / "data"
FILE = DATA / "m25_paper_model.json"


def make(want=45, case="A5^4D4 c"):
    from asym_planes_lattice import choices, states
    from asym_planes_scan import print_of
    name, i2, xs = choices(case)
    seen = set()
    for x in xs:
        key = print_of(name, states(name, i2, x))
        if key not in seen:
            if len(seen) == want:
                return [np.round(v, 9).tolist() for v in x]
            seen.add(key)
    raise ValueError(case)


def load(n=0):
    """The string with its hypercharge number n (0 or 1) and the stored parities of order 2."""
    m = json.loads(FILE.read_text())
    s = String(m["case"], m["x"], m["hypercharges"][n]["w"])
    return s, [np.array(d) for d in m["hypercharges"][n]["parities"]]


def split(s, chi):
    """Neutral fields that may have a vev (parity even, inside the D = 0 cone), and the doublets of the Higgs class."""
    X = s.st["N"]
    ok = {id(x) for x in s.N if x[0] @ chi % 2 == 0}
    live = [i for i, x in enumerate(X) if id(x) in ok]
    live = [live[i] for i in flat(np.array([X[i][1] for i in live]), s.A)[1]]
    return live, [x for x in s.st["L or H_d"] if (x[0] @ chi - 1) % 2 == 0], [x for x in s.st["H_u"] if (x[0] @ chi + 1) % 2 == 0]


if __name__ == "__main__":
    z = json.loads((DATA / "asym_planes2.json").read_text())["parities of c 45"]
    out = {"label": "M25", "case": "A5^4D4 c", "kind": 45, "x": make(), "hypercharges": [{"kY": p["kY"], "w": p["w"], "parities": p["deltas without massless pair"]} for p in z]}
    FILE.write_text(json.dumps(out) + "\n")
    assert MIRROR
