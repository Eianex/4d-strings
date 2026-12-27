# ruff: noqa: E501
r"""Extra Q pair, neutrinos and late F equations at zeros of B33DCE8B5871 with ALL class-0 fields on (task m16): the tools of M15 (m15_physics_sizes.one, m15_physics_light.neutrinos), only the largest product of each coupling, coefficients 1/2 to 2 with drawn phases.  ORDERS OF MAGNITUDE.
Run: python FILE LABELS.pkl OUT.json DRAWS X_GUT POINT.json ...
"""

import json
import sys

import numpy as np
from m15_physics_light import neutral, neutrinos
from m15_physics_sizes import Point, one


def main(labels, out, draws, x, *points):
    res = []
    for f in points:
        q = json.load(open(f))
        n = len(q["on"])
        p = Point(labels, q["on"], q["y"][:n])
        cl = neutral(p)
        late = sorted((v[1] - 1, p.m.c.name[j], float(f"{np.exp(v[0]):.1e}")) for j in cl[2] if (v := p.size([j])))
        o = {"point": {k: q[k] for k in q if k not in ("y", "on")}, "largest vev": float(np.exp(max(q["y"][:n]))), "F equations whose first term comes after the degree of the zero": [z for z in late if z[0] >= q["degree"]], "neutral fields of class 0, theta, t": [len(cl[k]) for k in (0, 1, 2)]}
        o["extra Q pair"] = [one(p, s, float(x)) for s in range(int(draws))]
        o["neutrinos"] = neutrinos(p, cl[1], int(draws), 5.27e17 * np.sqrt(4 * np.pi / float(x)))
        print({k: v for k, v in o.items() if k != "neutrinos"}, flush=True)
        res.append(o)
        json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
