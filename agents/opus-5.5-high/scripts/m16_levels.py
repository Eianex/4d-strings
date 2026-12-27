# ruff: noqa: E501
r"""What stands in the way of the forces: the masses as functions of the vevs with D = 0 only, F left out, against the same with F = 0 (task m16).  Reads the settings of m16_joint.py.
Run: M13_SIZES=KEY python FILE LABELS.pkl HIDDEN.jsonl ORBIT DEGREE SEED STARTS OUT.json BOUND FLOOR VEVS_IN_MASSES
"""

import json
import os
import sys

import numpy as np
from generic_count_lib import Model
from generic_count_sets import Count
from m16_fit import Fit
from m16_joint import Joint
from m16_scan import orbits


def main(labels, hidden, orbit, degree, seed, starts, out, bound, floor, nm):
    key = os.environ["M13_SIZES"]
    ct = Count(Model(labels))
    x = orbits(ct, hidden, key)[int(orbit)]
    q = {"key": key, "orbit": int(orbit), "on": [ct.m.c.name[j] for j in x["zero"]], "degree": int(degree), "seed": int(seed)}
    f, res = Fit(labels, q, int(nm), 2, float(bound), 1e6), []
    n, m = f.n, 2 * f.p.ne
    whole = f.p.every
    f.p.every = lambda y: tuple(np.asarray(v)[m:] for v in whole(y))          # D only
    jo = Joint(f, float(bound), float(floor), 1e6)
    for s in range(int(starts)):
        rng = np.random.default_rng(1000 * int(seed) + s)
        y = np.r_[np.log(rng.uniform(0.1, 0.9, n) * float(bound)), rng.uniform(-np.pi, np.pi, n), 6.0, np.log(1e4)]
        f.a.late(y[:n] + 1j * y[n : 2 * n])
        c, y = jo.solve(y, 300)
        v = jo.physics(y)[0]
        a = whole(y[:-2])[0]
        ms = f.a.values(y[:n] + 1j * y[n : 2 * n])
        res.append({"start": s, "cost": c, "forces": float(np.abs(v[:3]).max() * jo.force), "floor missed by": v[3:].tolist(), "x": float(y[-2]), "m_S": float(np.exp(y[-1])), "largest relative F": float(np.hypot(a[: m // 2], a[m // 2 : m]).max()), "equations with F above 0.1": int((np.hypot(a[: m // 2], a[m // 2 : m]) > 0.1).sum()), "masses": {k: [float(f"{z:.1e}") for z in w] for k, w in ms.items()}})
        print(res[-1], flush=True)
    json.dump(q | {"points": res}, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
