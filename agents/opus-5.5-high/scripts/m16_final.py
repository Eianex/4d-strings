# ruff: noqa: E501
r"""One chosen point of m16_joint.py or m16_whole.py, checked: V in 70 digits with every hidden generator, free directions, series, the same zero with one more degree in W, and the account of forces against proton (task m16).
Run: M13_SIZES=KEY python FILE LABELS.pkl OUT.json MORE POINTS.json@START ...      appends to OUT
"""

import json
import os
import sys
import time

import m13_zero
import mpmath as mp
import numpy as np
from controlled_sets_zero import series
from m16_window import lacks


def main(labels, out, more, *points):
    res = json.load(open(out)) if os.path.exists(out) else []
    for a in points:
        file, start = a.split("@")
        q, t0 = json.load(open(file)), time.time()
        o = next(o for o in q["points"] if o["start"] == int(start))
        p = m13_zero.Zero(labels, q["on"], q["degree"], q["seed"], use=False)
        V, y = p.sharp(np.array(o["y"]))
        n = p.t.n
        flat = p.flat(y)
        r = {"key": q["key"], "orbit": q["orbit"], "degree of W": q["degree"], "seed": q["seed"], "start": o["start"], "vevs": n, "equations with a term": p.ne, "equations at every degree": q["class t"], "V": mp.nstr(V, 3), "real free directions, rank, broken generators inside the set, all broken": flat[:4],
             "largest, median, least vev": [float(f"{v:.3g}") for v in (np.exp(y[:n].max()), np.exp(np.median(y[:n])), np.exp(y[:n].min()))], "sum of |F| by degree of W": series(p, y), "account": lacks(o) | {"start": o["start"]}, "report": {k: v for k, v in o["report"].items() if k != "proton"},
             "proton": {k: {"masses": v["masses"], "years": v["years"]} for k, v in o["report"]["proton"].items()}, "then": []}
        for k in range(q["degree"] + 1, q["degree"] + 1 + int(more)):
            P = m13_zero.Zero(labels, q["on"], k, q["seed"], use=False)
            u = P.newton(y, 60)
            r["then"].append({"degree": k, "equations": P.ne, "largest relative F of the old point": float(np.abs(P.every(y)[0][: 2 * P.ne]).max()), "zero again": u is not None, "largest change of ln vev": None if u is None else float(np.abs(u[:n] - y[:n]).max())})
        r |= {"on": q["on"], "ln vev, phase": [[float(y[i]), float(y[n + i])] for i in range(n)], "exact sizes of cubics": p.sizes}
        res.append(r)
        print({k: v for k, v in r.items() if k not in ("on", "ln vev, phase", "exact sizes of cubics")}, f"{time.time() - t0:.0f} s", flush=True)
        json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
