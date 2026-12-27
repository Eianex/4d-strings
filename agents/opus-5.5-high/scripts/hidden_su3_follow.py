# ruff: noqa: E402, E501, I001
r"""One zero of hidden_su3_zero.py refined with many digits and followed one degree at a time (task hidden-su3): V, series by degree, flat directions, size of the change.
Run: M13_SIZES=KEY python FILE LABELS.pkl ZERO.json START MORE OUT.json
"""

import json
import sys
import time

import relations4_full as rf
import numpy as np


def main(labels, zero, start, more, out):
    t0, q = time.time(), json.load(open(zero))
    o = next(p for p in q["points"] if p["start"] == int(start))
    y = np.array(o["y"])
    p = rf.zero(labels, q["on"], q["degree"], q["seed"])
    y, s = rf.state(p, y)
    res = {k: q[k] for k in ("key", "set", "degree", "seed", "on")} | {"start": int(start), "equations": p.ne, "terms": len(p.k), "at the zero": s}
    print({k: v for k, v in s.items() if k != "vevs"}, f"{time.time() - t0:.0f} s", flush=True)
    json.dump(res, open(out, "w"))
    for k in range(1, int(more) + 1):
        r = rf.follow(labels, q["on"], q["degree"] + k - 1, 1, q["seed"], y)[0]
        res.setdefault("then", []).append(r)
        print({a: b for a, b in r.items() if a != "vevs"}, f"{time.time() - t0:.0f} s", flush=True)
        json.dump(res, open(out, "w"))
        if "vevs" not in r:
            break
        y = np.array(r["vevs"]).T.ravel()


if __name__ == "__main__":
    main(*sys.argv[1:])
