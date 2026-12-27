# ruff: noqa: E501, E741
r"""Colour part of the hypercharge problem, complete (task w-minus): all ways to give Y to the coloured fields of an open model so that the net ones are 3 Q, 3 u, 3 d.
For each: n_Q, n_u, n_d of the rule of two plus one, and whether the coloured fields force H_u + H_d = class of W (relations Q + Q + D, u + d + d', d' + D).
Run: python FILE [model ...]   (data/wminus_open.json)"""

import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import wminus_charges as C
import wminus_flags as W
import wminus_hyper as H
import wminus_hyper_all as HA

DATA = Path(__file__).parent.parent / "data" / "wminus_open.json"


class Colour(HA.All):
    def ok(self, tot):
        return super().ok({**{k: n for k, n in tot.items() if k[0] in ("32", "3b")}, ("2", (0,) * self.dim + (H.PR - 3,)): 1, ("1", (0,) * self.dim + (6,)): 1})


def ways(e, o, stop=300000):
    basis, f, _ = H.forms(e, o)
    s = Colour({k: n for k, n in f.items() if k[0] in ("32", "3b")}, len(basis), stop)
    return basis, s.run() != "cap", s.found


def counts(e, basis, key):
    """n_Q, n_u, n_d from untwisted r-fixed coloured fields; None in a kind if some charge is not fixed."""
    _, p, n, tw, f = HA.fields(e)
    y0 = np.array([float(v) for v in HA.least(basis, key)[0]])
    r = np.block([[H.weyl_first(e["r"]), np.zeros((8, 8))], [np.zeros((8, 8)), e["m2"]]])
    q = np.rint(np.c_[p[:, :8] @ C.A1, p[:, :8] @ C.A2, p[:, :8] @ C.B0]).astype(int)
    fixed = (np.abs(p @ r - p).max(1) < 1e-9) & (tw == 0)
    c = Counter()
    for a, z in zip(q[fixed].tolist(), (6 * p[fixed] @ y0).tolist(), strict=True):
        s = {(1, 0, 1): "Q", (0, 1, 1): "Q", (0, 1, 0): "3b", (1, 0, 0): "3"}.get(tuple(a))
        if s:
            c[s, round(z if a[1] == 1 and a[2] == 0 else -z if a[0] == 1 and a[2] == 0 else abs(z), 3)] += 1
    return {"Q": c["Q", 1.0], "u": c["3b", -4.0] + c["3", -4.0], "d": c["3b", 2.0] + c["3", 2.0], "other": sum(c.values()) - c["Q", 1.0] - sum(c[k, v] for k in ("3b", "3") for v in (-4.0, 2.0))}


if __name__ == "__main__":
    sys.setrecursionlimit(10000)
    o = W.orbits()
    sec = {t: m for v in C.second(o, "B").values() for t, m in v}
    L = json.load(DATA.open())
    for i in [int(a) for a in sys.argv[1:]] or range(len(L)):
        e = L[i]
        e["m2"] = sec[tuple(e["second"])]
        basis, full, found = ways(e, o)
        tab = Counter()
        for k in found:
            c = counts(e, basis, k)
            tab["blocked: n = 1" if 1 in (c["Q"], c["u"], c["d"]) else f"free {c}"] += 1
        print(i, "complete" if full else "stopped", "ways", len(found), dict(tab), flush=True)
