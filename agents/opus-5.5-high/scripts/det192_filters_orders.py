# ruff: noqa: E501
"""Lowest number of vevs that gives a mass to the pairs which det192_filters_masses.py left without one at six vevs.

Integer programme: least sum n_i with sum n_i a_i = W - x - y, a_i the exact labels of the vevs with phase 0.
Run: PYTHONPATH=<repo>/src:. python FILE DIR MASSES.jsonl [entry ...]
"""

import json
import pickle
import sys
from pathlib import Path

import det192_filters_scan as fs
import numpy as np
from det192_filters_fields import KIND, bar
from det192_filters_masses import Look, rank
from scipy.optimize import Bounds, LinearConstraint, milp

NAMES = {str(KIND.get(t, t)): t for t in (*KIND, (1, 1, 0, 0), (0, 0, 2, 0))}


def least(k, t, top=30):
    """Least number of vevs for the label t, or None (none with `top` vevs or fewer)."""
    g, a = k.g, k.s.a
    f, m = g.free, len(a)
    j = k.s.t3[0]
    eq = np.zeros((len(f) + 1, m + 1))
    eq[:-1, :m], eq[-1, :m], eq[-1, m] = a[:, f].T, a[:, j], -3
    rhs = np.r_[t[f], t[j] % 3].astype(float)
    z = milp(np.r_[np.ones(m), 0], constraints=LinearConstraint(eq, rhs, rhs), integrality=np.ones(m + 1), bounds=Bounds(np.r_[np.zeros(m), -100], np.r_[np.full(m, top), 100]),
             options={"time_limit": 60})
    if z.x is None:
        return "none" if z.status == 2 else "?"
    n = np.round(z.x[:m]).astype(int)
    assert ((n @ a[:, f] - t[f]) == 0).all() and (n @ a[:, j] - t[j]) % 3 == 0
    return int(n.sum())


def main(d, path, todo):
    for z in open(path):
        r = json.loads(z)
        if todo and r["entry"] not in todo:
            continue
        g = fs.Group(pickle.load((Path(d) / f"{r['entry']}.pkl").open("rb")))
        for c in r["characters"]:
            miss = {t: v for t, v in c["masses"].items() if v[1][-1]}
            if c["D"][1] > 1e-18 or c["D"][2] != 12:
                continue

            def ph(x, ch=c["chi"]):
                return np.array([[int(a) % p for a in x[:, on] @ np.array(v, dtype=object)] for p, on, v in ch], int).reshape(len(ch), len(x)).T
            k, out = Look(g, ph, c["charges"], 6), {}
            for t, v in miss.items():
                u = NAMES[t]
                a, b = k.ids(u), k.ids(bar(u))
                memo = {}
                o = np.array([[memo.setdefault((x, y), least(k, k.wl - k.x[x] - k.x[y])) if (x, y) not in memo else memo[x, y] for y in b] for x in a], object)
                val = np.array([[y if isinstance(y, int) else 999 for y in x] for x in o])
                steps = sorted(set(val.ravel()) - {999})
                out[t] = {"pairs": v[0], "still massless at n vevs": {int(n): max(0, v[0] - rank(val <= n)) for n in steps}, "undecided": int((o == "?").sum())}
            print(json.dumps({"entry": r["entry"], "name": r["name"], "class": c["class"], "N": c["N"], "orders": out}), flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], {int(x) for x in sys.argv[3:]})
