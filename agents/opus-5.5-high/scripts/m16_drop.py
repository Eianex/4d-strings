# ruff: noqa: E501
r"""Fields that cost more than they give: the all-degree count of m16_count.py after switching off one, two ... class-0 fields (task m16).  Greedy, so a lower bound of the best set; every count is exact.
At each step every field left is tried; the one with the largest directions - equations goes (ties: the one that keeps D = 0 with the smallest largest vev).  Sets without D = 0 or with a charge left are refused.
Run: python FILE DEFS.json CACHE.jsonl HIDDEN.jsonl OUT.json SCRATCH KEY ORBIT STEPS
"""

import json
import sys
import time

import numpy as np
from m16_count import FI, Best
from m16_scan import orbits
from relations3_hidden import load
from scipy.optimize import linprog


def least_vev(b, on):
    """Least largest vev with D = 0 in the charges, or None."""
    q = b.ct.dq[[b.pos[i] for i in on]].T
    n = len(on)
    s = linprog(np.r_[np.zeros(n), 1], A_eq=np.c_[q, np.zeros(len(q))], b_eq=b.ct.dt * FI, A_ub=np.c_[np.eye(n), -np.ones(n)], b_ub=np.zeros(n), bounds=[(0, None)] * (n + 1), method="highs")
    if s.status:
        return None
    t = linprog(np.r_[np.zeros(n), -1], A_eq=np.c_[q, np.zeros(len(q))], b_eq=b.ct.dt * FI, A_ub=np.c_[-np.eye(n), np.ones(n)], b_ub=np.zeros(n), bounds=[(0, None)] * n + [(0, 1)], method="highs")
    return None if t.status or t.x[-1] < 1e-9 else float(s.x[-1] ** 0.5)      # every field of the set can be on


def main(defs, cache, hidden, out, tmp, key, orbit, steps):
    r = next(x for x in map(json.loads, open(cache)) if x["key"] == key)
    ct = load(defs, key, tmp)
    x = orbits(ct, hidden, key)[int(orbit)]
    b, t0 = Best(ct, r, x, f"{tmp}/L_{key}.pkl"), time.time()
    ct.gen = ct.generators()
    on, full = list(range(len(b.zero))), b.rank(range(len(b.zero)))
    name = [ct.m.c.name[j] for j in b.zero]
    b.fill(on)
    res = {"key": key, "orbit": int(orbit), "class 0": len(on), "class t": len(b.X), "all on": b.excess(on), "steps": []}
    print(key, orbit, res["all on"], f"{time.time() - t0:.0f} s", flush=True)
    for _ in range(int(steps)):
        rows = []
        for i in on:
            s = [j for j in on if j != i]
            if b.rank(s) < full or (v := least_vev(b, s)) is None:
                continue
            b.fill(s)                                                        # equations that were fed only through i: another product, any degree
            rows.append((b.excess(s)[0], -v, i))
        if not rows:
            break
        rows.sort(reverse=True)
        e, v, i = rows[0]
        on = [j for j in on if j != i]
        res["steps"].append({"off": name[i], "count": b.excess(on), "least largest vev": -v, "other gains": [[name[j], a] for a, _, j in rows[1:8]]})
        res["on"] = [name[j] for j in on]
        print(res["steps"][-1], f"{time.time() - t0:.0f} s", flush=True)
        json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
