# ruff: noqa: E501, E741, E731, B007
"""Degrees at which T3 couplings are first allowed in a set S (task t3-vacuum).  Allowed is not computed; only cubic coefficients are known (modulus g).

Pairs: for every kind the smallest N such that the mass terms allowed up to degree N can give the largest rank any degree allows (bottleneck matching).
Yukawas: lowest degree for every Q against every u, d (all doublets), and L L e.  Baryon number: u d d, Q d L, Q Q Q L, u u d e over all fields.
Run: python FILE TABLE SETS.json(dict or list) [NAME or INDEX] [CAP]
"""

import itertools
import json
import sys
import time
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment
from t2_vacuum import Model
from t2_vacuum_couplings import Couplings, sm


def rank(a):
    r, c = linear_sum_assignment(-a.astype(int))
    return int(a[r, c].sum())


def bottleneck(d):
    """{N: largest rank with the entries allowed up to degree N}, only where it grows."""
    out, last = {}, 0
    for n in sorted(set(d[d > 0].ravel().tolist())):
        r = rank((d > 0) & (d <= n))
        if r > last:
            out[int(n)] = last = r
    return out


def report(m, S, cap=14):
    c, k = Couplings(m, S, cap=cap), sm(m)
    x = lambda *a: m.by.get(tuple(Fr(b) for b in a), [])
    k |= {"t": x(1, 0, 0, "1/6"), "tb": x(0, 1, 0, "-1/6")}
    t0, res = time.time(), {}
    say = lambda n, v: (res.__setitem__(n, v), print("  ", n, v, round(time.time() - t0), "s", flush=True))
    mat = lambda a, b: np.array([[c.deg(i, j) for j in k[b]] for i in k[a]])
    for n, a, b in (("t", "t", "tb"), ("d", "db", "d"), ("u", "ub", "u"), ("e", "eb", "e"), ("H L", "H", "L"), ("f", "f", "fb")):
        v = mat(a, b)
        say("pairs " + n, {"size": v.shape, "rank by degree": bottleneck(v), "above the cap": int((v < 0).sum())})
    n = len(k["n"])
    v = np.zeros((n, n), int)
    for i, j in itertools.combinations(range(n), 2):
        v[i, j] = v[j, i] = c.deg(k["n"][i], k["n"][j])
    say("pairs (1,2)_0", {"size": n, "rank by degree": bottleneck(v), "above the cap": int((v < 0).sum() // 2)})
    for q in k["Q"]:
        up = sorted((g, u, h) for u in k["u"] for h in k["H"] if (g := c.deg(q, u, h)) > 0)
        dn = sorted((g, u, h) for u in k["d"] for h in k["L"] if (g := c.deg(q, u, h)) > 0)
        say(f"Q{q}", {"up (degree, u, H)": up[:4], "down (degree, d, doublet)": dn[:4]})
    lle = sorted((g, a, b, e) for a, b in itertools.combinations(k["L"], 2) for e in k["e"] if (g := c.deg(a, b, e)) > 0)
    say("L L e", lle[:8])
    udd = Counter(c.deg(u, a, b) for u in k["u"] for a, b in itertools.combinations(k["d"], 2))
    say("u d d (0 = forbidden to every degree)", dict(udd))
    return res


if __name__ == "__main__":
    mo = Model(sys.argv[1])
    d = json.loads(Path(sys.argv[2]).read_text())
    if isinstance(d, list) and isinstance(d[0], int):
        d = {"set": d}
    if len(sys.argv) > 3:
        kk = sys.argv[3] if isinstance(d, dict) else int(sys.argv[3])
        d = {kk: d[kk]}
    for n, S in (d.items() if isinstance(d, dict) else enumerate(d)):
        print(n, "fields", len(S))
        report(mo, S, int(sys.argv[4]) if len(sys.argv) > 4 else 14)
