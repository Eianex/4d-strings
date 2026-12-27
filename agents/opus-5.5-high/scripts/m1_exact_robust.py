# ruff: noqa: E501
r"""Does the zero depend on the coefficients that are not calculated? (task m1-exact)

For one set of m1_exact_high.py: every equation with its terms by degree, known (exact cubic and quartic values, stored degree 5, zeros by the rule) or drawn; the numbers not known and how many of them a
rescaling of the vevs and of the equations absorbs (rank of the exponents over the drawn terms, beyond the known ones); then zeros from random starts for several draws and with the drawn
numbers times 0.1, 0.3, 3 and 10, each walked to the least ratio of high terms.
Run: python FILE LABELS.pkl FIELDS.pkl CACHE.json HIGH.json KEY OUT.json DRAWS STARTS
"""

import json
import sys
import time
from collections import Counter

import m1_exact_full as fu
import m1_exact_zeros as ez
import mpmath as mp
import numpy as np


def table(p):
    n, name, on = p.t.n, p.t.c.name, p.t.on
    out = {}
    for i, f in enumerate(p.rows):
        ix = np.flatnonzero(p.r == i)
        word = lambda a: " ".join(name[on[j]] + (f"^{int(p.e[a][j])}" if p.e[a][j] > 1 else "") for j in np.flatnonzero(p.e[a][:n]))  # noqa: E731
        out[name[f]] = {"terms by degree": dict(sorted(Counter(p.k[ix].tolist()).items())), "known": int(sum(p.known[a] for a in ix)),
                        "exact terms": [f"{abs(p.val[a]):.3f} x {word(a)}" for a in ix if p.k[a] < 5], "first other term": min(((int(p.k[a]), word(a)) for a in ix if p.k[a] > 4), default=None)}
    e = np.c_[p.e, np.eye(p.ne)[p.r]]
    kn = np.array(p.known, bool)
    rk = lambda m: int(np.linalg.matrix_rank(m)) if len(m) else 0  # noqa: E731
    return out, {"terms": len(e), "known terms": int(kn.sum()), "drawn terms": int((~kn).sum()), "numbers a rescaling absorbs": rk(e) - rk(e[kn])}


def run(p, starts):
    z = p.solve(starts, 7, log=False, up=1.0)
    best = None
    for _, y in z[:8]:
        y = fu.calm(p, p.small(y, steps=150), 200)
        if best is None or fu.ratio(p, y)[0] < fu.ratio(p, best)[0]:
            best = y
    if best is None:
        return {"zeros": 0, "of": starts}
    V, y = p.sharp(best)
    return {"zeros": len(z), "of": starts, "V": mp.nstr(V, 3), "largest vev": round(float(np.exp(y[: p.t.n]).max()), 3), "ratio": round(float(fu.ratio(p, y)[0]), 4), "real flat": p.flat(y)[0]}


def main(labels, fields, cache, high, key, out, draws, starts):
    hi, t0 = json.load(open(high))[key], time.time()

    def make(s):
        p = ez.problem(labels, fields, cache, hi["names"], s)
        fu.full(p, hi["late equations"], s)
        return p

    p = make(1)
    eq, num = table(p)
    res = {"key": key, "names": hi["names"], "equations": eq, "numbers": num, "draws": [], "drawn numbers times": []}
    print(len(eq), "equations", num, flush=True)
    for s in range(1, int(draws) + 1):
        res["draws"].append({"draw": s} | run(p if s == 1 else make(s), int(starts)))
        print(res["draws"][-1], f"{time.time() - t0:.0f} s", flush=True)
    for x in (0.1, 0.3, 3, 10):
        q, k = make(1), None
        k = np.array(q.known)
        q.val = np.where(k, q.val, q.val * x)
        q.c = [r if a else [(u * x, b) for u, b in r] for r, a in zip(q.c, k, strict=True)]
        res["drawn numbers times"].append({"times": x} | run(q, int(starts)))
        print(res["drawn numbers times"][-1], f"{time.time() - t0:.0f} s", flush=True)
    json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
