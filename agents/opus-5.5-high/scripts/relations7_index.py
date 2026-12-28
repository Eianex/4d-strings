# ruff: noqa: E501
r"""Net number of neutral moduli left by a set of vevs that keeps the class t of W of order 3 (task relations-7).

Classes mod 3 of the character: vevs have class 0, W class t = 1, the gaugino theta = 2 t.  On a vev of the neutral fields of class 0 with D = 0 for the charges and every hidden generator (least squares from a random start):
  nu = (n_0 - b_0) - (n_t - b_t),    n_c neutral fields of class c, b_c broken generators whose image on the vev has class c.
A field of class 0 can only take a mass with one of class t, so nu is an index: it does not depend on W, only on the classes.  Gravitational anomaly of the Z3 (gravitino -21, dilatino -1, 12 + dim H gauginos, 4 Higgsinos, d components of light extra pairs):
  nu = dim H - 14 - 2 d   mod 3       (d = 6 Q + 3 u + 3 d + 2 L + e, 4 per octet, 3/2 per weak triplet)
Only characters whose values have order 3 on every neutral field: otherwise net singlets of other classes enter the sum.
F = 0 leaves at least nu directions free on any solution; an isolated vacuum with generic coefficients needs nu = 0.
Also the same sum before any vev (raw): sum over all fields of (class - theta) plus theta times (number of roots) plus theta (rank - 22), which must vanish mod 3.
Run: python FILE DEFS CACHE SCRATCH OUT.json FOUND.jsonl ...      (data/relations7_index.json)
"""

import json
import sys
from collections import Counter

import numpy as np
from relations3_hidden import dterms, load
from relations3_order9 import Content

DIM = {"Q": 6, "u": 3, "d": 3, "L": 2, "e": 1, "(1, 1, 0, 0)": 4, "(0, 0, 2, 0)": 1.5}


def dim(t):
    return {(0, 0): 1, (1, 0): 3, (0, 1): 3, (1, 1): 8, (2, 0): 6, (0, 2): 6}[t[0], t[1]] * (t[2] + 1)


def rank(z):
    return int(np.linalg.matrix_rank(np.array(z), 1e-7)) if len(z) else 0


def prepare(ct):
    ct.steps = [e for _, e in ct.generators()]
    ct.charges = [w for w in ct.dq.T if np.abs(w).max() > 1e-9]
    return ct


def index(ct, zero, tee):
    """None if D = 0 has no solution on ZERO with every hidden generator; the vev is the solution found from a random start."""
    neu = [int(j) for j in ct.neu]
    at = {j: k for k, j in enumerate(neu)}
    v = np.zeros(len(neu), complex)
    for seed in range(12):                                                      # fields that D = 0 forces to zero go there slowly: take a run with a clear gap
        b = dterms(ct, [at[j] for j in zero], seed=seed)
        if b[0] > 1e-20:
            return None
        a = np.abs(b[1])
        if not ((a > 3e-6) & (a < 2e-3)).any():
            break
    v[[at[j] for j in zero]] = np.where(a > 1e-3, b[1], 0) / a.max()
    in0, inT = np.isin(neu, zero), np.isin(neu, tee)
    every = [m * v for m in ct.charges] + [e @ v for e in ct.steps]
    b0, bT = rank([w * in0 for w in every]), rank([w * inT for w in every])
    hid = rank(ct.charges) + len(ct.steps)
    return {"n0": len(zero), "b0": b0, "nt": len(tee), "bt": bT, "nu": len(zero) - b0 - len(tee) + bT, "dim H": hid - rank(every), "charges left": rank(ct.charges) - rank([m * v for m in ct.charges])}


def raw(ct, c):
    theta = 2
    tors = (c.s * c.co[:, c.tors[0]]) % 3
    s = sum(dim(t) * (int(k) - theta) for t, k in zip(c.type, tors, strict=True))
    rk = len(c.free) + 4
    return (s + theta * (len(ct.m.roots) + rk - 22)) % 3, rk


def main(defs, cache, tmp, out, *found):
    cs = {r["key"]: r for r in map(json.loads, open(cache))}
    rows, seen, raws, ready = Counter(), set(), {}, {}
    best, memo = {}, {}
    for f in found:
        for h in map(json.loads, open(f)):
            key = h["key"]
            zs = [z for z in h.get("found", h.get("kept", [])) if z.get("mu from K") and not z.get("allowed")]
            if not zs or key not in cs:
                continue
            if key not in ready:
                try:
                    ct = prepare(load(defs, key, tmp))
                except (StopIteration, KeyError):
                    continue
                ready[key] = ct, Content(cs[key])
                raws[key] = raw(*ready[key])
                print(key, "raw", raws[key], flush=True)
            ct, c = ready[key]
            for z in zs:
                if set(z["from K"]) - set(DIM):
                    continue
                k = (key, tuple(z["x"]))
                if k in seen:
                    continue
                seen.add(k)
                cl = (c.co[c.neu][:, c.free] @ np.array(z["x"]) + 3 * c.s * c.co[c.neu][:, c.tors[0]]) % 9
                if (cl % 3).any():
                    rows[None, 0, 0, 0, "a character with values of order 9, not used"] += 1
                    continue
                zero, tee = ([i for i, u in zip(c.neu, cl, strict=True) if u == w] for w in (0, 3))
                if (key, *zero) not in memo:
                    memo[key, *zero] = index(ct, zero, tee)
                o = memo[key, *zero]
                if o is None:
                    rows[None, 0, 0, 0, "no D = 0 with the hidden generators"] += 1
                    continue
                z["D"] = "charges left" if o["charges left"] else "every charge broken"
                d = sum(DIM[a] * n for a, n in z["from K"].items())
                ok = (o["nu"] - o["dim H"] + 14 + round(2 * d)) % 3 == 0
                rows[ok, o["dim H"], o["charges left"], o["nu"], z["D"]] += 1
                if o["nu"] == 0 or not ok:
                    best.setdefault((key, ok, json.dumps(z["from K"], sort_keys=True), o["dim H"], z["D"]), {"x": z["x"], "classes": z.get("classes", z.get("classes Q u d L e Hu Hd"))} | o)
    res = {"note": __doc__, "raw sum mod 3, rank": {k: list(v) for k, v in raws.items()}, "characters": len(seen),
           "rows": [dict(zip(("rule holds", "dim H", "charges left", "nu", "D", "characters"), (*k, v), strict=True)) for k, v in sorted(rows.items(), key=str)],
           "nu = 0 or rule fails": [dict(zip(("key", "rule holds", "from K", "dim H", "D"), k, strict=True)) | v for k, v in best.items()]}
    json.dump(res, open(out, "w"), indent=0)
    print("raw", Counter(v[0] for v in raws.values()), "characters", len(seen), "rule", Counter(r[0] for r in rows.elements()))
    for k, v in sorted(rows.items(), key=str):
        print(k, v)
    for k, v in list(best.items())[:40]:
        print(k, {a: b for a, b in v.items() if a not in ("x",)})


if __name__ == "__main__":
    main(*sys.argv[1:])
