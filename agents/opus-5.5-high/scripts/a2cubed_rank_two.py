"""Content 2 in detail (a2cubed-rank): the published 8-vev point, protected light H_u, and what
the forces would need.

Run: python FILE DEFINITIONS.json a2cubed_check_flat.jsonl OUT.json
"""

import json
import sys
from collections import Counter
from fractions import Fraction as Fr

import a2cubed_check_models as cm
import a2cubed_rank_fields as rf
import a2cubed_rank_tests as rt
import numpy as np
from scipy.optimize import linprog


def protected(st, h, s):
    """Exact covector y with y.q >= 0 on the vevs s and y.(H_u + L) > 0 for every L: no mu term at
    any order."""
    f = st.f
    b = st.basis
    q = [[int(v) for v in st.A[i]] for i in s]
    top = f.mult[h[0]]["low"][h[1]]
    g = []
    for i, c in st.comps((0, 0, 1, -3)):
        x = (f.mult[i]["high"][c] + top).astype(object) @ st.gram @ b.T
        g.append([int(v) for v in x])
    n = len(b)
    a = np.vstack(
        [
            np.c_[-np.array(q, float), np.zeros(len(q))],
            np.c_[-np.array(g, float), 2592 * np.ones(len(g))],
        ]
    )
    r = linprog(
        np.r_[np.zeros(n), -1],
        A_ub=a / 2592,
        b_ub=np.zeros(len(a)),
        bounds=[(-1, 1)] * n + [(0, 1)],
        method="highs",
    )
    if r.status or r.x[-1] < 1e-6:
        return None
    for den in (1, 2, 3, 4, 6, 12, 24, 60, 120, 360, 2520, 27720):
        y = [Fr(round(v * den), den) for v in r.x[:n]]
        if all(sum(p * w for p, w in zip(y, v, strict=True)) >= 0 for v in q) and all(
            sum(p * w for p, w in zip(y, v, strict=True)) > 0 for v in g
        ):
            return [str(v) for v in y]
    return None


def main(defs, flat, out):
    f = rf.load(defs, 2, 0, 1)
    st = rt.Study(f)
    st.up()
    st.pick(np.random.default_rng(0))
    st.mass_terms()
    res = {"vevs that can be on": len(st.v)}
    # the published point
    row = next(
        r
        for r in map(json.loads, open(flat, encoding="utf8"))
        if r["row"] == 2 and r["torsion"] == 1
    )
    s, x = [], []
    for u in row["solution"]:
        i = next(
            n for n, q in enumerate(st.vq.tolist()) if q == u["charge over 432"] and n not in s
        )
        s.append(i)
        x.append(float(Fr(u["|phi|^2"])))
    rk, _ = st.ranks(s, np.array(x))
    res["published 8-vev point"] = {
        "left": st.left(s),
        "ranks [pairs, k = 0..4]": {k: [n, *z] for k, (n, z) in rk.items() if n},
    }
    print(json.dumps(res), flush=True)
    # protected light H_u among many sets
    best, stat = None, Counter()
    for seed in range(3):
        st.light_higgs(200, seed)
        for score, h, s, x, rk in st.found:
            y = protected(st, h, s)
            stat["protected" if y else "only up to k = 4"] += 1
            if y and (best is None or score < best[0]):
                best = score, h, s, x, rk, y
    res["sets with all pairs coloured massive and the top H_u light"] = dict(stat)
    if best:
        score, h, s, x, rk, y = best
        ex = st.exact(s, x)
        res["protected set"] = {
            "H_u id": h[0],
            "vevs": len(s),
            "exact": ex is not None,
            "left": st.left(s),
            "pairs without mass (colour, other)": [score[0], score[2]],
            "ranks [pairs, k = 0..4]": {k: [n, *z] for k, (n, z) in rk.items() if n},
            "covector over the basis of I": y,
            "|v|^2": {str(st.v[i][0]): str(v) for i, v in zip(s, ex or [], strict=bool(ex))},
        }
    print(json.dumps(res), flush=True)
    # forces
    pairs = {(1, 0, 0, 2): 8, (0, 0, 1, -3): 7, (0, 0, 0, 6): 3}
    d = (1, 0, 0, 2)
    need = {
        f"d triplets down to {m:.0e} GeV": round(rt.all_free(pairs, low={d: m})[0], 2)
        for m in (1e16, 1e15, 1e14, 1e13, 1e12, 1e11, 1e10, 1e8, 1e3)
    }
    for lab, t, n in (
        ("one colour octet", (1, 1, 0, 0), 1),
        ("one weak triplet", (0, 0, 2, 0), 1),
        ("one Q pair", (0, 1, 1, 1), 1),
        ("one sextet pair", (2, 0, 0, -2), 1),
    ):
        need["with " + lab] = round(rt.all_free(pairs | {t: n})[0], 2)
    need["with one octet and one weak triplet"] = round(
        rt.all_free(pairs | {(1, 1, 0, 0): 1, (0, 0, 2, 0): 1})[0], 2
    )
    need["with one sextet pair and one weak triplet"] = round(
        rt.all_free(pairs | {(2, 0, 0, -2): 1, (0, 0, 2, 0): 1})[0], 2
    )
    e = np.eye(3)
    for a, n in enumerate(("colour", "weak", "Y")):
        need[f"extra threshold in 1/alpha of {n} alone for miss <= 0.5"] = next(
            (
                float(v)
                for v in sorted(np.arange(-15, 15.1, 0.25), key=abs)
                if rt.all_free(pairs, thr=v * e[a])[0] <= 0.5
            ),
            None,
        )
    res["forces, least miss with every copy free"] = need
    res["peak MB"] = round(cm.memory())
    print(json.dumps(need), res["peak MB"])
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        json.dump(res, fo, indent=1, default=lambda v: v.item())
        fo.write("\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
