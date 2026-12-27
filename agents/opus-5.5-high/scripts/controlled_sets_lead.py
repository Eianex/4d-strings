# ruff: noqa: E501
r"""The most extra pairs with mass on supports whose F equations can cancel among the first terms of each one (task controlled-sets, part 2, step 3).

Programme of controlled_sets_support.py with three more conditions, added as cuts:
  1. the first degree present in every F_j has two or more terms;
  2. fields with an equation + COUNT (rank of the hidden U(1); 0: worked out here) <= fields on;
  3. no group of equations with fewer independent ratios of terms (first degree + LEAD) than equations, unless the group has a small zero with its true invariants (Search.group, Search.solvable),
     and all the equations together have one with vevs below 0.35 (D left out).
Run: python FILE LABELS.pkl CLASSES.pkl CLASS,CLASS,... K T TOP COUNT SECONDS LEAD OUT.jsonl [ALL]      ALL = 1: fields on >= COUNT + every field that W can reach at any degree (then the count holds to all degrees); ALL = 2: fields without a term to degree TOP must have none at any degree; ALL = 3: the D of the broken rotations as well, by sizes
"""

import json
import pickle
import sys
import time

import controlled_sets_support as cs
import numpy as np


def main(labels, classes, which, k, t, top, count, seconds, lead, out, whole=0):
    with open(classes, "rb") as h:
        recs = pickle.load(h)
    s = cs.Search(labels, int(k))
    count = int(count) or int(np.linalg.matrix_rank(s.ct.dq, tol=1e-7))
    s.strict, s.lead = False, int(lead)
    nm = [s.c.name[j] for j in s.ct.neu]
    for i in range(len(recs)) if which == "all" else map(int, which.split(",")):
        t0, rec = time.time(), recs[i]
        s.setup(rec)
        s.least = (len(s.f) + int(count)) * int(int(whole) == 1)
        s.deep = int(whole) >= 2
        s.turn = int(whole) == 3
        want = sum(max(a - e - (q == "L"), 0) for q, (a, _, e, _) in s.mass.items())
        o = {"key": s.c.d["key"], "class": i, "fields": len(rec["on"]), "wanted": want, "K": int(k), "T": float(t), "top": int(top), "lead": int(lead), "least on": s.least, "deep": s.deep, "tops": rec["tops"], "mu": rec["mu"]}
        r = s.solve(-1, float(t), slack=99, seconds=60, count=int(count))
        o["pairs, W to degree 5"] = sum(map(len, r[2].values())) if r else None
        if r:
            st, q, rounds = s.lazy(-1, int(top), float(t), float(seconds), slack=99, count=int(count), log=int(whole) >= 2)
            o |= {"result": st, "rounds": rounds, "cuts": len(s.cuts), "products forbidden at higher degree": len(s.high), "undecided": s.doubt}
            if q:
                o |= {"pairs": sum(map(len, q[2].values())), "bound": round(-q[3][1] / 4.6, 2), "vevs of the masses": q[2], "equations": sorted(s.c.name[j] for j in q[4]), "on": [nm[z] for z in q[0]],
                      "size": [float(x) for x, z in zip(q[1], rec["on"], strict=True) if z in set(q[0])], "U(1) left": s.ct.leftover(q[0])}
        o["seconds"] = round(time.time() - t0)
        print({a: b for a, b in o.items() if a not in ("on", "size", "equations", "tops")}, flush=True)
        with open(out, "a") as h:
            h.write(json.dumps(o) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
