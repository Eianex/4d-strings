# ruff: noqa: E501
"""551D40AD725A character 39 (task 551d-real): on the 34-field support with (69,0) off (one U(1) unbroken), every set of at most SIZE more fields switched off
after which no F equation has a single term at degree 8, at degree 9 and at degree 10 of the real W (the 76 level-sum zeros and the tenth degree-5 monomial out).
For each: D cone with every remaining field on, U(1) rank, generic ranks of the pair blocks at consistent order (6, 7, 8 vevs), the torus test of
structure_551d.torus (a necessary condition) at degree 8, 9, 10. No draw enters (controls of rank with three seeds).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE X.pkl OUT.json [SIZE]
"""
import itertools
import json
import sys

import chosen_551d_descent as cd
import numpy as np
import real_551d as rl
import structure_551d as st

d, m, p = rl.build(sys.argv[1], "Z0", "A0", 10, show=False)
size = int(sys.argv[3]) if len(sys.argv) > 3 else 3
keys = [str(a) for a in d["keys"]]
v0, _, at = rl.stored(d)
on0 = v0 != 0
for f in rl.FORCED:
    on0[at[f]] = False
ms, x = st.Masses(d), np.asarray(m.x)
xs = {k: x[x.sum(1) <= k] for k in (8, 9, 10)}
full = {b: min(len(ms.bl[b][1]), len(ms.bl[b][2])) for b in ms.bl}
ids, rows, clean8 = np.flatnonzero(on0), [], 0
for r in range(size + 1):
    for f in itertools.combinations(ids.tolist(), r):
        on = on0.copy()
        on[list(f)] = False
        if cd.singles(xs[8], on):
            continue
        clean8 += 1
        s9, s10 = len(cd.singles(xs[9], on)), len(cd.singles(xs[10], on))
        flat, rank, least = st.cone(d, on)
        if not flat:
            continue
        lost = {str(k): [b for b in ms.bl if ms.bound(b, on, k) < full[b]] for k in (5, 6, 7, 8)}
        tor = {str(k): st.torus(xs[k], on, d)["passes"] for k in (8, 9, 10)}
        rows.append({"off": [keys[i] for i in f], "single-term equations at degree 9, 10": [s9, s10], "U(1) rank": rank, "least |v|^2 of the widest D-flat point": least, "monomials with every field on at degree 8, 9, 10": [int((xs[k][:, ~on].sum(1) == 0).sum()) for k in (8, 9, 10)],
                     "pair blocks below full rank by the matching bound, with at most 5, 6, 7, 8 vevs": lost, "torus test at degree 8, 9, 10": tor})
        print(json.dumps(rows[-1]), flush=True)
good = [r for r in rows if r["single-term equations at degree 9, 10"] == [0, 0] and not r["pair blocks below full rank by the matching bound, with at most 5, 6, 7, 8 vevs"]["8"]]
res = {"support": "the 38 fields of the old point without (69,0), (76,2), (59,2), (27,2)", "largest number of extra fields switched off": size, "sets without single-term equation at degree 8": clean8, "of them with a D cone": len(rows),
       "with a D cone, no single-term equation at 9 and 10 either, every pair block of full rank with at most 8 vevs": len(good), "of those, passing the torus test at degree 10": sum(r["torus test at degree 8, 9, 10"]["10"] for r in good), "rows": rows}
print(json.dumps({a: b for a, b in res.items() if a != "rows"}), flush=True)
json.dump(res, open(sys.argv[2], "w"), indent=1)
