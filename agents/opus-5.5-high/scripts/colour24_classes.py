# ruff: noqa: E501
r"""One matter parity for every class of a string, for colour24_sets.py  (task colour-24, step 1)

Two parities are put together when their mass tables have the same shapes and the same number of entries with one and with two values (all even neutral singlets on).  That is a coarse invariant: a class may hold different parities, and only its first one goes on.
A class is kept when D = 0, the cubic F terms (strict) and a light top doublet have a solution.
Run: python FILE OUT.json ROW MOST SECONDS [LOOSE]
"""
import json
import sys

import colour24_test as ct
from colour24_parities import every
from forces_filter_parity import load

R = ct.rows()
ct.load = lambda r, memo={}: memo.setdefault(json.dumps(r["V"] if "V" in r else r["l"]) + str(r["kY"]), load(r))   # noqa: B006
k, most, limit = int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
r = R[k][0] | ({"confining": []} if "LOOSE" in sys.argv else {})
seen, best, c = {}, [], {}
for m, c in every(r, most):                                              # noqa: B007
    C = ct.Case(r, m)
    s = json.dumps([m["ranks"], len(C.N), sorted([str(b[0]), len(b[1]), len(b[2]), b[3], sorted([min(e) for e in t.values()]).count(1), len(t)] for b, t in zip(C.blocks, C.table, strict=True))])
    if s in seen:
        seen[s][0] += 1
        continue
    x, a = ct.solved(ct.Programme(C, 1e9, ct.WINDOWS[0], True, forces=False), limit)
    seen[s] = [1, a]
    if x:
        best.append({"m": m, "weak best": True})
    print(len(seen), a, m["ranks"], flush=True)
out = [{"row": k, "V": r.get("V"), "count": dict(c), "classes": list(seen.values()), "best": best}]
json.dump(out, open(sys.argv[1], "w"), default=int)
print(out[0]["count"], out[0]["classes"])
