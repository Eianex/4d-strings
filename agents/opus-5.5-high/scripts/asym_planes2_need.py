# ruff: noqa: E501, E741
r"""Which strings have, by charges, an up and a down coupling of the origins that the quark data allow?  (task asym-planes-2, part 12)

All neutral states of the D = 0 support on, no parity asked: a "no" is final for the leading orders used (up: 0 or 1 vev; down: 0, 1 or 3 vevs), a "yes" is only a charge count.
Only strings whose fractional charges can be confined, or with none.
Run: python FILE SCAN.json OUT.json
"""
import json
import sys
from collections import Counter

import numpy as np
from asym_planes2_strings import String
from asym_planes2_target import couplings
from asym_planes_flat import flat

if __name__ == "__main__":
    scan, res, tot = json.loads(open(sys.argv[1]).read()), [], Counter()
    for case, kinds in scan.items():
        for j, s in enumerate(kinds):
            for z in s["sol"]:
                if z["miss"]:
                    continue
                S = String(case, s["x"], z["w"])
                if S.confine == "none" or "H_u" not in S.st:
                    continue
                X = S.st["N"]
                ids = {id(v) for v in S.N}
                live = [i for i, x in enumerate(X) if id(x) in ids]
                if not live:
                    continue
                yes, sup = flat(np.array([X[i][1] for i in live]), S.A) if np.abs(S.A).max() > 1e-6 else (True, range(len(live)))
                if not yes:
                    tot["no D = 0"] += 1
                    continue
                live = [live[i] for i in sup]
                chi = np.zeros(len(S.st["Q"][0][0]), int)
                up = Counter(f"{q} {len(v)}" for q, v in couplings(S, X, live, chi, 1, 0, "u", "H_u", -1, 3))
                dn = Counter(f"{q} {len(v)}" for q, v in couplings(S, X, live, chi, 1, 0, "d", "L or H_d", 1, 3))
                tri = "up" if any(v[2] < 0 for v in S.st["u"]) else "down"
                res.append({"case": case, "kind": j, "kY": z["kY"], "w": z["w"], "confining": S.confine, "plane triangle": tri, "live": len(live), "pairs": {a: len(S.st.get("~" + a, [])) for a in "ude"}, "up": dict(up), "down": dict(dn)})
                tot[tri, z["kY"], "up TT 1" if up["TT 1"] else "-", "down TU 3" if dn["TU 3"] else "-", "down TT 3" if dn["TT 3"] else "-", "down TT 1" if dn["TT 1"] else "-"] += 1
    for k, v in sorted(tot.items(), key=str):
        print(k, v)
    good = [r for r in res if r["up"].get("TT 1") and (r["down"].get("TU 3") or r["down"].get("TT 3"))]
    print("candidates", Counter((r["case"], r["kind"], r["kY"], r["plane triangle"], r["pairs"]["d"]) for r in good))
    with open(sys.argv[2], "w") as fh:
        json.dump(res, fh)
