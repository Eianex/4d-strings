# ruff: noqa: E501, E741
r"""A7^2 D5^2 c 5 (k_Y = 14/3, only A1 confining): vacua that keep baryon triality  (task relations-17)

1. The maximal sets of invariant neutral fields with D = 0; judged one by one for SECONDS; those where every whole-charged pair can weigh and the Yukawas are allowed are kept.
2. In the best sets: F = 0 (all terms of three and four fields, exact tensors) and D = 0 for every hidden generator, moving only the fields of the set; pairs still massless with one or two vevs; what is left of the gauge group.
3. The forces with all odd states that the set leaves without mass at 1 TeV.
Run: python relations17_c5.py SCAN2.json FORCES.json INDEX OUT.json [seconds]
"""
import json
import sys
import time

import numpy as np
from asym_planes2_forces import shifts
from relations15_flat import Gauge
from relations15_masses import PAIRS, Couplings, Fields
from relations15_strings import Neutral
from relations15_vacuum import System, W, settle, solve, spectrum, start
from relations17_chiral import forces
from relations17_remnant import Flat, case, elements, judge

if __name__ == "__main__":
    scan, F = json.loads(open(sys.argv[1]).read()), json.loads(open(sys.argv[2]).read())["strings"]
    r = F[int(sys.argv[3])]
    x, sec = scan[r["case"]][r["kind"]]["x"], float(sys.argv[5]) if len(sys.argv) > 5 else 200.
    c = case(r["case"], x, r["w"])
    p = (3, 1, 1)
    el, total, _ = elements(c, *p)
    by = {}
    for m, v in el:
        by.setdefault(m, []).append(v)
    sets, good, t0 = Flat(c).sift(list(by)), [], time.time()
    n = 0
    for n, m in enumerate(sets):                                       # noqa: B007
        if time.time() - t0 > sec:
            break
        j = judge(c, m, [(*p, el[m, by[m][0]])])
        if not any(j["massless kinds"].values()) and all(j["Yukawas u, d, e"]):
            j["chi"] = el[m, by[m][0]].tolist()
            good.append(j)
    out = {"index": int(sys.argv[3]), "case": r["case"], "kind": r["kind"], "kY": r["kY"], "confining": r["confining"], "elements": total, "maximal sets": len(sets), "judged": n, "good": len(good)}
    print(out, flush=True)
    good.sort(key=lambda j: (-sum(z[2] for z in j["odd kinds, mirrors, massive"].values()), -j["rank"], -len(j["on"])))
    N = Neutral(r["case"], x, r["w"], False)
    assert all(np.abs(a[1] - b[1]).max() < 1e-9 for a, b in zip(N.X, c.S, strict=True))
    g = Gauge(N)
    w, fl = W(N, g), Fields(N, g)
    K = {a: Couplings(fl, a, b) for a, b in PAIRS if a in N.s.st and b in N.s.st}
    S = System(w, g)
    allp = np.array([v[1] for t in c.s.st.values() for v in t])
    out["rank of all charges beyond colour, weak, hypercharge and A1"] = int(np.linalg.matrix_rank(allp, tol=1e-6)) - 2
    out["sets"] = []
    for j in good[:4]:
        j["points"] = []
        for seed in range(8):
            v, res = solve(S, start(N, j["on"], seed), on=j["on"])
            keep = j["on"]
            if res > 1e-11:
                v, res, keep = settle(S, v, keep, res)
            q = {"seed": seed, "residue": res}
            if res < 1e-11:
                nul, b, up, dn = spectrum(w, g, v)
                live = np.abs(v).max(1) > 1e-8
                q |= {"free numbers at most": nul - b, "gap": [up, dn], "fields on": int(live.sum()), "rank of the charges on": int(np.linalg.matrix_rank(N.p[live], tol=1e-6)),
                      "light pairs with 1 or 2 vevs": {a: 3 * len(k.Y) - int(np.linalg.matrix_rank(k.matrix(v), tol=1e-7)) for a, k in K.items()}, "size of v": float((np.abs(v)**2).sum()**.5)}
            j["points"].append(q)
            print("   ", q, flush=True)
        left = dict(r["extra"])
        fixed = []
        for a, (na, nb, k) in j["odd kinds, mirrors, massive"].items():
            u, z = a.split(" | ")
            for e, tot in {u: na, z: nb}.items():
                nm = e.replace(" -0.0", " 0.0") if e.replace(" -0.0", " 0.0") in left else e
                left[nm] -= 3 * (tot - k)
                fixed.append(3 * (tot - k) * shifts(e))
        j["forces with the massless odd states below"] = {f"{m:.0e} GeV": forces(r["kY"], left, np.array(fixed), m) for m in (1e3, 1e5)}
        print({k: v for k, v in j.items() if k not in ("points", "chi")}, flush=True)
        out["sets"].append(j)
        json.dump(out, open(sys.argv[4], "w"))
