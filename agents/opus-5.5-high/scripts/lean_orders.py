# ruff: noqa: E501
"""What alist_orders.py does not count (task lean-fine, points 1 and 2): octets and weak triplets, how many neutrinos L H_u N can reach, and charged singlets.

real     mass terms of the real types (octet, weak triplet), x = y included: effective orders of the symmetric matrix, all invariant fields on
nu       from the entries kept by alist_orders.py: independent (L, N) entries of L H_u N with <= k vevs, for each H_u with a cubic top; N of the right charge, their anti-N,
         and the greatest number of N N-bar masses with <= k vevs (net N left is a count of charges, exact)
sing     neutral fields by Z3 charge and, for charge 1 with charge 2, the greatest number of masses with <= k vevs
All orders are bounds: the least any set of vevs with that symmetry can have.
Run: python FILE DEFS.json SYM.json ORDERS.json OUT.json K CLASS ...
"""

import json
import sys
from collections import Counter

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import alist_orders as al
import numpy as np
import protected_two_all_on as po
import protected_two_real as re2
from b8_thresholds import guard


def main(defs, sym, orders, out, kmax, *which):
    guard(119)
    kmax = int(kmax)
    d, classes, old = (json.load(open(p, encoding="utf8")) for p in (defs, sym, orders))
    d, classes = d["models"][0], classes["classes"]
    f = al.st.rf.load(defs, 0, *d["engine (order of planes, torsion)"])
    g = ps.Group(f)
    m = al.st.model(f, g, d["key"])
    res = {}
    for c in which:
        cl, e = classes[int(c)], old[c]["entries"]
        m.symmetry([(np.array(cl["chi"], dtype=object), 3)])
        al.st.rf.FULL, al.st.rf.EVEN, al.st.rf.ODD = al.st.rf.sums()
        t = po.First(m, min(kmax, 4))
        po.deeper(t.v.st, kmax)
        r = res[c] = {"kind": cl["kind"], "invariant": cl["invariant"], "net N": cl["net N"], "real": {}, "nu": {}}
        for name, ty in re2.MASS.items():
            if ty != ps.bar(ty) or not co.sets(m, ty):
                continue
            a = co.sets(m, ty)
            z = {}
            for i, x in enumerate(a):
                for j, y in enumerate(a[i:], i):
                    k = t((x, y), kmax) if m.ok(x, y) else []
                    if k:
                        z[i, j] = z[j, i] = k[0][0]
            inc = np.diff([0, *al.minors(z, len(a), len(a))]).tolist()
            r["real"][name] = {"fields": len(a), "effective orders": [int(v) for v in inc], "without mass": len(a) - len(inc)}
        ls = e["L light class"]
        for h in sorted({x[1] for x in e["LHN"]}):
            z = {(a, n): k for a, hh, n, k in e["LHN"] if hh == h}
            ns = sorted({n for _, n in z})
            r["nu"][m.name(h)] = {"entries by order": dict(sorted(Counter(z.values()).items())), "L": len({a for a, _ in z}), "of": len(ls), "N": len(ns),
                                  "independent with <= k vevs": [ps.rank(ls, ns, lambda a, b, k=k, z=z: z.get((a, b), 99) <= k) for k in range(4)]}  # fmt: skip
        by = {q: [i for i in g.s if m.ph[i] == (q,)] for q in range(3)}
        kn = min(kmax, 3)
        z = {(a, b): k[0][0] for a in by[1] for b in by[2] if m.ok(a, b) and (k := t((a, b), kn))}
        r["neutral fields by charge"] = {str(q): len(v) for q, v in by.items()}
        r["charge 1 with charge 2: masses with <= k vevs"] = [ps.rank(by[1], by[2], lambda a, b, k=k, z=z: z.get((a, b), 99) <= k) for k in range(kn + 1)]
        print(c, json.dumps(r), round(cm.memory()), "MB", flush=True)
        with open(out, "w", encoding="utf8", newline="\n") as fo:
            json.dump(res, fo, separators=(",", ":"), default=int)
            fo.write("\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
